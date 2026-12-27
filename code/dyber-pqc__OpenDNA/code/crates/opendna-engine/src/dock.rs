//! Driving AutoDock Vina, and checking that what came back was asked for.
//!
//! OpenDNA does not dock anything. Vina does — a scoring function and a
//! conformational search written here would be a worse Vina — so this builds
//! its command line, runs it, and then does the part that is easy to skip:
//! confirms that the poses in the file it wrote are poses of the ligand that
//! was sent, in the box that was asked for.
//!
//! Those checks are not ceremony. Docking fails quietly in ways folding does
//! not:
//!
//! - **Vina can succeed and write nothing.** When the search finds no pose it
//!   prints `WARNING: Could not find any poses. No poses were written.` and
//!   exits 0. A caller that only looks at the exit status reports success and
//!   leaves behind an output file that is absent or empty.
//! - **A stale output file looks like a result.** The output name defaults to
//!   the ligand's, so a re-run with a different box over the same directory
//!   leaves a file that is the right name and the wrong run.
//! - **A box can miss the protein entirely.** Centre coordinates taken from
//!   the wrong frame of reference give a run that completes, scores the
//!   ligand against empty space, and reports affinities for it.
//!
//! Each of those is caught here by comparing the output against the input
//! rather than by trusting the engine's exit code, and each has a test that
//! fails when the check is removed.
//!
//! What Vina wrote is kept byte for byte. Nothing here re-serialises a pose:
//! the file handed to the caller is the file the engine produced, so its
//! digest can be compared against the engine's own output directory, which is
//! also kept.

use crate::pdbqt::{self, Atom, Model, PdbqtError, VinaResult};
use crate::{Engine, Requirement, KNOWN};
use std::ffi::OsString;
use std::path::{Path, PathBuf};
use std::process::Command;

/// The name OpenDNA uses for the docking engine, in [`KNOWN`], on the command
/// line, in a lockfile and in a manifest.
pub const VINA: &str = "vina";

/// How to find Vina.
///
/// # Panics
/// Never in a built binary: [`VINA`] is in [`KNOWN`], and a test here holds
/// that true.
#[must_use]
pub fn requirement() -> &'static Requirement {
    KNOWN.iter().find(|r| r.name == VINA).unwrap_or_else(|| unreachable!("{VINA} is not in KNOWN"))
}

/// Which scoring function to ask for.
///
/// AutoDock Vina 1.2 also offers `ad4`, which is deliberately absent: it
/// scores against affinity maps that `autogrid4` has to compute first, from a
/// grid parameter file, and driving that is a second integration rather than
/// another value for this flag. Offering it here and failing later would be
/// worse than not offering it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scoring {
    /// The Vina function, which is the engine's own default.
    Vina,
    /// Vinardo, a re-parameterised variant published separately.
    Vinardo,
}

impl Scoring {
    /// The spelling Vina's `--scoring` takes.
    #[must_use]
    pub fn flag(self) -> &'static str {
        match self {
            Self::Vina => "vina",
            Self::Vinardo => "vinardo",
        }
    }
}

/// The search space: where to dock, and how large a volume to search.
///
/// Both in Ångström, and both are Vina's own parameters rather than anything
/// computed here. A box is a scientific choice — it decides which pocket is
/// being asked about — so nothing in OpenDNA picks one silently.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Site {
    /// Centre of the box, Ångström, in the receptor's frame.
    pub centre: [f64; 3],
    /// Edge lengths of the box, Ångström.
    pub size: [f64; 3],
}

impl Site {
    /// The smallest box containing `points`, grown by `padding` on every side.
    ///
    /// This is arithmetic on coordinates, not a pocket-finder: it answers
    /// "the box around these atoms", which is useful when the atoms are a
    /// known ligand or a named set of residues, and meaningless otherwise.
    /// Whoever chose the atoms chose the site.
    ///
    /// `None` for no points at all.
    #[must_use]
    pub fn around(points: &[[f64; 3]], padding: f64) -> Option<Self> {
        let first = *points.first()?;
        let mut low = first;
        let mut high = first;
        for point in points {
            for axis in 0..3 {
                low[axis] = low[axis].min(point[axis]);
                high[axis] = high[axis].max(point[axis]);
            }
        }
        let mut centre = [0.0; 3];
        let mut size = [0.0; 3];
        for axis in 0..3 {
            centre[axis] = f64::midpoint(low[axis], high[axis]);
            size[axis] = (high[axis] - low[axis]) + 2.0 * padding;
        }
        Some(Self { centre, size })
    }

    /// How far outside the box a point lies, on its worst axis. Zero inside.
    #[must_use]
    pub fn outside_by(&self, point: [f64; 3]) -> f64 {
        (0..3)
            .map(|axis| {
                let half = self.size[axis] / 2.0;
                (point[axis] - self.centre[axis]).abs() - half
            })
            .fold(0.0_f64, f64::max)
    }

    /// Whether a point is inside the box.
    #[must_use]
    pub fn contains(&self, point: [f64; 3]) -> bool {
        self.outside_by(point) <= 0.0
    }

    /// How many of `atoms` are inside the box.
    #[must_use]
    pub fn count_inside(&self, atoms: &[Atom]) -> usize {
        atoms.iter().filter(|a| self.contains(a.xyz)).count()
    }

    /// Whether the box is one Vina can be asked for.
    ///
    /// # Errors
    /// [`DockError::Box`] for a size that is not positive and finite, or a
    /// centre that is not finite. Vina's own message for a degenerate box is
    /// about grid dimensions and does not say which number was wrong.
    pub fn validate(&self) -> Result<(), DockError> {
        for (axis, name) in ['x', 'y', 'z'].into_iter().enumerate() {
            if !self.centre[axis].is_finite() {
                return Err(DockError::Box {
                    reason: format!("the centre's {name} coordinate is {}", self.centre[axis]),
                });
            }
            if !(self.size[axis].is_finite() && self.size[axis] > 0.0) {
                return Err(DockError::Box {
                    reason: format!("the box's {name} size is {}, which is not a length", self.size[axis]),
                });
            }
        }
        Ok(())
    }
}

/// Everything about a run that is not a file path.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// The search space.
    pub site: Site,
    /// Vina's random seed, passed explicitly so a run can be repeated.
    ///
    /// Vina's own default is 0, which it treats as "pick one", and it then
    /// prints the seed it picked. Passing a seed makes the run reproducible
    /// and makes the manifest's claim to reproducibility checkable.
    pub seed: i32,
    /// How hard to search. Vina's default is 8.
    pub exhaustiveness: u32,
    /// Maximum number of poses to write. Vina's default is 9.
    pub num_modes: u32,
    /// Which scoring function.
    pub scoring: Scoring,
}

/// Why a docking run did not produce usable poses.
#[derive(Debug, thiserror::Error)]
pub enum DockError {
    /// The search space is not a box.
    #[error("the search box is not usable: {reason}")]
    Box {
        /// Which number was wrong.
        reason: String,
    },
    /// The engine ran and failed.
    #[error("vina exited {status}. Its last output was:\n{tail}")]
    Failed {
        /// The exit status, as a short string.
        status: String,
        /// The tail of what it wrote, which is where the reason usually is.
        tail: String,
    },
    /// The engine succeeded and left no poses behind.
    #[error(
        "vina exited 0 but wrote no poses to {}. {detail}\nIts last output was:\n{tail}",
        path.display()
    )]
    NoPoses {
        /// Where the poses were expected.
        path: PathBuf,
        /// Whether the file was absent, empty, or held no models.
        detail: String,
        /// What the engine said, which is where its own warning will be.
        tail: String,
    },
    /// A pose is not a pose of the ligand that was sent.
    #[error(
        "pose {model} in {} is not the ligand that was docked: {detail}. \
         An output file left over from another run has the right name and the wrong contents, \
         which is the usual cause",
        path.display()
    )]
    WrongLigand {
        /// Which model.
        model: usize,
        /// The file it was in.
        path: PathBuf,
        /// What differed.
        detail: String,
    },
    /// A pose carried no affinity.
    #[error("pose {model} in {} has no REMARK VINA RESULT line, so it carries no affinity", path.display())]
    NoAffinity {
        /// Which model.
        model: usize,
        /// The file it was in.
        path: PathBuf,
    },
    /// The poses are not in the order Vina writes them in.
    #[error(
        "the poses in {} are not ordered by affinity ({first:.3} kcal/mol at pose {a} \
         before {second:.3} at pose {b}). Vina writes its best mode first, so this file was not \
         written by the run that just finished",
        path.display()
    )]
    OutOfOrder {
        /// The file.
        path: PathBuf,
        /// The earlier pose's number and affinity.
        a: usize,
        /// Its affinity.
        first: f64,
        /// The later pose's number.
        b: usize,
        /// Its affinity.
        second: f64,
    },
    /// More poses than were asked for.
    #[error(
        "{} holds {found} poses but at most {asked} were asked for, so it was not written by \
         this run",
        path.display()
    )]
    TooManyPoses {
        /// The file.
        path: PathBuf,
        /// How many it holds.
        found: usize,
        /// How many were requested.
        asked: usize,
    },
    /// A pose sits outside the box it was supposed to be searched in.
    #[error(
        "pose {model}'s centre is {outside:.1} A outside the search box, which cannot happen in \
         a run with this box: {} is from a different run or a different box",
        path.display()
    )]
    OutsideBox {
        /// Which model.
        model: usize,
        /// The file.
        path: PathBuf,
        /// How far out, on its worst axis.
        outside: f64,
    },
    /// A PDBQT file could not be read.
    #[error(transparent)]
    Pdbqt(#[from] PdbqtError),
    /// The engine could not be started, or a file could not be read.
    #[error("{what}: {reason}")]
    Io {
        /// What was being attempted.
        what: String,
        /// The underlying message.
        reason: String,
    },
}

/// One pose, read back from what the engine wrote.
#[derive(Debug, Clone)]
pub struct Pose {
    /// The `MODEL` number, which is Vina's rank: 1 is its best.
    pub model: usize,
    /// The affinity and RMSD values from its `REMARK VINA RESULT` line.
    pub result: VinaResult,
    /// How many atoms it has, which equals the ligand's.
    pub atoms: usize,
    /// The mean of its atom coordinates.
    pub centroid: [f64; 3],
    /// How far outside the box its furthest atom lies, Ångström; zero when
    /// every atom is inside.
    ///
    /// Reported rather than checked. Vina confines the ligand's movement to
    /// the box but a pose's atoms can reach past its faces, so a non-zero
    /// value here is ordinary and not a fault. The pose's *centre* being
    /// outside is what this crate refuses, because that does not happen in a
    /// run with the box it was given.
    pub furthest_atom_outside: f64,
}

/// One docking run: the engine's bytes, and what they say.
#[derive(Debug, Clone)]
pub struct Docked {
    /// The output file the engine wrote, where it wrote it.
    pub source: PathBuf,
    /// Its bytes, unchanged. What gets written out is this.
    pub bytes: Vec<u8>,
    /// Its poses, best first.
    pub poses: Vec<Pose>,
    /// How many of the receptor's atoms are inside the search box.
    ///
    /// A measurement, kept because it is the one number that says whether the
    /// box was pointed at the protein at all.
    pub receptor_atoms_in_box: usize,
}

impl Docked {
    /// The best affinity, which is the first pose's.
    #[must_use]
    pub fn best(&self) -> Option<f64> {
        self.poses.first().map(|p| p.result.affinity)
    }
}

/// Build the command that runs Vina, without running it.
///
/// Separate from [`run`] so the caller can record the exact argv in a
/// manifest and so a test can substitute a stand-in for the engine.
///
/// Paths should be absolute. Vina resolves what it is given against its own
/// working directory, and an engine that writes somewhere the caller did not
/// choose is an engine whose output nobody finds.
///
/// `extra` is appended verbatim. Nothing here translates a flag: Vina has
/// dozens, including the scoring function's individual weights, and a flag
/// whose meaning OpenDNA invented would be a flag that quietly means
/// something else after the engine's next release.
#[must_use]
pub fn command(
    engine: &Engine,
    receptor: &Path,
    ligand: &Path,
    out: &Path,
    settings: &Settings,
    extra: &[String],
) -> Command {
    let mut command = Command::new(&engine.path);
    command.args(arguments(receptor, ligand, out, settings));
    command.args(extra);
    command
}

/// The arguments OpenDNA sets, in the spelling Vina takes.
///
/// Two things here are the engine's conventions rather than this project's,
/// and both matter:
///
/// - Vina's search-space and misc options are underscore-separated
///   (`--center_x`, `--num_modes`). These are its names, not ours.
/// - Every value is attached with `=` rather than passed as the next token.
///   Vina parses its command line with Boost's `program_options`, which reads
///   a bare `-12.4` after `--center_x` as another option rather than as that
///   option's value. Binding-site centres are routinely negative, so the
///   spaced form would fail on an ordinary input — and fail inside the engine,
///   where the message is about command-line syntax and not about the
///   coordinate that caused it.
fn arguments(receptor: &Path, ligand: &Path, out: &Path, settings: &Settings) -> Vec<OsString> {
    let with_path = |flag: &str, path: &Path| {
        let mut argument = OsString::from(flag);
        argument.push(path.as_os_str());
        argument
    };

    let mut args: Vec<OsString> = vec![
        with_path("--receptor=", receptor),
        with_path("--ligand=", ligand),
        with_path("--out=", out),
        format!("--scoring={}", settings.scoring.flag()).into(),
    ];
    for (flag, value) in [
        ("center_x", settings.site.centre[0]),
        ("center_y", settings.site.centre[1]),
        ("center_z", settings.site.centre[2]),
        ("size_x", settings.site.size[0]),
        ("size_y", settings.site.size[1]),
        ("size_z", settings.site.size[2]),
    ] {
        args.push(format!("--{flag}={value}").into());
    }
    args.push(format!("--seed={}", settings.seed).into());
    args.push(format!("--exhaustiveness={}", settings.exhaustiveness).into());
    args.push(format!("--num_modes={}", settings.num_modes).into());
    args
}

/// Run the engine and check its output against its input.
///
/// `ligand` is the atoms of the molecule that was sent, in file order;
/// `receptor` is the receptor's, used only to count how many of them the box
/// contains.
///
/// # Errors
/// [`DockError::Failed`] if Vina exits non-zero, and the other variants if it
/// exits cleanly without having answered the question — see this module's
/// documentation for the three ways that happens.
pub fn run(
    mut command: Command,
    ligand: &[Atom],
    receptor: &[Atom],
    settings: &Settings,
    out: &Path,
) -> Result<Docked, DockError> {
    settings.site.validate()?;

    let output = command.output().map_err(|e| DockError::Io {
        what: format!("running {}", crate::command_line(&command).join(" ")),
        reason: e.to_string(),
    })?;
    let tail = tail_of(&output.stderr, &output.stdout);

    if !output.status.success() {
        return Err(DockError::Failed { status: crate::status_of(output.status), tail });
    }

    // Vina exits 0 whether or not it found anything, so the absence of poses
    // is checked here rather than inferred from the exit code.
    let bytes = match std::fs::read(out) {
        Ok(bytes) if bytes.is_empty() => {
            return Err(DockError::NoPoses {
                path: out.to_path_buf(),
                detail: "The file is empty.".into(),
                tail,
            })
        }
        Ok(bytes) => bytes,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            return Err(DockError::NoPoses {
                path: out.to_path_buf(),
                detail: "There is no such file.".into(),
                tail,
            })
        }
        Err(error) => {
            return Err(DockError::Io {
                what: format!("reading {}", out.display()),
                reason: error.to_string(),
            })
        }
    };

    let text = String::from_utf8_lossy(&bytes);
    let label = out.display().to_string();
    let models = match pdbqt::read(&text, &label) {
        Ok(models) => models,
        Err(PdbqtError::NoAtoms { .. }) => {
            return Err(DockError::NoPoses {
                path: out.to_path_buf(),
                detail: "It holds no atoms.".into(),
                tail,
            })
        }
        Err(other) => return Err(other.into()),
    };

    let poses = check(&models, ligand, settings, out)?;
    Ok(Docked {
        source: out.to_path_buf(),
        bytes,
        poses,
        receptor_atoms_in_box: settings.site.count_inside(receptor),
    })
}

/// Every check that runs on what the engine wrote.
///
/// Separate from [`run`] so each one can be tested on a file without starting
/// a process.
///
/// # Errors
/// One per way the output can fail to answer the question; see [`DockError`].
pub fn check(
    models: &[Model],
    ligand: &[Atom],
    settings: &Settings,
    out: &Path,
) -> Result<Vec<Pose>, DockError> {
    if models.len() > settings.num_modes as usize {
        return Err(DockError::TooManyPoses {
            path: out.to_path_buf(),
            found: models.len(),
            asked: settings.num_modes as usize,
        });
    }

    let expected: Vec<&str> = ligand.iter().map(|a| a.ad_type.as_str()).collect();
    let mut poses: Vec<Pose> = Vec::with_capacity(models.len());
    for (index, model) in models.iter().enumerate() {
        let number = model.number.unwrap_or(index + 1);
        let Some(result) = model.result else {
            return Err(DockError::NoAffinity { model: number, path: out.to_path_buf() });
        };

        // Atom for atom. A file with the right name and a different molecule
        // in it is the failure this exists for, and the atom count alone does
        // not catch a molecule of the same size.
        let got = model.types();
        if got.len() != expected.len() {
            return Err(DockError::WrongLigand {
                model: number,
                path: out.to_path_buf(),
                detail: format!("it has {} atoms, the ligand has {}", got.len(), expected.len()),
            });
        }
        if let Some((at, (want, have))) =
            expected.iter().zip(got.iter()).enumerate().find(|(_, (w, h))| w != h)
        {
            return Err(DockError::WrongLigand {
                model: number,
                path: out.to_path_buf(),
                detail: format!("its atom {} is type {have}, the ligand's is {want}", at + 1),
            });
        }

        let centroid = model.centroid().unwrap_or([f64::NAN; 3]);
        let outside = settings.site.outside_by(centroid);
        if outside > 0.0 {
            return Err(DockError::OutsideBox { model: number, path: out.to_path_buf(), outside });
        }

        poses.push(Pose {
            model: number,
            result,
            atoms: got.len(),
            centroid,
            furthest_atom_outside: model
                .atoms
                .iter()
                .map(|a| settings.site.outside_by(a.xyz))
                .fold(0.0_f64, f64::max),
        });
    }

    // Vina writes its best mode first and the rest in order. Out of order
    // means the file was not written by the run that just finished -- or
    // that a future version changed something this code assumes, which is
    // equally worth stopping for.
    for pair in poses.windows(2) {
        let [a, b] = pair else { continue };
        if b.result.affinity < a.result.affinity {
            return Err(DockError::OutOfOrder {
                path: out.to_path_buf(),
                a: a.model,
                first: a.result.affinity,
                b: b.model,
                second: b.result.affinity,
            });
        }
    }

    Ok(poses)
}

/// The last few lines of whatever the engine wrote, for an error message.
fn tail_of(stderr: &[u8], stdout: &[u8]) -> String {
    let err = String::from_utf8_lossy(stderr);
    let out = String::from_utf8_lossy(stdout);
    // Both, unlike the folding engines: Vina's warning about having found no
    // poses goes to standard error while everything explaining the run goes
    // to standard output, and either alone leaves out half the story.
    let text = format!("{}\n{}", out.trim_end(), err.trim_end());
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let start = lines.len().saturating_sub(8);
    let tail = lines[start..].join("\n");
    if tail.is_empty() {
        "  (nothing)".to_string()
    } else {
        tail
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use std::fmt::Write as _;

    fn settings(centre: [f64; 3], size: f64) -> Settings {
        Settings {
            site: Site { centre, size: [size; 3] },
            seed: 42,
            exhaustiveness: 8,
            num_modes: 9,
            scoring: Scoring::Vina,
        }
    }

    /// An atom line in PDBQT's columns, which the reader's own tests pin.
    fn atom_line(serial: u32, ad: &str, xyz: [f64; 3]) -> String {
        format!(
            "ATOM  {serial:>5}  C{serial:<2} UNL     1    {:8.3}{:8.3}{:8.3}  1.00  0.00     0.000 {ad:<2}",
            xyz[0], xyz[1], xyz[2]
        )
    }

    /// A ligand of `types`, all at the same place unless `at` says otherwise.
    fn ligand(types: &[&str], at: [f64; 3]) -> Model {
        let mut text = String::new();
        for (index, kind) in types.iter().enumerate() {
            let _ = writeln!(text, "{}", atom_line(u32::try_from(index).unwrap() + 1, kind, at));
        }
        pdbqt::read(&text, "ligand.pdbqt").unwrap().remove(0)
    }

    /// Vina's output: one MODEL per pose, each with its affinity.
    fn poses(entries: &[(f64, &[&str], [f64; 3])]) -> Vec<Model> {
        let mut text = String::new();
        for (index, (affinity, types, at)) in entries.iter().enumerate() {
            let _ = writeln!(text, "MODEL {}", index + 1);
            let _ = writeln!(text, "REMARK VINA RESULT: {affinity:9.3}  {:9.3}  {:9.3}", 0.0, 0.0);
            for (i, t) in types.iter().enumerate() {
                text.push_str(&atom_line(u32::try_from(i).unwrap() + 1, t, *at));
                text.push('\n');
            }
            text.push_str("TORSDOF 3\nENDMDL\n");
        }
        pdbqt::read(&text, "out.pdbqt").unwrap()
    }

    #[test]
    fn the_docking_engine_is_a_findable_one() {
        assert_eq!(requirement().name, VINA);
        assert_eq!(requirement().purpose, "ligand docking");
    }

    /// The flags are Vina's, spelled Vina's way. A dash where it wants an
    /// underscore is a command-line parse error at the far end.
    #[test]
    fn the_arguments_are_spelled_the_way_vina_takes_them() {
        let line: Vec<String> = arguments(
            Path::new("/w/r.pdbqt"),
            Path::new("/w/l.pdbqt"),
            Path::new("/w/out.pdbqt"),
            &settings([1.5, -2.0, 3.0], 20.0),
        )
        .iter()
        .map(|a| a.to_string_lossy().into_owned())
        .collect();

        assert_eq!(
            line,
            [
                "--receptor=/w/r.pdbqt",
                "--ligand=/w/l.pdbqt",
                "--out=/w/out.pdbqt",
                "--scoring=vina",
                "--center_x=1.5",
                // The case the spaced form would break on: Boost's parser
                // reads a bare -2 as an option, and a negative centre
                // coordinate is an ordinary input, not an edge case.
                "--center_y=-2",
                "--center_z=3",
                "--size_x=20",
                "--size_y=20",
                "--size_z=20",
                "--seed=42",
                "--exhaustiveness=8",
                "--num_modes=9",
            ]
        );
    }

    #[test]
    fn a_box_is_the_one_asked_for_and_a_degenerate_one_is_refused() {
        let site = Site { centre: [0.0; 3], size: [10.0, 10.0, 10.0] };
        site.validate().unwrap();
        assert!(site.contains([4.9, 0.0, 0.0]));
        assert!(!site.contains([5.1, 0.0, 0.0]));
        assert!((site.outside_by([8.0, 0.0, 0.0]) - 3.0).abs() < 1e-9);
        assert_eq!(site.outside_by([0.0; 3]), 0.0);

        let flat = Site { centre: [0.0; 3], size: [10.0, 0.0, 10.0] };
        let error = flat.validate().unwrap_err().to_string();
        assert!(error.contains("the box's y size is 0"), "{error}");
    }

    #[test]
    fn a_box_around_atoms_is_their_extent_plus_the_padding() {
        let site = Site::around(&[[0.0, 0.0, 0.0], [2.0, 4.0, 6.0]], 1.0).unwrap();
        assert_eq!(site.centre, [1.0, 2.0, 3.0]);
        assert_eq!(site.size, [4.0, 6.0, 8.0]);
        assert!(Site::around(&[], 1.0).is_none());
    }

    #[test]
    fn a_clean_run_reports_its_poses_best_first() {
        let site = settings([0.0; 3], 20.0);
        let molecule = ligand(&["C", "N", "O"], [0.0; 3]);
        let written =
            poses(&[(-9.5, &["C", "N", "O"], [1.0, 0.0, 0.0]), (-8.0, &["C", "N", "O"], [2.0, 0.0, 0.0])]);
        let checked = check(&written, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap();
        assert_eq!(checked.len(), 2);
        assert_eq!(checked[0].model, 1);
        assert!((checked[0].result.affinity - (-9.5)).abs() < 1e-9);
        assert_eq!(checked[0].atoms, 3);
        assert_eq!(checked[0].furthest_atom_outside, 0.0);
    }

    /// The failure this module exists for: a file with the right name, left
    /// over from a run of something else.
    #[test]
    fn a_pose_of_a_different_molecule_is_refused() {
        let site = settings([0.0; 3], 20.0);
        let molecule = ligand(&["C", "N", "O"], [0.0; 3]);

        let wrong_size = poses(&[(-9.5, &["C", "N"], [0.0; 3])]);
        let error =
            check(&wrong_size, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap_err().to_string();
        assert!(error.contains("it has 2 atoms, the ligand has 3"), "{error}");
        assert!(error.contains("left over from another run"), "{error}");

        // Same count, different chemistry: the count alone does not catch it.
        let wrong_types = poses(&[(-9.5, &["C", "N", "S"], [0.0; 3])]);
        let error =
            check(&wrong_types, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap_err().to_string();
        assert!(error.contains("its atom 3 is type S, the ligand's is O"), "{error}");
    }

    /// A pose whose centre is outside the box cannot have come from a search
    /// of that box.
    #[test]
    fn a_pose_outside_the_box_is_refused() {
        let site = settings([0.0; 3], 10.0);
        let molecule = ligand(&["C"], [0.0; 3]);
        let far = poses(&[(-9.5, &["C"], [40.0, 0.0, 0.0])]);
        let error = check(&far, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap_err().to_string();
        assert!(error.contains("35.0 A outside the search box"), "{error}");
    }

    /// An atom reaching past a face is ordinary; it is measured, not refused.
    #[test]
    fn an_atom_past_the_face_is_measured_rather_than_refused() {
        let site = settings([0.0; 3], 10.0);
        let molecule = ligand(&["C", "C"], [0.0; 3]);
        let mut text = String::from("MODEL 1\nREMARK VINA RESULT:    -9.500      0.000      0.000\n");
        let _ = writeln!(text, "{}", atom_line(1, "C", [0.0, 0.0, 0.0]));
        let _ = writeln!(text, "{}", atom_line(2, "C", [6.0, 0.0, 0.0]));
        text.push_str("ENDMDL\n");
        let written = pdbqt::read(&text, "out.pdbqt").unwrap();

        let checked = check(&written, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap();
        assert!((checked[0].furthest_atom_outside - 1.0).abs() < 1e-9);
        assert_eq!(checked[0].centroid, [3.0, 0.0, 0.0], "the centre is still inside");
    }

    #[test]
    fn a_pose_without_an_affinity_is_refused() {
        let site = settings([0.0; 3], 20.0);
        let molecule = ligand(&["C"], [0.0; 3]);
        let text = format!("MODEL 1\n{}\nENDMDL\n", atom_line(1, "C", [0.0; 3]));
        let written = pdbqt::read(&text, "out.pdbqt").unwrap();
        let error = check(&written, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap_err().to_string();
        assert!(error.contains("no REMARK VINA RESULT"), "{error}");
    }

    #[test]
    fn poses_out_of_affinity_order_are_refused() {
        let site = settings([0.0; 3], 20.0);
        let molecule = ligand(&["C"], [0.0; 3]);
        let written = poses(&[(-8.0, &["C"], [0.0; 3]), (-9.5, &["C"], [0.0; 3])]);
        let error = check(&written, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap_err().to_string();
        assert!(error.contains("not ordered by affinity"), "{error}");
        assert!(error.contains("-8.000 kcal/mol at pose 1"), "{error}");
    }

    #[test]
    fn more_poses_than_were_asked_for_are_refused() {
        let mut site = settings([0.0; 3], 20.0);
        site.num_modes = 1;
        let molecule = ligand(&["C"], [0.0; 3]);
        let written = poses(&[(-9.5, &["C"], [0.0; 3]), (-8.0, &["C"], [0.0; 3])]);
        let error = check(&written, &molecule.atoms, &site, Path::new("out.pdbqt")).unwrap_err().to_string();
        assert!(error.contains("holds 2 poses but at most 1"), "{error}");
    }

    /// Vina exits 0 when it finds nothing and writes no file. A caller that
    /// only reads the exit status calls that a success.
    #[test]
    fn an_engine_that_succeeds_and_writes_nothing_is_not_a_success() {
        let out = scratch("nothing").join("out.pdbqt");
        let molecule = ligand(&["C"], [0.0; 3]);
        let error = run(warning_command(), &molecule.atoms, &[], &settings([0.0; 3], 20.0), &out)
            .unwrap_err()
            .to_string();
        assert!(error.contains("exited 0 but wrote no poses"), "{error}");
        assert!(error.contains("There is no such file"), "{error}");
        // And the engine's own warning has to reach whoever reads this.
        assert!(error.contains("Could not find any poses"), "{error}");
    }

    #[test]
    fn an_empty_output_file_is_not_a_success_either() {
        let dir = scratch("empty");
        let out = dir.join("out.pdbqt");
        std::fs::write(&out, "").unwrap();
        let molecule = ligand(&["C"], [0.0; 3]);
        let error = run(succeeding_command(), &molecule.atoms, &[], &settings([0.0; 3], 20.0), &out)
            .unwrap_err()
            .to_string();
        assert!(error.contains("The file is empty"), "{error}");
    }

    #[test]
    fn an_engine_that_fails_reports_what_it_said() {
        let out = scratch("failure").join("out.pdbqt");
        let molecule = ligand(&["C"], [0.0; 3]);
        let error = run(failing_command(), &molecule.atoms, &[], &settings([0.0; 3], 20.0), &out)
            .unwrap_err()
            .to_string();
        assert!(error.contains("vina exited"), "{error}");
        assert!(error.contains("Parse error on line 1"), "{error}");
    }

    /// The whole run against a stand-in: a command that exits cleanly over an
    /// output file that already holds poses, which is the state Vina leaves.
    #[test]
    fn a_successful_run_returns_the_bytes_the_engine_wrote() {
        let dir = scratch("run");
        let out = dir.join("out.pdbqt");
        let mut text = String::from("MODEL 1\nREMARK VINA RESULT:    -9.500      0.000      0.000\n");
        let _ = writeln!(text, "{}\nENDMDL", atom_line(1, "C", [1.0, 0.0, 0.0]));
        std::fs::write(&out, &text).unwrap();

        let molecule = ligand(&["C"], [0.0; 3]);
        let receptor = ligand(&["C", "N"], [0.0, 0.0, 0.0]);
        let docked =
            run(succeeding_command(), &molecule.atoms, &receptor.atoms, &settings([0.0; 3], 20.0), &out)
                .unwrap();
        assert_eq!(docked.bytes, text.as_bytes(), "the engine's bytes, unchanged");
        assert_eq!(docked.poses.len(), 1);
        assert!((docked.best().unwrap() - (-9.5)).abs() < 1e-9);
        assert_eq!(docked.receptor_atoms_in_box, 2);
    }

    /// A box nowhere near the receptor is a run that completes and means
    /// nothing. The count is what lets the caller say so.
    #[test]
    fn a_box_that_misses_the_receptor_is_visible_in_the_count() {
        let site = Site { centre: [500.0; 3], size: [20.0; 3] };
        let receptor = ligand(&["C", "N"], [0.0; 3]);
        assert_eq!(site.count_inside(&receptor.atoms), 0);
    }

    #[test]
    fn the_command_line_is_recoverable_for_a_manifest() {
        let engine = Engine {
            name: "vina",
            path: PathBuf::from("/usr/bin/vina"),
            version: "AutoDock Vina v1.2.5".into(),
            sha256: "ab".repeat(32),
            identification: crate::Identification::Executable,
        };
        let command = command(
            &engine,
            Path::new("/w/r.pdbqt"),
            Path::new("/w/l.pdbqt"),
            Path::new("/w/out.pdbqt"),
            &settings([0.0; 3], 20.0),
            &["--cpu".to_string(), "4".to_string()],
        );
        let line = crate::command_line(&command);
        assert_eq!(line[0], "/usr/bin/vina");
        assert_eq!(&line[line.len() - 2..], ["--cpu", "4"]);
    }

    fn scratch(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "opendna-dock-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[cfg(windows)]
    fn succeeding_command() -> Command {
        let mut command = Command::new("cmd");
        command.args(["/c", "exit 0"]);
        command
    }

    #[cfg(not(windows))]
    fn succeeding_command() -> Command {
        let mut command = Command::new("sh");
        command.args(["-c", "exit 0"]);
        command
    }

    /// Exits 0 having written nothing, and says why on standard error, which
    /// is what Vina does when its search finds no pose.
    #[cfg(windows)]
    fn warning_command() -> Command {
        let mut command = Command::new("cmd");
        command.args(["/c", "echo WARNING: Could not find any poses. No poses were written. 1>&2 & exit 0"]);
        command
    }

    #[cfg(not(windows))]
    fn warning_command() -> Command {
        let mut command = Command::new("sh");
        command.args(["-c", "echo 'WARNING: Could not find any poses. No poses were written.' >&2; exit 0"]);
        command
    }

    #[cfg(windows)]
    fn failing_command() -> Command {
        let mut command = Command::new("cmd");
        command.args(["/c", "echo Parse error on line 1 1>&2 & exit 1"]);
        command
    }

    #[cfg(not(windows))]
    fn failing_command() -> Command {
        let mut command = Command::new("sh");
        command.args(["-c", "echo 'Parse error on line 1' >&2; exit 1"]);
        command
    }
}
