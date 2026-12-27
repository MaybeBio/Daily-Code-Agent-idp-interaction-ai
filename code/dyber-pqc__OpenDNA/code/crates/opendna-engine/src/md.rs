//! Molecular dynamics through OpenMM.
//!
//! Every other engine here is a program: OpenDNA finds it, builds a command
//! line and reads what it wrote. OpenMM is a library, so there is no command
//! line to build and no choices it makes on its own. Something has to pick the
//! force field, the integrator, the timestep, the constraints and how the
//! non-bonded interactions are handled, and that something is OpenDNA. The
//! method is therefore [`SCRIPT`], a Python program embedded in this crate,
//! written out beside every result and recorded in the manifest by digest.
//!
//! What that buys, and what it costs, is worth being plain about. It buys a
//! result that can be traced to the exact program that produced it rather than
//! to a version number and a hope. It costs OpenDNA the ability to say "the
//! engine chose that": every choice in [`Settings`] is OpenDNA's or the user's,
//! and the ones that are scientific claims have no defaults. There is no
//! default force field for the same reason there is no default search box in
//! [`crate::dock`]: picking one is deciding what the answer means.
//!
//! What this does not do is prepare anything. It will not add hydrogens,
//! build missing loops, choose protonation states, solvate a system or add
//! counter-ions. A structure the named force field cannot parameterise is an
//! error naming the tool that would fix it, not a repair attempt.

use crate::{status_of, Engine};
use opendna_core::Structure;
use std::path::{Path, PathBuf};
use std::process::Command;

/// The engine name, as [`crate::KNOWN`] and a lockfile spell it.
pub const OPENMM: &str = "openmm";

/// The Python program this module runs, in full.
///
/// Embedded rather than installed: a script on disk can be edited between the
/// run and the reading of it, and then the manifest's digest describes a file
/// that no longer exists. [`run`] writes this out next to the result so it can
/// be read, and the copy it writes is what it executes.
pub const SCRIPT: &str = include_str!("md.py");

/// SHA-256 of [`SCRIPT`], for the manifest.
#[must_use]
pub fn script_digest() -> String {
    crate::digest(SCRIPT.as_bytes())
}

/// The requirement this module drives.
///
/// # Panics
/// If `openmm` is removed from [`crate::KNOWN`], which this module exists to
/// drive.
#[must_use]
pub fn requirement() -> &'static crate::Requirement {
    crate::KNOWN.iter().find(|r| r.name == OPENMM).expect("openmm is a known requirement")
}

/// Which bonds are held rigid.
///
/// This is a claim about the physics, not a performance knob: constraining
/// bonds to hydrogen is what makes a 2 fs timestep defensible, and running 2 fs
/// without it is a well-known way to produce a trajectory that looks fine and
/// is wrong.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Constraints {
    /// Nothing constrained. A timestep above about 1 fs is not defensible.
    None,
    /// Bonds involving hydrogen. The usual choice with a 2 fs timestep.
    HBonds,
    /// Every bond.
    AllBonds,
}

impl Constraints {
    /// The spelling the script expects.
    #[must_use]
    pub fn flag(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::HBonds => "hbonds",
            Self::AllBonds => "allbonds",
        }
    }

    /// The largest timestep this constraint choice supports, in fs.
    ///
    /// Not enforced here -- [`Settings::validate`] does that -- but stated in
    /// one place so the number and its reason stay together. These are the
    /// conventional limits: 1 fs resolves bond vibrations involving hydrogen,
    /// 2 fs does not and needs them constrained, and 4 fs additionally needs
    /// hydrogen mass repartitioning, which this script does not do.
    #[must_use]
    pub fn longest_timestep_fs(self) -> f64 {
        match self {
            Self::None => 1.0,
            Self::HBonds | Self::AllBonds => 2.0,
        }
    }
}

/// Everything the run needs that is not the structure.
#[derive(Debug, Clone)]
pub struct Settings {
    /// Force field XML names, passed to OpenMM's `ForceField` in order.
    ///
    /// No default. `amber14-all.xml` alone parameterises a protein in vacuum;
    /// a solvated system also needs its water model, such as
    /// `amber14/tip3pfb.xml`.
    pub forcefields: Vec<String>,
    /// Dynamics steps after minimisation. Zero minimises and stops.
    pub steps: u64,
    /// How often to sample energies and write a frame, in steps.
    pub report_every: u64,
    /// Thermostat target, in kelvin.
    pub temperature_k: f64,
    /// Integration timestep, in femtoseconds.
    pub timestep_fs: f64,
    /// Langevin friction coefficient, per picosecond.
    pub friction_per_ps: f64,
    /// Which bonds are held rigid.
    pub constraints: Constraints,
    /// Whether water molecules are kept rigid.
    pub rigid_water: bool,
    /// Non-bonded cutoff in nm, used only for a periodic system.
    pub nonbonded_cutoff_nm: f64,
    /// Minimiser iteration cap. Zero means until it converges.
    pub minimise_iterations: u64,
    /// OpenMM platform name, or `None` to let OpenMM choose and report it.
    pub platform: Option<String>,
    /// Seed for the integrator and the initial velocities.
    pub seed: i32,
}

/// Something wrong with the request, found before anything runs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Unusable {
    /// No force field was named.
    NoForceField,
    /// The timestep is longer than the constraints support.
    Timestep {
        /// What was asked for.
        timestep_fs: String,
        /// The constraint choice, as a flag value.
        constraints: &'static str,
        /// The longest step that choice supports.
        longest_fs: String,
    },
    /// A number that has to be positive is not.
    NotPositive {
        /// Which option.
        what: &'static str,
    },
    /// Sampling interval longer than the run.
    ReportInterval {
        /// What was asked for.
        report_every: u64,
        /// How long the run is.
        steps: u64,
    },
}

impl std::fmt::Display for Unusable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoForceField => write!(
                f,
                "no force field was named, and there is no default: a force field decides what \
                 the energies mean, so OpenDNA will not pick one. `amber14-all.xml` is the usual \
                 choice for a protein, with `amber14/tip3pfb.xml` as well if the system is \
                 solvated"
            ),
            Self::Timestep { timestep_fs, constraints, longest_fs } => write!(
                f,
                "a {timestep_fs} fs timestep is longer than --constraints {constraints} supports \
                 ({longest_fs} fs). Bond vibrations involving hydrogen have a period near 10 fs; \
                 integrating them at this step produces a trajectory that runs to the end and is \
                 wrong. Either shorten the timestep or constrain those bonds"
            ),
            Self::NotPositive { what } => write!(f, "{what} has to be greater than zero"),
            Self::ReportInterval { report_every, steps } => write!(
                f,
                "--report-every {report_every} is longer than the {steps}-step run, so nothing \
                 would be sampled"
            ),
        }
    }
}

impl Settings {
    /// Refuse a request that cannot mean what it says.
    ///
    /// # Errors
    /// [`Unusable`] naming the first problem found.
    pub fn validate(&self) -> Result<(), Unusable> {
        if self.forcefields.is_empty() {
            return Err(Unusable::NoForceField);
        }
        for (value, what) in [
            (self.timestep_fs, "--timestep"),
            (self.temperature_k, "--temperature"),
            (self.nonbonded_cutoff_nm, "--cutoff"),
        ] {
            if value <= 0.0 || value.is_nan() {
                return Err(Unusable::NotPositive { what });
            }
        }
        if self.friction_per_ps < 0.0 {
            return Err(Unusable::NotPositive { what: "--friction" });
        }
        if self.report_every == 0 {
            return Err(Unusable::NotPositive { what: "--report-every" });
        }
        let longest = self.constraints.longest_timestep_fs();
        if self.timestep_fs > longest {
            return Err(Unusable::Timestep {
                timestep_fs: format!("{}", self.timestep_fs),
                constraints: self.constraints.flag(),
                longest_fs: format!("{longest}"),
            });
        }
        if self.steps > 0 && self.report_every > self.steps {
            return Err(Unusable::ReportInterval { report_every: self.report_every, steps: self.steps });
        }
        Ok(())
    }

    /// How many samples a run of this length produces.
    #[must_use]
    pub fn expected_frames(&self) -> usize {
        if self.steps == 0 {
            return 0;
        }
        usize::try_from(self.steps.div_ceil(self.report_every)).unwrap_or(usize::MAX)
    }

    /// The settings file the script reads.
    #[must_use]
    pub fn as_json(&self, input: &Path, out: &Path) -> String {
        let value = serde_json::json!({
            "input": input.to_string_lossy(),
            "out_dir": out.to_string_lossy(),
            "forcefields": self.forcefields,
            "steps": self.steps,
            "report_every": self.report_every,
            "temperature_k": self.temperature_k,
            "timestep_fs": self.timestep_fs,
            "friction_per_ps": self.friction_per_ps,
            "constraints": self.constraints.flag(),
            "rigid_water": self.rigid_water,
            "nonbonded_cutoff_nm": self.nonbonded_cutoff_nm,
            "minimise_iterations": self.minimise_iterations,
            "platform": self.platform,
            "seed": self.seed,
        });
        format!("{}\n", serde_json::to_string_pretty(&value).unwrap_or_else(|_| value.to_string()))
    }
}

/// A run that did not produce a result that can be reported.
#[derive(Debug, thiserror::Error)]
pub enum MdError {
    /// The script refused the request: the input or the settings, not a defect.
    ///
    /// The script exits 4 for this, and only for the cases it checks itself --
    /// a force field that will not load, and a structure the force field
    /// cannot parameterise. Both are the user's to fix, so neither should
    /// come back asking for a bug report, which is what a real run of a
    /// misspelled force field name produced before this existed.
    #[error("openmm refused the request:\n{tail}")]
    Refused {
        /// The last of what it said, both streams.
        tail: String,
    },
    /// The interpreter exited non-zero for any other reason.
    #[error("openmm exited {status}:\n{tail}")]
    Failed {
        /// How it exited.
        status: String,
        /// The last of what it said, both streams.
        tail: String,
    },
    /// It exited cleanly and wrote no report.
    #[error(
        "openmm exited 0 and wrote no report to {}: the script it was given writes report.json \
         last, so a run that reaches the end always leaves one. An exit of 0 without it means \
         the interpreter never ran the script -- a wrapper that swallows its argument is the \
         usual cause", .path.display()
    )]
    NoReport {
        /// Where the report was expected.
        path: PathBuf,
    },
    /// The report is there and cannot be read.
    #[error("the report at {} is not usable: {reason}", .path.display())]
    Report {
        /// Where it is.
        path: PathBuf,
        /// What was wrong with it.
        reason: String,
    },
    /// The system that came back is not the system that went in.
    #[error(
        "{claim} has {after} atoms and the structure sent to it had {before}. OpenDNA does not \
         repair structures and the script does not either, so the system was changed somewhere \
         in between; nothing read back from it describes the input"
    )]
    AtomCount {
        /// Atoms in.
        before: usize,
        /// Atoms out.
        after: usize,
        /// Which claim this came from: the report, or a structure it wrote.
        ///
        /// Named `claim` rather than `source`, which `thiserror` reserves for
        /// an underlying error.
        ///
        /// Two separate checks produce this error -- the count the report
        /// states and the count in the file -- and naming the source is what
        /// lets a test establish that each of them works on its own.
        claim: String,
    },
    /// A number that has to be finite is not.
    #[error(
        "{what} is {value}, which is what a system that has come apart reports. The run exited 0 \
         and this value is not a measurement of anything"
    )]
    NotFinite {
        /// Which number.
        what: String,
        /// What it was.
        value: String,
    },
    /// Minimisation raised the potential energy.
    ///
    /// `before` is the energy once the constraints have been applied, not the
    /// energy of the file as it was given: applying the constraints is the
    /// minimiser's own first move, and it can raise the energy on its own.
    #[error(
        "minimisation raised the potential energy from {before} to {after} kJ/mol, measured from \
         the constrained structure the minimiser starts at. A minimiser that reports a worse \
         structure than it was given has not run"
    )]
    EnergyRose {
        /// Before.
        before: f64,
        /// After.
        after: f64,
    },
    /// The trajectory file does not hold the frames the run reported.
    #[error(
        "the trajectory at {path} holds {got} model(s) and the run reported {wanted} sample(s). \
         The trajectory and the report describe the same run, so they cannot disagree", 
        path = .path.display()
    )]
    TrajectoryFrames {
        /// Where it is.
        path: PathBuf,
        /// Models the report implies.
        wanted: usize,
        /// Models the file holds.
        got: usize,
    },
    /// A frame of the trajectory does not hold the atoms that were sent.
    #[error(
        "model {model} of the trajectory at {path} holds {got} atom(s) and the structure sent to \
         the engine holds {wanted}", path = .path.display()
    )]
    TrajectoryAtoms {
        /// Where it is.
        path: PathBuf,
        /// Which model, counted from 1 in file order.
        model: usize,
        /// Atoms that were sent.
        wanted: usize,
        /// Atoms the model holds.
        got: usize,
    },
    /// The run reported a different number of samples than it was asked for.
    #[error(
        "the run was asked for {wanted} sample(s) and reported {got}: the trajectory is not the \
         one that was requested"
    )]
    Frames {
        /// Expected.
        wanted: usize,
        /// Reported.
        got: usize,
    },
    /// The mean temperature is nowhere near the thermostat's target.
    #[error(
        "the thermostat was set to {wanted} K and the run averaged {mean:.1} K, which is outside \
         {tolerance:.1} K of it. That band is {sigmas:.0} times the expected fluctuation for a \
         system with {dof} degrees of freedom, so this is not equilibration: it is a thermostat \
         that is not acting"
    )]
    Temperature {
        /// Target.
        wanted: f64,
        /// Measured mean over the sampled frames.
        mean: f64,
        /// How far from the target is accepted.
        tolerance: f64,
        /// How many standard deviations that band is.
        sigmas: f64,
        /// Degrees of freedom the band was computed from.
        dof: i64,
    },
    /// Reading or writing something failed.
    #[error("{what}: {reason}")]
    Io {
        /// What was being done.
        what: String,
        /// What the system said.
        reason: String,
    },
}

/// One sample from the run.
#[derive(Debug, Clone, PartialEq)]
pub struct Frame {
    /// Steps completed when it was taken.
    pub step: u64,
    /// Potential energy, kJ/mol.
    pub potential_kj_per_mol: f64,
    /// Kinetic energy, kJ/mol.
    pub kinetic_kj_per_mol: f64,
    /// Instantaneous temperature from the kinetic energy, K.
    pub temperature_k: f64,
}

/// A run that finished and passed the checks.
#[derive(Debug, Clone)]
pub struct Simulated {
    /// What the library said its version was.
    pub openmm_version: String,
    /// Which OpenMM platform ran it. Not always the one that was asked for.
    pub platform: String,
    /// Atoms in the system.
    pub atoms: usize,
    /// Degrees of freedom, as the script counted them.
    pub degrees_of_freedom: i64,
    /// Constraints the force field and the request produced.
    pub constraints: u64,
    /// `PME` for a periodic system, `NoCutoff` otherwise.
    pub nonbonded_method: String,
    /// Whether the input carried box vectors.
    pub periodic: bool,
    /// Potential energy of the structure exactly as the file gave it, kJ/mol.
    pub potential_as_given_kj_per_mol: f64,
    /// Potential energy once the constraints are applied, kJ/mol.
    ///
    /// This, not [`Self::potential_as_given_kj_per_mol`], is where
    /// minimisation begins, so this is what it is judged against.
    pub potential_before_kj_per_mol: f64,
    /// Potential energy after minimisation, kJ/mol.
    pub potential_after_minimisation_kj_per_mol: f64,
    /// Samples, in order.
    pub frames: Vec<Frame>,
    /// Mean of the sampled temperatures, or `None` for a minimisation.
    pub mean_temperature_k: Option<f64>,
    /// Furthest any atom moved between input and final structure, Å.
    ///
    /// Reported, never refused. Minimisation moves atoms, dynamics moves them
    /// further, and in a periodic box a molecule that diffuses across a face
    /// comes back with coordinates far from where it started while nothing at
    /// all has gone wrong. A number worth reading is not a number worth
    /// failing on.
    pub max_displacement_angstrom: Option<f64>,
    /// The structure after minimisation.
    pub minimised: PathBuf,
    /// The structure after dynamics, if any ran.
    pub final_structure: Option<PathBuf>,
    /// The multi-model trajectory, if any was written.
    ///
    /// Passed through unchecked: the checks here read the final structure and
    /// the per-sample report, and nothing reads every frame's coordinates.
    pub trajectory: Option<PathBuf>,
}

/// Write the script and its settings, and build the command that runs them.
///
/// The script is written next to the result rather than to a temporary file:
/// it is the method, and a method that is deleted after use cannot be checked.
///
/// # Errors
/// [`MdError::Io`] if either file cannot be written.
pub fn prepare(engine: &Engine, input: &Path, out: &Path, settings: &Settings) -> Result<Command, MdError> {
    let script = out.join("md.py");
    let config = out.join("settings.json");
    let write = |path: &Path, contents: &str| {
        std::fs::write(path, contents)
            .map_err(|e| MdError::Io { what: format!("writing {}", path.display()), reason: e.to_string() })
    };
    write(&script, SCRIPT)?;
    write(&config, &settings.as_json(input, out))?;

    let mut command = Command::new(&engine.path);
    command.arg(&script).arg(&config);
    Ok(command)
}

/// Run it, then check what came back against what went in.
///
/// # Errors
/// [`MdError::Failed`] if the interpreter exits non-zero, and the other
/// variants if it exits cleanly without having produced a result that
/// describes the structure it was given.
pub fn run(
    mut command: Command,
    before: &Structure,
    settings: &Settings,
    out: &Path,
) -> Result<Simulated, MdError> {
    let output = command.output().map_err(|e| MdError::Io {
        what: format!("running {}", crate::command_line(&command).join(" ")),
        reason: e.to_string(),
    })?;

    if output.status.code() == Some(4) {
        return Err(MdError::Refused { tail: tail_of(&output.stderr, &output.stdout) });
    }
    if !output.status.success() {
        return Err(MdError::Failed {
            status: status_of(output.status),
            tail: tail_of(&output.stderr, &output.stdout),
        });
    }

    check(out, before, settings)
}

/// Everything after the engine exits cleanly, separated so a test can drive it
/// without an interpreter.
///
/// # Errors
/// As [`run`], minus [`MdError::Failed`].
pub fn check(out: &Path, before: &Structure, settings: &Settings) -> Result<Simulated, MdError> {
    let path = out.join("report.json");
    if !path.is_file() {
        return Err(MdError::NoReport { path });
    }
    let text = std::fs::read_to_string(&path)
        .map_err(|e| MdError::Io { what: format!("reading {}", path.display()), reason: e.to_string() })?;
    let report: serde_json::Value = serde_json::from_str(&text)
        .map_err(|e| MdError::Report { path: path.clone(), reason: e.to_string() })?;

    let reported = Reported::from(&report, &path)?;
    let atoms_before = atoms_of(before).count();
    if reported.atoms != atoms_before {
        return Err(MdError::AtomCount {
            before: atoms_before,
            after: reported.atoms,
            claim: format!("the report at {}", path.display()),
        });
    }
    finite(reported.potential_as_given, "the potential energy of the structure as given")?;
    finite(reported.potential_before, "the potential energy of the constrained structure")?;
    finite(reported.potential_after, "the potential energy after minimisation")?;
    if reported.potential_after > reported.potential_before {
        return Err(MdError::EnergyRose {
            before: reported.potential_before,
            after: reported.potential_after,
        });
    }

    let minimised = read_structure(&out.join("minimised.pdb"), atoms_before)?;
    let wanted = settings.expected_frames();
    if reported.frames.len() != wanted {
        return Err(MdError::Frames { wanted, got: reported.frames.len() });
    }

    let (final_structure, displacement) = if settings.steps > 0 {
        let path = out.join("final.pdb");
        let after = read_structure(&path, atoms_before)?;
        (Some(path), Some(furthest(before, &after)))
    } else {
        (None, Some(furthest(before, &minimised)))
    };

    let mean = mean_temperature(&reported.frames)?;
    if let Some(mean) = mean {
        temperature_holds(mean, settings.temperature_k, reported.degrees_of_freedom)?;
    }

    let trajectory = out.join("trajectory.pdb");
    if trajectory.is_file() {
        trajectory_holds(&trajectory, atoms_before, wanted)?;
    }
    Ok(Simulated {
        openmm_version: reported.openmm_version,
        platform: reported.platform,
        atoms: reported.atoms,
        degrees_of_freedom: reported.degrees_of_freedom,
        constraints: reported.constraints,
        nonbonded_method: reported.nonbonded_method,
        periodic: reported.periodic,
        potential_as_given_kj_per_mol: reported.potential_as_given,
        potential_before_kj_per_mol: reported.potential_before,
        potential_after_minimisation_kj_per_mol: reported.potential_after,
        frames: reported.frames,
        mean_temperature_k: mean,
        max_displacement_angstrom: displacement,
        minimised: out.join("minimised.pdb"),
        final_structure,
        trajectory: trajectory.is_file().then_some(trajectory),
    })
}

/// Reads every frame of the trajectory, not just the last.
///
/// The report says how many samples there were and the final structure says
/// where the atoms ended up, and until this existed those were the only two
/// things read: a trajectory with a truncated frame, a frame of some other
/// molecule, or a coordinate that is not a number would all have passed. The
/// file is a multi-model PDB written by `OpenMM`'s own reporter, so this reads
/// it as records rather than as a structure -- `opendna_io::pdb` reads the
/// first model only, which is the one thing a frame check must not do.
///
/// It counts models and atoms per model and parses the three coordinates of
/// every atom. It does not check chemistry: a frame whose atoms are the right
/// number of finite numbers in the wrong places is not something reading the
/// file can tell.
fn trajectory_holds(path: &Path, expected_atoms: usize, wanted: usize) -> Result<(), MdError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| MdError::Io { what: format!("reading {}", path.display()), reason: e.to_string() })?;

    let mut models = 0usize;
    let mut atoms = 0usize;
    let mut in_model = false;
    for line in text.lines() {
        if line.starts_with("MODEL") {
            models += 1;
            atoms = 0;
            in_model = true;
        } else if line.starts_with("ENDMDL") {
            if atoms != expected_atoms {
                return Err(MdError::TrajectoryAtoms {
                    path: path.to_path_buf(),
                    model: models,
                    wanted: expected_atoms,
                    got: atoms,
                });
            }
            in_model = false;
        } else if in_model && (line.starts_with("ATOM") || line.starts_with("HETATM")) {
            atoms += 1;
            for (axis, from, to) in [("x", 30, 38), ("y", 38, 46), ("z", 46, 54)] {
                let value = line.get(from..to).map(str::trim).and_then(|t| t.parse::<f64>().ok());
                match value {
                    Some(number) if number.is_finite() => {}
                    other => {
                        return Err(MdError::NotFinite {
                            what: format!(
                                "the {axis} coordinate of atom {atoms} in model {models} of {}",
                                path.display()
                            ),
                            value: other.map_or_else(
                                || line.get(from..to).unwrap_or("").trim().to_string(),
                                |number| format!("{number}"),
                            ),
                        });
                    }
                }
            }
        }
    }

    if models != wanted {
        return Err(MdError::TrajectoryFrames { path: path.to_path_buf(), wanted, got: models });
    }
    Ok(())
}

/// The report's fields, pulled out one at a time so a missing one names itself.
struct Reported {
    openmm_version: String,
    platform: String,
    atoms: usize,
    degrees_of_freedom: i64,
    constraints: u64,
    nonbonded_method: String,
    periodic: bool,
    potential_as_given: f64,
    potential_before: f64,
    potential_after: f64,
    frames: Vec<Frame>,
}

impl Reported {
    fn from(value: &serde_json::Value, path: &Path) -> Result<Self, MdError> {
        let bad = |reason: String| MdError::Report { path: path.to_path_buf(), reason };
        let string = |key: &str| {
            value
                .get(key)
                .and_then(serde_json::Value::as_str)
                .map(ToString::to_string)
                .ok_or_else(|| bad(format!("no string field `{key}`")))
        };
        let number = |key: &str| {
            value
                .get(key)
                .and_then(serde_json::Value::as_f64)
                .ok_or_else(|| bad(format!("no numeric field `{key}`")))
        };
        let integer = |key: &str| {
            value
                .get(key)
                .and_then(serde_json::Value::as_i64)
                .ok_or_else(|| bad(format!("no integer field `{key}`")))
        };

        let frames_value = value
            .get("frames")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| bad("no array field `frames`".to_string()))?;
        let mut frames = Vec::with_capacity(frames_value.len());
        for (index, frame) in frames_value.iter().enumerate() {
            let field = |key: &str| {
                frame
                    .get(key)
                    .and_then(serde_json::Value::as_f64)
                    .ok_or_else(|| bad(format!("frame {} has no numeric `{key}`", index + 1)))
            };
            frames.push(Frame {
                step: frame
                    .get("step")
                    .and_then(serde_json::Value::as_u64)
                    .ok_or_else(|| bad(format!("frame {} has no `step`", index + 1)))?,
                potential_kj_per_mol: field("potential_kj_per_mol")?,
                kinetic_kj_per_mol: field("kinetic_kj_per_mol")?,
                temperature_k: field("temperature_k")?,
            });
        }

        let atoms = integer("atoms")?;
        let atoms = usize::try_from(atoms).map_err(|_| bad(format!("atoms is {atoms}")))?;
        Ok(Self {
            openmm_version: string("openmm_version")?,
            platform: string("platform")?,
            atoms,
            degrees_of_freedom: integer("degrees_of_freedom")?,
            constraints: u64::try_from(integer("constraints")?).unwrap_or(0),
            nonbonded_method: string("nonbonded_method")?,
            periodic: value
                .get("periodic")
                .and_then(serde_json::Value::as_bool)
                .ok_or_else(|| bad("no boolean field `periodic`".to_string()))?,
            potential_as_given: number("potential_as_given_kj_per_mol")?,
            potential_before: number("potential_before_kj_per_mol")?,
            potential_after: number("potential_after_minimisation_kj_per_mol")?,
            frames,
        })
    }
}

fn atoms_of(structure: &Structure) -> impl Iterator<Item = &opendna_core::Atom> {
    structure.chains.iter().flat_map(|c| c.residues.iter()).flat_map(|r| r.atoms.iter())
}

fn finite(value: f64, what: &str) -> Result<(), MdError> {
    if value.is_finite() {
        return Ok(());
    }
    Err(MdError::NotFinite { what: what.to_string(), value: format!("{value}") })
}

/// Read a structure the engine wrote and confirm it is still the same system.
fn read_structure(path: &Path, expected_atoms: usize) -> Result<Structure, MdError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| MdError::Io { what: format!("reading {}", path.display()), reason: e.to_string() })?;
    let structure = opendna_io::pdb::read(&text)
        .map_err(|e| MdError::Report { path: path.to_path_buf(), reason: e.to_string() })?;

    let atoms = atoms_of(&structure).count();
    if atoms != expected_atoms {
        return Err(MdError::AtomCount {
            before: expected_atoms,
            after: atoms,
            claim: format!("the structure at {}", path.display()),
        });
    }
    for atom in atoms_of(&structure) {
        for (axis, value) in [("x", atom.position.x), ("y", atom.position.y), ("z", atom.position.z)] {
            if !value.is_finite() {
                return Err(MdError::NotFinite {
                    what: format!(
                        "the {axis} coordinate of atom {} ({}) in {}",
                        atom.serial,
                        atom.name,
                        path.display()
                    ),
                    value: format!("{value}"),
                });
            }
        }
    }
    Ok(structure)
}

/// Furthest an atom moved, in Å, comparing in file order.
///
/// File order is the only correspondence available: PDB serial numbers are
/// rewritten by whatever wrote the file, and the atom-count check above has
/// already established that the two structures have the same atoms in them.
fn furthest(before: &Structure, after: &Structure) -> f64 {
    atoms_of(before)
        .zip(atoms_of(after))
        .map(|(a, b)| {
            let (dx, dy, dz) =
                (b.position.x - a.position.x, b.position.y - a.position.y, b.position.z - a.position.z);
            dz.mul_add(dz, dx.mul_add(dx, dy * dy)).sqrt()
        })
        .fold(0.0, f64::max)
}

/// Mean of the sampled temperatures, refusing one that is not a number.
fn mean_temperature(frames: &[Frame]) -> Result<Option<f64>, MdError> {
    if frames.is_empty() {
        return Ok(None);
    }
    for frame in frames {
        finite(frame.potential_kj_per_mol, &format!("the potential energy at step {}", frame.step))?;
        finite(frame.kinetic_kj_per_mol, &format!("the kinetic energy at step {}", frame.step))?;
        finite(frame.temperature_k, &format!("the temperature at step {}", frame.step))?;
    }
    let total: f64 = frames.iter().map(|f| f.temperature_k).sum();
    #[allow(clippy::cast_precision_loss)]
    Ok(Some(total / frames.len() as f64))
}

/// How many standard deviations of ordinary fluctuation the band allows.
///
/// Ten, which is deliberately far too many to be a measurement. The question
/// this check answers is not "was the system equilibrated" -- a short run
/// started from a minimised structure legitimately heats as potential energy
/// becomes kinetic, and a check tight enough to notice that would fail honest
/// runs constantly. It answers "did the thermostat act at all", which is a
/// different question with a much larger answer: velocities never set, a
/// Langevin friction of zero, or a system flying apart all put the mean
/// hundreds of kelvin from the target, not tens.
const TEMPERATURE_SIGMAS: f64 = 10.0;

/// The smallest band accepted, for a system too small for the formula to mean
/// much: a dozen atoms in vacuum fluctuate enormously in relative terms.
const TEMPERATURE_FLOOR_K: f64 = 50.0;

/// Refuse a mean temperature that says the thermostat is not acting.
///
/// The expected standard deviation of the instantaneous temperature of a
/// system with *N* degrees of freedom at target *T* is `T * sqrt(2/N)`: 2.6%
/// of the target at 3000 degrees of freedom, 20% at 50. Scaling the band by
/// that, rather than fixing it, is what keeps the check meaningful for a
/// solvated box and survivable for a peptide in vacuum.
fn temperature_holds(mean: f64, wanted: f64, dof: i64) -> Result<(), MdError> {
    if dof <= 0 {
        return Ok(());
    }
    #[allow(clippy::cast_precision_loss)]
    let sigma = wanted * (2.0 / dof as f64).sqrt();
    let tolerance = (TEMPERATURE_SIGMAS * sigma).max(TEMPERATURE_FLOOR_K);
    if (mean - wanted).abs() <= tolerance {
        return Ok(());
    }
    Err(MdError::Temperature { wanted, mean, tolerance, sigmas: TEMPERATURE_SIGMAS, dof })
}

fn tail_of(stderr: &[u8], stdout: &[u8]) -> String {
    let err = String::from_utf8_lossy(stderr);
    let out = String::from_utf8_lossy(stdout);
    // Both: a Python traceback goes to standard error while anything the
    // script printed on its way there goes to standard output, and the line
    // that explains a failed run is as often in one as the other.
    let text = format!("{}\n{}", out.trim_end(), err.trim_end());
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let start = lines.len().saturating_sub(12);
    let tail = lines[start..].join("\n");
    if tail.is_empty() {
        "  (nothing)".to_string()
    } else {
        tail
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings() -> Settings {
        Settings {
            forcefields: vec!["amber14-all.xml".to_string()],
            steps: 100,
            report_every: 50,
            temperature_k: 300.0,
            timestep_fs: 2.0,
            friction_per_ps: 1.0,
            constraints: Constraints::HBonds,
            rigid_water: true,
            nonbonded_cutoff_nm: 1.0,
            minimise_iterations: 0,
            platform: None,
            seed: 42,
        }
    }

    #[test]
    fn a_run_with_no_force_field_is_refused_before_anything_starts() {
        let mut s = settings();
        s.forcefields.clear();
        let message = s.validate().unwrap_err().to_string();
        assert!(message.contains("no default"), "{message}");
        assert!(message.contains("amber14-all.xml"), "{message}");
    }

    #[test]
    fn a_timestep_the_constraints_do_not_support_is_refused() {
        let mut s = settings();
        s.constraints = Constraints::None;
        let message = s.validate().unwrap_err().to_string();
        assert!(message.contains("--constraints none"), "{message}");
        assert!(message.contains("10 fs"), "{message}");

        // The same step is fine once those bonds are held rigid.
        s.constraints = Constraints::HBonds;
        assert_eq!(s.validate(), Ok(()));

        // And 1 fs is fine without constraints, which is the point of the
        // rule rather than a blanket ban on the unconstrained case.
        s.constraints = Constraints::None;
        s.timestep_fs = 1.0;
        assert_eq!(s.validate(), Ok(()));
    }

    #[test]
    fn nonsense_numbers_are_refused() {
        for (field, value) in [("--timestep", 0.0), ("--temperature", -1.0)] {
            let mut s = settings();
            if field == "--timestep" {
                s.timestep_fs = value;
            } else {
                s.temperature_k = value;
            }
            assert!(s.validate().unwrap_err().to_string().contains(field));
        }
        let mut s = settings();
        s.report_every = 500;
        assert!(s.validate().unwrap_err().to_string().contains("nothing would be sampled"));
    }

    #[test]
    fn the_number_of_samples_follows_from_the_run_length() {
        let mut s = settings();
        assert_eq!(s.expected_frames(), 2);
        s.steps = 101;
        assert_eq!(s.expected_frames(), 3, "a partial interval is still sampled");
        s.steps = 0;
        assert_eq!(s.expected_frames(), 0, "a minimisation samples nothing");
    }

    #[test]
    fn the_settings_file_names_every_choice() {
        let json = settings().as_json(Path::new("in.pdb"), Path::new("out"));
        for expected in [
            "\"forcefields\"",
            "amber14-all.xml",
            "\"constraints\": \"hbonds\"",
            "\"timestep_fs\": 2.0",
            "\"seed\": 42",
            "\"platform\": null",
        ] {
            assert!(json.contains(expected), "missing {expected} in\n{json}");
        }
    }

    #[test]
    fn the_script_is_the_one_that_is_written_out() {
        assert!(SCRIPT.contains("LangevinMiddleIntegrator"), "the script is not the script");
        assert_eq!(script_digest().len(), 64);
        assert_eq!(script_digest(), crate::digest(SCRIPT.as_bytes()));
    }

    /// A two-atom structure, written the way OpenMM writes one.
    fn structure(coordinates: [[f64; 3]; 2]) -> String {
        use std::fmt::Write as _;
        let mut text = String::new();
        for (index, [x, y, z]) in coordinates.into_iter().enumerate() {
            let _ = writeln!(
                text,
                "ATOM  {:>5}  {:<3} ALA A   1    {x:>8.3}{y:>8.3}{z:>8.3}  1.00  0.00          {:>2}",
                index + 1,
                if index == 0 { "N" } else { "CA" },
                if index == 0 { "N" } else { "C" },
            );
        }
        text.push_str("END\n");
        text
    }

    fn report(frames: &str) -> String {
        format!(
            r#"{{"openmm_version": "8.2.0", "platform": "CPU", "atoms": 2,
               "degrees_of_freedom": 6, "constraints": 1, "nonbonded_method": "NoCutoff",
               "periodic": false, "potential_as_given_kj_per_mol": 120.0,
               "potential_before_kj_per_mol": 100.0,
               "potential_after_minimisation_kj_per_mol": -50.0, "steps": 100,
               "timestep_fs": 2.0, "frames": [{frames}]}}"#
        )
    }

    fn frame(step: u64, temperature: f64) -> String {
        format!(
            r#"{{"step": {step}, "potential_kj_per_mol": -40.0,
               "kinetic_kj_per_mol": 7.5, "temperature_k": {temperature}}}"#
        )
    }

    /// A complete, passing run on disk.
    fn good_run(tag: &str) -> (PathBuf, Structure) {
        let dir = scratch(tag);
        let input = structure([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]);
        std::fs::write(
            dir.join("report.json"),
            report(&format!("{}, {}", frame(50, 298.0), frame(100, 305.0))),
        )
        .unwrap();
        std::fs::write(dir.join("minimised.pdb"), structure([[0.1, 0.0, 0.0], [1.4, 0.0, 0.0]])).unwrap();
        std::fs::write(dir.join("final.pdb"), structure([[0.3, 0.0, 0.0], [1.2, 0.0, 0.0]])).unwrap();
        (dir, opendna_io::pdb::read(&input).unwrap())
    }

    #[test]
    fn a_good_run_is_read_back_whole() {
        let (dir, before) = good_run("good");
        let run = check(&dir, &before, &settings()).unwrap();
        assert_eq!(run.openmm_version, "8.2.0");
        assert_eq!(run.platform, "CPU");
        assert_eq!(run.atoms, 2);
        assert_eq!(run.frames.len(), 2);
        assert!((run.mean_temperature_k.unwrap() - 301.5).abs() < 1e-9);
        assert_eq!(run.nonbonded_method, "NoCutoff");
        assert!(!run.periodic);
        assert!(run.final_structure.is_some());
        assert!(run.trajectory.is_none(), "none was written");
        let moved = run.max_displacement_angstrom.unwrap();
        assert!((moved - 0.3).abs() < 1e-9, "furthest atom moved {moved}");
    }

    #[test]
    fn a_run_that_wrote_no_report_is_not_a_success() {
        let dir = scratch("noreport");
        let before = opendna_io::pdb::read(&structure([[0.0; 3], [1.5, 0.0, 0.0]])).unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("wrote no report"), "{message}");
    }

    // Two checks compare atom counts -- the one the report states and the one
    // in the structure the engine wrote -- and they have to be tested apart.
    // A single case with the wrong count everywhere passes with either check
    // disabled, because the other one catches it; that is how both of these
    // were, briefly, untested.

    #[test]
    fn a_report_claiming_a_different_number_of_atoms_is_refused() {
        let dir = scratch("atoms-report");
        // The report says two atoms. Everything written agrees with the input,
        // which has one, so only the report's own claim can be caught here.
        std::fs::write(dir.join("report.json"), report("")).unwrap();
        let one = "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n";
        std::fs::write(dir.join("minimised.pdb"), one).unwrap();
        let mut s = settings();
        s.steps = 0;
        let before = opendna_io::pdb::read(one).unwrap();
        let message = check(&dir, &before, &s).unwrap_err().to_string();
        assert!(message.contains("report"), "{message}");
        assert!(message.contains("has 2 atoms and the structure sent to it had 1"), "{message}");
    }

    #[test]
    fn a_written_structure_with_a_different_number_of_atoms_is_refused() {
        let dir = scratch("atoms-written");
        // The report agrees with the input: two atoms. The file it points at
        // has one, so only the file can be caught here.
        std::fs::write(dir.join("report.json"), report("")).unwrap();
        std::fs::write(
            dir.join("minimised.pdb"),
            "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n",
        )
        .unwrap();
        let mut s = settings();
        s.steps = 0;
        let before = opendna_io::pdb::read(&structure([[0.0; 3], [1.5, 0.0, 0.0]])).unwrap();
        let message = check(&dir, &before, &s).unwrap_err().to_string();
        assert!(message.contains("minimised.pdb"), "{message}");
        assert!(message.contains("has 1 atoms and the structure sent to it had 2"), "{message}");
    }

    #[test]
    fn minimisation_that_raised_the_energy_is_refused() {
        let (dir, before) = good_run("rose");
        let text = std::fs::read_to_string(dir.join("report.json")).unwrap().replace(
            "\"potential_after_minimisation_kj_per_mol\": -50.0",
            "\"potential_after_minimisation_kj_per_mol\": 150.0",
        );
        std::fs::write(dir.join("report.json"), text).unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("raised the potential energy"), "{message}");
    }

    /// Two models of the two-atom structure `good_run` uses, as `OpenMM`'s
    /// reporter writes them.
    fn trajectory_of(models: &[&str]) -> String {
        use std::fmt::Write as _;
        let mut text = String::new();
        for (index, body) in models.iter().enumerate() {
            let _ = write!(text, "MODEL     {:>4}\n{body}ENDMDL\n", index + 1);
        }
        text.push_str("END\n");
        text
    }

    fn frame_atoms(x: f64) -> String {
        format!(
            "ATOM      1  N   ALA A   1    {x:>8.3}   0.000   0.000  1.00  0.00           N\n\
             ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00  0.00           C\n"
        )
    }

    #[test]
    fn a_trajectory_with_the_frames_the_run_reported_is_read_back() {
        let (dir, before) = good_run("traj-good");
        std::fs::write(dir.join("trajectory.pdb"), trajectory_of(&[&frame_atoms(0.1), &frame_atoms(0.2)]))
            .unwrap();
        let run = check(&dir, &before, &settings()).unwrap();
        assert!(run.trajectory.is_some(), "the trajectory that was written is reported");
    }

    #[test]
    fn a_trajectory_with_fewer_models_than_samples_is_refused() {
        let (dir, before) = good_run("traj-short");
        std::fs::write(dir.join("trajectory.pdb"), trajectory_of(&[&frame_atoms(0.1)])).unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("1 model(s) and the run reported 2"), "{message}");
    }

    #[test]
    fn a_trajectory_frame_missing_an_atom_is_refused() {
        let (dir, before) = good_run("traj-atoms");
        let truncated = "ATOM      1  N   ALA A   1       0.100   0.000   0.000  1.00  0.00           N\n";
        std::fs::write(dir.join("trajectory.pdb"), trajectory_of(&[&frame_atoms(0.1), truncated])).unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("model 2") && message.contains("1 atom(s)"), "{message}");
    }

    #[test]
    fn a_trajectory_coordinate_that_is_not_a_number_is_refused() {
        let (dir, before) = good_run("traj-nan");
        let bad = "ATOM      1  N   ALA A   1         nan   0.000   0.000  1.00  0.00           N\n\
                   ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00  0.00           C\n";
        std::fs::write(dir.join("trajectory.pdb"), trajectory_of(&[&frame_atoms(0.1), bad])).unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("model 2"), "{message}");
    }

    #[test]
    fn a_coordinate_that_is_not_a_number_is_refused() {
        let (dir, before) = good_run("nan");
        std::fs::write(
            dir.join("final.pdb"),
            "ATOM      1  N   ALA A   1         nan   0.000   0.000  1.00  0.00           N\n\
             ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00  0.00           C\n",
        )
        .unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("NaN") || message.contains("nan"), "{message}");
    }

    #[test]
    fn a_run_with_the_wrong_number_of_samples_is_refused() {
        let (dir, before) = good_run("frames");
        std::fs::write(dir.join("report.json"), report(&frame(100, 300.0))).unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("asked for 2 sample(s) and reported 1"), "{message}");
    }

    #[test]
    fn a_thermostat_that_is_not_acting_is_refused() {
        let (dir, before) = good_run("hot");
        // Six degrees of freedom at 300 K fluctuate by 173 K, so the band is
        // the 50 K floor times ten: 1732 K. Nothing equilibrating lands here.
        std::fs::write(
            dir.join("report.json"),
            report(&format!("{}, {}", frame(50, 4000.0), frame(100, 4200.0))),
        )
        .unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("thermostat"), "{message}");
        assert!(message.contains("not acting"), "{message}");
    }

    #[test]
    fn ordinary_equilibration_is_not_refused() {
        // A 2000-degree-of-freedom system at 300 K: sigma is 9.5 K, so the
        // band is 95 K. A run that heats from 290 to 330 passes, which is the
        // behaviour this check must not punish.
        for mean in [250.0_f64, 290.0, 330.0, 380.0] {
            assert!(temperature_holds(mean, 300.0, 2000).is_ok(), "{mean} K was refused");
        }
        assert!(temperature_holds(0.0, 300.0, 2000).is_err(), "velocities never set");
        assert!(temperature_holds(900.0, 300.0, 2000).is_err(), "a system flying apart");
    }

    #[test]
    fn a_minimisation_needs_no_dynamics_and_no_temperature() {
        let dir = scratch("minonly");
        let input = structure([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]);
        std::fs::write(dir.join("report.json"), report("")).unwrap();
        std::fs::write(dir.join("minimised.pdb"), structure([[0.1, 0.0, 0.0], [1.4, 0.0, 0.0]])).unwrap();
        let mut s = settings();
        s.steps = 0;
        let run = check(&dir, &opendna_io::pdb::read(&input).unwrap(), &s).unwrap();
        assert!(run.frames.is_empty(), "a minimisation samples nothing");
        assert_eq!(run.mean_temperature_k, None);
        assert_eq!(run.final_structure, None, "no dynamics ran, so there is no final structure");
    }

    #[test]
    fn a_report_missing_a_field_names_the_field() {
        let (dir, before) = good_run("missing");
        let text =
            std::fs::read_to_string(dir.join("report.json")).unwrap().replace("\"platform\": \"CPU\",", "");
        std::fs::write(dir.join("report.json"), text).unwrap();
        let message = check(&dir, &before, &settings()).unwrap_err().to_string();
        assert!(message.contains("no string field `platform`"), "{message}");
    }

    #[test]
    fn an_engine_that_fails_is_reported_with_what_it_said() {
        let dir = scratch("failed");
        let engine = Engine {
            name: OPENMM,
            path: PathBuf::from(if cfg!(windows) { "cmd" } else { "sh" }),
            version: "openmm 8.2.0".to_string(),
            sha256: "0".repeat(64),
            identification: crate::Identification::EntryPoint,
        };
        drop(prepare(&engine, Path::new("in.pdb"), &dir, &settings()).unwrap());
        assert!(dir.join("md.py").is_file(), "the method is written out beside the result");
        assert!(dir.join("settings.json").is_file());
        assert_eq!(std::fs::read_to_string(dir.join("md.py")).unwrap(), SCRIPT);

        // Now something that fails loudly, to see what gets reported.
        let mut command = Command::new(if cfg!(windows) { "cmd" } else { "sh" });
        if cfg!(windows) {
            command.args(["/c", "echo Traceback: no module named openmm 1>&2 && exit 1"]);
        } else {
            command.args(["-c", "echo 'Traceback: no module named openmm' >&2; exit 1"]);
        }
        let before = opendna_io::pdb::read(&structure([[0.0; 3], [1.5, 0.0, 0.0]])).unwrap();
        let error = run(command, &before, &settings(), &dir).unwrap_err();
        let message = error.to_string();
        assert!(message.contains("openmm exited 1"), "{message}");
        assert!(message.contains("Traceback"), "{message}");
    }

    fn scratch(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "opendna-md-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }
}
