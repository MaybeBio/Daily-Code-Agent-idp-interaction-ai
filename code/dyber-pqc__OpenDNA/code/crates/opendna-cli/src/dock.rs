//! `opendna dock`: ligand docking through an installed AutoDock Vina.
//!
//! The second command that drives external software, and it is held to the
//! same contract as the first: the engine is discovered, identified and
//! recorded; what it returns is checked against what it was asked for; and
//! every run can write a manifest saying which engine produced the poses,
//! from which bytes, in which box.
//!
//! What it does not do is dock anything, and it does not prepare anything
//! either. Both inputs must already be PDBQT — the receptor from
//! `prepare_receptor` (ADFR suite), the ligand from Meeko's
//! `mk_prepare_ligand.py`. Assigning AutoDock atom types and partial charges
//! is real chemistry with a published procedure behind it, and a version of
//! that invented here would be precisely the plausible-looking arithmetic this
//! project was rewritten to delete. A file that is not prepared is refused
//! with the name of the tool that prepares it.
//!
//! The search box is not chosen here either. A box decides which pocket is
//! being asked about, which makes it a scientific claim rather than a default;
//! with no box given this exits 2 and says so. `--box-from` computes one from
//! the atoms of a file the caller names — a known ligand, a site — which is
//! arithmetic on coordinates whose meaning still comes from whoever chose the
//! file.

use crate::exit::{Classify as _, Failure, Fault};
use crate::manifest;
use anyhow::{anyhow, Context, Result};
use opendna_engine::dock::{self, DockError, Docked, Scoring, Settings, Site};
use opendna_engine::pdbqt::{self, Atom};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// What `dock` was asked to do.
pub struct Request {
    /// Receptor, PDBQT, rigid.
    pub receptor: PathBuf,
    /// Ligand, PDBQT, prepared.
    pub ligand: PathBuf,
    /// Directory to write poses into.
    pub out_dir: PathBuf,
    /// Box centre, three coordinates, if given explicitly.
    pub centre: Option<Vec<f64>>,
    /// Box size, three lengths, if given explicitly.
    pub size: Option<Vec<f64>>,
    /// A file whose atoms the box is built around instead.
    pub box_from: Option<PathBuf>,
    /// How far past those atoms the box reaches, Ångström.
    pub padding: f64,
    /// Vina's random seed.
    pub seed: i32,
    /// Vina's exhaustiveness.
    pub exhaustiveness: u32,
    /// How many poses to ask for.
    pub num_modes: u32,
    /// Which scoring function.
    pub scoring: Scoring,
    /// Arguments passed to the engine verbatim, after the ones OpenDNA sets.
    pub engine_args: Vec<String>,
    /// Fail unless the installed engines match this lockfile.
    pub check: Option<PathBuf>,
    /// Write a manifest beside the poses.
    pub manifest: bool,
}

/// Dock the ligand into the receptor.
///
/// # Errors
/// Classified by whose problem it is: a missing or mismatched engine is the
/// installation's; an unprepared, unreadable or empty input is the input's,
/// and so is a box that misses the receptor; no box at all is a usage error;
/// and output that is not an answer to the question is a check that ran and
/// did not hold. An engine that simply failed is none of those, for the
/// reason [`fault_for`] gives.
pub fn run(args: &Request) -> Result<(), Failure> {
    let receptor = read_molecule(&args.receptor, Kind::Receptor)?;
    let ligand = read_molecule(&args.ligand, Kind::Ligand)?;

    let site = site(args, &ligand)?;
    site.validate().map_err(|e| Failure { fault: Fault::Input, error: anyhow!(e) })?;
    let inside = site.count_inside(&receptor.atoms);
    if inside == 0 {
        return Err(Failure { fault: Fault::Input, error: anyhow!(empty_box(&site, &receptor, args)) });
    }

    let engine = opendna_engine::discover(dock::requirement())
        .context("vina is needed to dock and nothing here docks without it")
        .blame(Fault::Install)?;
    if let Some(path) = &args.check {
        verify(path).blame(Fault::Install)?;
    }

    let settings = Settings {
        site,
        seed: args.seed,
        exhaustiveness: args.exhaustiveness,
        num_modes: args.num_modes,
        scoring: args.scoring,
    };

    eprintln!(
        "{} ({} atoms) into {} ({} atoms, {inside} of them in the box) through {}",
        args.ligand.display(),
        ligand.atoms.len(),
        args.receptor.display(),
        receptor.atoms.len(),
        engine.version
    );
    eprintln!(
        "Box: centre ({:.3}, {:.3}, {:.3}) A, size {:.3} x {:.3} x {:.3} A",
        site.centre[0], site.centre[1], site.centre[2], site.size[0], site.size[1], site.size[2]
    );

    let work = prepare_directories(&args.out_dir).blame(Fault::Unexpected)?;
    let engine_out = work.engine.join("poses.pdbqt");
    let command = dock::command(
        &engine,
        &absolute(&args.receptor),
        &absolute(&args.ligand),
        &engine_out,
        &settings,
        &args.engine_args,
    );
    let line = opendna_engine::command_line(&command);
    eprintln!("Running: {}", line.join(" "));

    let started = chrono::Utc::now();
    let clock = std::time::Instant::now();
    let docked = dock::run(command, &ligand.atoms, &receptor.atoms, &settings, &engine_out)
        .map_err(|e| Failure { fault: fault_for(&e), error: anyhow!(e) })?;
    let elapsed = clock.elapsed();

    let output = args.out_dir.join("poses.pdbqt");
    std::fs::write(&output, &docked.bytes)
        .with_context(|| format!("writing {}", output.display()))
        .blame(Fault::Unexpected)?;

    if args.manifest {
        manifest::write_dock(
            &manifest::DockRun {
                engine: &engine,
                command: &line,
                started,
                elapsed,
                receptor: manifest::DockInput {
                    label: &args.receptor.display().to_string(),
                    bytes: &receptor.bytes,
                    atoms: receptor.atoms.len(),
                },
                ligand: manifest::DockInput {
                    label: &args.ligand.display().to_string(),
                    bytes: &ligand.bytes,
                    atoms: ligand.atoms.len(),
                },
                settings: &settings,
                box_from: args.box_from.as_deref(),
                padding: args.box_from.as_ref().map(|_| args.padding),
                output: &output,
                docked: &docked,
                engine_file: &engine_out,
            },
            &output,
        )
        .blame(Fault::Unexpected)?;
    }

    report(&docked, &output, &work, args);
    Ok(())
}

/// Which of the two inputs is being read, for the message when it will not
/// read.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// The rigid receptor.
    Receptor,
    /// The prepared ligand.
    Ligand,
}

impl Kind {
    /// The tool that prepares this kind of file.
    fn preparation(self) -> &'static str {
        match self {
            Self::Receptor => {
                "Receptors are prepared with `prepare_receptor -r protein.pdb -o protein.pdbqt` \
                 from the ADFR suite"
            }
            Self::Ligand => {
                "Ligands are prepared with Meeko's `mk_prepare_ligand.py -i ligand.sdf \
                 -o ligand.pdbqt`"
            }
        }
    }
}

/// A file that has been read and parsed, with its bytes kept for hashing.
struct Molecule {
    /// Every atom in it.
    atoms: Vec<Atom>,
    /// The file's bytes, kept so the manifest can hash what was read rather
    /// than reading it a second time.
    bytes: Vec<u8>,
}

/// Read one PDBQT input, and refuse the things Vina would refuse later.
///
/// Checking here rather than letting the engine do it is worth the duplication
/// for one reason: Vina's message for an unprepared file is about a missing
/// `TORSDOF` keyword or an unparseable column, and does not say that the file
/// needs preparing or which tool does it.
fn read_molecule(path: &Path, kind: Kind) -> Result<Molecule, Failure> {
    let bytes =
        std::fs::read(path).with_context(|| format!("reading {}", path.display())).blame(Fault::Input)?;
    let text = String::from_utf8_lossy(&bytes);
    let label = path.display().to_string();
    let models = pdbqt::read(&text, &label)
        .map_err(|e| anyhow!(e))
        .with_context(|| kind.preparation().to_string())
        .blame(Fault::Input)?;

    if kind == Kind::Ligand {
        if models.len() > 1 {
            return Err(Failure {
                fault: Fault::Input,
                error: anyhow!(
                    "{label} holds {} models. This docks one ligand; a file of several is \
                     Vina's --batch, which OpenDNA does not drive.",
                    models.len()
                ),
            });
        }
        if models[0].torsdof.is_none() {
            return Err(Failure {
                fault: Fault::Input,
                error: anyhow!(
                    "{label} has no TORSDOF record, so it is not a prepared ligand -- Vina reads \
                     that record to know which bonds may rotate and refuses a file without it. {}.",
                    kind.preparation()
                ),
            });
        }
    }

    let atoms = models.iter().flat_map(|m| m.atoms.iter().cloned()).collect();
    Ok(Molecule { atoms, bytes })
}

/// Which box to search.
///
/// Three ways to get this wrong are refused rather than resolved: no box at
/// all, half a box, and two boxes. None of them has a safe default, because a
/// box that was not chosen is a question that was not asked.
fn site(args: &Request, ligand: &Molecule) -> Result<Site, Failure> {
    let usage = |message: String| Failure { fault: Fault::Usage, error: anyhow!(message) };

    let explicit = match (&args.centre, &args.size) {
        (Some(centre), Some(size)) => Some((centre.clone(), size.clone())),
        (None, None) => None,
        (Some(_), None) => {
            return Err(usage("--center was given without --size.".into()));
        }
        (None, Some(_)) => {
            return Err(usage("--size was given without --center.".into()));
        }
    };

    match (explicit, &args.box_from) {
        (Some(_), Some(_)) => {
            Err(usage("--center/--size and --box-from both describe the search box. Give one.".into()))
        }
        (Some((centre, size)), None) => {
            Ok(Site { centre: [centre[0], centre[1], centre[2]], size: [size[0], size[1], size[2]] })
        }
        (None, Some(reference)) => around(reference, args.padding),
        (None, None) => Err(usage(format!(
            "no search box. Give --center X Y Z --size X Y Z, or --box-from a file whose atoms \
             the box should enclose.\n\nThere is no default, because the box decides which pocket \
             is being asked about. A box around the whole receptor is a different experiment from \
             a box around one site, and choosing one here would put a scientific claim in the \
             program rather than in the hands of whoever ran it.\n\nThe ligand being docked has \
             {} atoms; its own extent is not the answer either, since it has not been placed yet.",
            ligand.atoms.len()
        ))),
    }
}

/// A box around the atoms of a reference file.
///
/// Reads PDBQT or PDB, by extension. A reference ligand is usually PDBQT
/// because it was prepared for a previous run; a set of site residues pulled
/// out of a structure is usually PDB.
fn around(reference: &Path, padding: f64) -> Result<Site, Failure> {
    let text = std::fs::read_to_string(reference)
        .with_context(|| format!("reading {}", reference.display()))
        .blame(Fault::Input)?;
    let label = reference.display().to_string();

    let points: Vec<[f64; 3]> = if reference.extension().is_some_and(|e| e.eq_ignore_ascii_case("pdbqt")) {
        pdbqt::read(&text, &label)
            .map_err(|e| anyhow!(e))
            .blame(Fault::Input)?
            .iter()
            .flat_map(|m| m.atoms.iter().map(|a| a.xyz))
            .collect()
    } else {
        let structure = opendna_io::pdb::read(&text)
            .with_context(|| format!("parsing {label} as PDB. --box-from reads PDBQT or PDB"))
            .blame(Fault::Input)?;
        structure
            .chains
            .iter()
            .flat_map(|c| c.residues.iter())
            .flat_map(|r| r.atoms.iter())
            .map(|a| [a.position.x, a.position.y, a.position.z])
            .collect()
    };

    if padding < 0.0 {
        return Err(Failure {
            fault: Fault::Usage,
            error: anyhow!("--padding is {padding}, which would shrink the box rather than grow it"),
        });
    }

    Site::around(&points, padding).ok_or_else(|| Failure {
        fault: Fault::Input,
        error: anyhow!("{label} has no atoms to build a box around"),
    })
}

/// The message for a box that does not touch the receptor.
///
/// It names the receptor's own extent, because the usual cause is coordinates
/// taken from a different frame of reference and the fix is visible as soon as
/// the two ranges are side by side.
fn empty_box(site: &Site, receptor: &Molecule, args: &Request) -> String {
    let points: Vec<[f64; 3]> = receptor.atoms.iter().map(|a| a.xyz).collect();
    let extent = Site::around(&points, 0.0);
    let where_from = if args.box_from.is_some() { "--box-from" } else { "--center/--size" };
    let mut message = format!(
        "the search box holds none of the receptor's {} atoms, so this run would score the \
         ligand against empty space.\n\nBox ({where_from}): centre ({:.3}, {:.3}, {:.3}), size \
         {:.3} x {:.3} x {:.3}",
        receptor.atoms.len(),
        site.centre[0],
        site.centre[1],
        site.centre[2],
        site.size[0],
        site.size[1],
        site.size[2]
    );
    if let Some(extent) = extent {
        let low = [
            extent.centre[0] - extent.size[0] / 2.0,
            extent.centre[1] - extent.size[1] / 2.0,
            extent.centre[2] - extent.size[2] / 2.0,
        ];
        let high = [
            extent.centre[0] + extent.size[0] / 2.0,
            extent.centre[1] + extent.size[1] / 2.0,
            extent.centre[2] + extent.size[2] / 2.0,
        ];
        let _ = write!(
            message,
            "\nReceptor:  x {:.3} to {:.3}, y {:.3} to {:.3}, z {:.3} to {:.3}",
            low[0], high[0], low[1], high[1], low[2], high[2]
        );
    }
    message
}

/// Where the run's files go.
struct Workspace {
    /// Everything the engine wrote, kept.
    engine: PathBuf,
}

/// Create the output directory and the one the engine writes into.
fn prepare_directories(out_dir: &Path) -> Result<Workspace> {
    let engine = out_dir.join("engine");
    std::fs::create_dir_all(&engine).with_context(|| format!("creating {}", engine.display()))?;
    Ok(Workspace { engine: absolute(&engine) })
}

/// A path the engine can resolve from its own working directory.
///
/// `absolute` rather than `canonicalize` for the reason `fold` gives: on
/// Windows the latter returns an extended-length path beginning `\\?\`, which
/// is correct and which a great deal of software mishandles.
fn absolute(path: &Path) -> PathBuf {
    std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf())
}

/// Check the installed engines against a lockfile.
fn verify(path: &Path) -> Result<()> {
    let pinned = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    opendna_engine::check(&pinned, &opendna_engine::discover_all())?;
    eprintln!("The installed engines match {}.", path.display());
    Ok(())
}

/// Whose problem a docking failure is.
///
/// An engine that exited non-zero is [`Fault::Unexpected`], for the same
/// reason `fold` gives: the cause could be the installation, the input or the
/// engine itself, and filing it under a category a caller would act on would
/// be guessing at the action.
///
/// Everything Vina did while exiting 0 is [`Fault::Checks`]. Those are the
/// cases where the engine reported success and the output is not an answer to
/// the question -- no poses at all, a pose of another molecule, poses outside
/// the box -- which is what exit code 5 is for.
fn fault_for(error: &DockError) -> Fault {
    match error {
        DockError::Box { .. } => Fault::Input,
        DockError::Failed { .. } | DockError::Io { .. } => Fault::Unexpected,
        DockError::NoPoses { .. }
        | DockError::WrongLigand { .. }
        | DockError::NoAffinity { .. }
        | DockError::OutOfOrder { .. }
        | DockError::TooManyPoses { .. }
        | DockError::OutsideBox { .. }
        | DockError::Pdbqt(_) => Fault::Checks,
    }
}

/// What the run produced, for someone reading the terminal.
fn report(docked: &Docked, output: &Path, work: &Workspace, args: &Request) {
    println!(
        "{:>4} {:>12} {:>9} {:>9}  {:>26}  {:>9}",
        "pose", "affinity", "rmsd l.b.", "rmsd u.b.", "centre (x, y, z)", "outside"
    );
    for pose in &docked.poses {
        println!(
            "{:>4} {:>12.3} {:>9.3} {:>9.3}  {:>26}  {:>9.2}",
            pose.model,
            pose.result.affinity,
            pose.result.rmsd_lb,
            pose.result.rmsd_ub,
            format!("{:.2}, {:.2}, {:.2}", pose.centroid[0], pose.centroid[1], pose.centroid[2]),
            pose.furthest_atom_outside
        );
    }
    println!(
        "\n{} pose(s) in {}. Affinity is kcal/mol as Vina's {} scoring function estimates it, \
         lower being better; the RMSD columns are each pose's distance from the best one. The \
         last column is how far the furthest atom of that pose reaches past a face of the search \
         box, which is ordinary and is reported rather than corrected.",
        docked.poses.len(),
        output.display(),
        args.scoring.flag()
    );
    println!(
        "\nThe affinity is a scoring-function estimate, not a measured binding constant, and \
         nothing here compared these poses with an experimental structure. {} of the receptor's \
         atoms were inside the box.",
        docked.receptor_atoms_in_box
    );
    println!("What the engine wrote is kept in {}.", work.engine.display());
    if args.manifest {
        println!("A .manifest.json beside the poses names the engine, the box and the seed.");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn request() -> Request {
        Request {
            receptor: PathBuf::from("r.pdbqt"),
            ligand: PathBuf::from("l.pdbqt"),
            out_dir: PathBuf::from("out"),
            centre: None,
            size: None,
            box_from: None,
            padding: 4.0,
            seed: 0,
            exhaustiveness: 8,
            num_modes: 9,
            scoring: Scoring::Vina,
            engine_args: Vec::new(),
            check: None,
            manifest: false,
        }
    }

    fn molecule() -> Molecule {
        let text = "ATOM      1  C1  UNL     1       1.000   2.000   3.000  1.00  0.00     0.000 C \n";
        let models = pdbqt::read(text, "l.pdbqt").unwrap();
        Molecule {
            atoms: models.iter().flat_map(|m| m.atoms.iter().cloned()).collect(),
            bytes: text.as_bytes().to_vec(),
        }
    }

    /// No box is a usage error that explains why there is no default, rather
    /// than a box chosen for the caller.
    #[test]
    fn no_box_is_refused_with_the_reason_there_is_no_default() {
        let error = site(&request(), &molecule()).unwrap_err();
        assert_eq!(error.fault, Fault::Usage);
        let text = error.error.to_string();
        assert!(text.contains("decides which pocket"), "{text}");
        assert!(text.contains("--box-from"), "{text}");
    }

    #[test]
    fn half_a_box_is_refused() {
        let mut args = request();
        args.centre = Some(vec![1.0, 2.0, 3.0]);
        let error = site(&args, &molecule()).unwrap_err();
        assert_eq!(error.fault, Fault::Usage);
        assert!(error.error.to_string().contains("without --size"), "{}", error.error);

        let mut args = request();
        args.size = Some(vec![20.0; 3]);
        assert!(site(&args, &molecule()).unwrap_err().error.to_string().contains("without --center"));
    }

    /// Two descriptions of one box is a question, not something to resolve by
    /// precedence.
    #[test]
    fn two_boxes_are_refused_rather_than_ranked() {
        let mut args = request();
        args.centre = Some(vec![0.0; 3]);
        args.size = Some(vec![20.0; 3]);
        args.box_from = Some(PathBuf::from("ref.pdbqt"));
        let error = site(&args, &molecule()).unwrap_err();
        assert_eq!(error.fault, Fault::Usage);
        assert!(error.error.to_string().contains("Give one"), "{}", error.error);
    }

    #[test]
    fn an_explicit_box_is_taken_as_given() {
        let mut args = request();
        args.centre = Some(vec![1.0, -2.0, 3.0]);
        args.size = Some(vec![18.0, 20.0, 22.0]);
        let site = site(&args, &molecule()).unwrap_or_else(|e| panic!("{}", e.error));
        assert_eq!(site.centre, [1.0, -2.0, 3.0]);
        assert_eq!(site.size, [18.0, 20.0, 22.0]);
    }

    /// The message for a box that misses the protein names both extents, so
    /// the mistake is visible without opening either file.
    #[test]
    fn a_box_that_misses_the_receptor_names_both_extents() {
        let site = Site { centre: [500.0; 3], size: [20.0; 3] };
        let message = empty_box(&site, &molecule(), &request());
        assert!(message.contains("none of the receptor's 1 atoms"), "{message}");
        assert!(message.contains("Receptor:  x 1.000 to 1.000"), "{message}");
        assert!(message.contains("--center/--size"), "{message}");
    }

    /// An engine that exits non-zero could be any of three different
    /// problems, and the exit code must not claim to know which.
    #[test]
    fn a_failing_engine_is_not_filed_as_an_install_or_input_problem() {
        let failed = DockError::Failed { status: "1".into(), tail: "Parse error".into() };
        assert_eq!(fault_for(&failed), Fault::Unexpected);
        assert_eq!(fault_for(&failed).code(), 1);
    }

    /// Everything Vina did while reporting success, and that is not an answer
    /// to the question, is a check that ran and did not hold.
    #[test]
    fn output_that_is_not_an_answer_exits_as_a_failed_check() {
        let nothing = DockError::NoPoses {
            path: PathBuf::from("out.pdbqt"),
            detail: "There is no such file.".into(),
            tail: "WARNING: Could not find any poses.".into(),
        };
        assert_eq!(fault_for(&nothing), Fault::Checks);
        assert_eq!(fault_for(&nothing).code(), 5);

        let wrong = DockError::WrongLigand {
            model: 1,
            path: PathBuf::from("out.pdbqt"),
            detail: "it has 2 atoms".into(),
        };
        assert_eq!(fault_for(&wrong), Fault::Checks);
    }
}
