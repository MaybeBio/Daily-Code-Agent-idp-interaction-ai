//! `opendna md`: molecular dynamics through an installed OpenMM.
//!
//! The third command that drives external software, and the first where the
//! software is a library rather than a program. OpenMM has no command line, so
//! there is nothing to pass flags to and nothing that makes its own choices:
//! the force field, the integrator, the timestep, the constraints and the
//! treatment of non-bonded interactions all have to come from somewhere. Here
//! they come from the caller, through a Python program this binary carries,
//! writes out beside every result and records by digest. The method is a file
//! anyone can read, not a description of one.
//!
//! What follows from that is the shape of this command. There is no default
//! force field, for the same reason `dock` has no default search box: naming
//! one decides what the energies mean. A timestep longer than the constraints
//! support is refused rather than run, because that run finishes and is wrong.
//! And nothing here prepares a structure -- no hydrogens are added, no loops
//! built, no protonation states chosen, no solvent or counter-ions placed. A
//! file that is not ready is refused with the name of the tool that readies
//! it.
//!
//! What a run of this produces is a trajectory and some energies. It is not a
//! measurement of stability, affinity or anything else: those come from
//! analyses that sit on top of dynamics, and none of them is here.

use crate::exit::{Classify as _, Failure, Fault};
use crate::manifest;
use anyhow::{anyhow, Context, Result};
use opendna_core::Structure;
use opendna_engine::md::{self, Constraints, MdError, Settings, Simulated};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// What `md` was asked to do.
pub struct Request {
    /// A prepared PDB: hydrogens present, solvated if it is to be solvated.
    pub input: PathBuf,
    /// Directory to write the run into.
    pub out_dir: PathBuf,
    /// Force field XML names, in the order OpenMM should load them.
    pub forcefields: Vec<String>,
    /// Dynamics steps after minimisation. Zero minimises and stops.
    pub steps: u64,
    /// How often to sample, in steps.
    pub report_every: u64,
    /// Thermostat target, kelvin.
    pub temperature: f64,
    /// Timestep, femtoseconds.
    pub timestep: f64,
    /// Langevin friction, per picosecond.
    pub friction: f64,
    /// Which bonds are held rigid.
    pub constraints: Constraints,
    /// Let water flex, rather than holding it rigid.
    pub flexible_water: bool,
    /// Non-bonded cutoff in nm, for a periodic system.
    pub cutoff: f64,
    /// Minimiser iteration cap; zero means until it converges.
    pub minimise_iterations: u64,
    /// OpenMM platform to demand, or `None` to let it choose.
    pub platform: Option<String>,
    /// Seed for the integrator and the starting velocities.
    pub seed: i32,
    /// Run a structure that has no hydrogens in it at all.
    pub allow_no_hydrogens: bool,
    /// Fail unless the installed engines match this lockfile.
    pub check: Option<PathBuf>,
    /// Write a manifest beside the result.
    pub manifest: bool,
}

/// Minimise, then run dynamics.
///
/// # Errors
/// Classified by whose problem it is: a missing or mismatched interpreter is
/// the installation's; an unreadable or unprepared structure is the input's; a
/// request that cannot mean what it says is a usage error; and anything the
/// run reported while exiting cleanly is a check that ran and did not hold.
/// Refuses a cutoff the periodic box cannot hold.
///
/// A periodic input is run under PME, and OpenMM will not build a context
/// whose cutoff is more than half the shortest box edge. Without this it
/// still refuses -- but as a Python traceback asking to be reported, which a
/// real run of a 1.44 nm water box showed. The box is read here straight out
/// of the `CRYST1` record rather than through the structure, which does not
/// carry one. Only an orthogonal box is checked: for anything else the
/// engine's own refusal is what the user gets.
fn box_allows_cutoff(bytes: &[u8], cutoff_nm: f64) -> Result<(), Failure> {
    let text = String::from_utf8_lossy(bytes);
    let Some(line) = text.lines().find(|l| l.starts_with("CRYST1")) else { return Ok(()) };
    if line.len() < 54 {
        return Ok(());
    }
    let number = |from: usize, to: usize| line.get(from..to)?.trim().parse::<f64>().ok();
    let (Some(a), Some(b), Some(c)) = (number(6, 15), number(15, 24), number(24, 33)) else {
        return Ok(());
    };
    let angles = [number(33, 40), number(40, 47), number(47, 54)];
    if !angles.iter().all(|angle| angle.is_some_and(|value| (value - 90.0).abs() < 0.001)) {
        return Ok(());
    }
    let shortest_nm = a.min(b).min(c) / 10.0;
    if cutoff_nm * 2.0 > shortest_nm {
        return Err(Failure {
            fault: Fault::Usage,
            error: anyhow!(
                "the input is periodic with a shortest box edge of {shortest_nm:.3} nm, and a \
                 non-bonded cutoff of {cutoff_nm} nm is more than half of it. OpenMM will not \
                 build that system. Pass --cutoff below {:.3}, or solvate the structure in a \
                 larger box",
                shortest_nm / 2.0
            ),
        });
    }
    Ok(())
}

pub fn run(args: &Request) -> Result<(), Failure> {
    let (structure, bytes) = read_structure(&args.input)?;
    let atoms = count_atoms(&structure);
    hydrogens(&structure, args)?;

    let settings = settings(args);
    settings.validate().map_err(|e| Failure { fault: Fault::Usage, error: anyhow!(e) })?;
    box_allows_cutoff(&bytes, args.cutoff)?;

    let engine = opendna_engine::discover(md::requirement())
        .context(
            "an interpreter that can `import openmm` is needed to run dynamics, and nothing \
             here integrates anything without it",
        )
        .blame(Fault::Install)?;
    if let Some(path) = &args.check {
        verify(path).blame(Fault::Install)?;
    }

    let work = prepare_directories(&args.out_dir).blame(Fault::Unexpected)?;
    describe(args, &engine, atoms, &settings);

    let command = md::prepare(&engine, &absolute(&args.input), &work.engine, &settings)
        .map_err(|e| Failure { fault: Fault::Unexpected, error: anyhow!(e) })?;
    let line = opendna_engine::command_line(&command);
    eprintln!("Running: {}", line.join(" "));

    let started = chrono::Utc::now();
    let clock = std::time::Instant::now();
    let simulated = md::run(command, &structure, &settings, &work.engine)
        .map_err(|e| Failure { fault: fault_for(&e), error: anyhow!(e) })?;
    let elapsed = clock.elapsed();

    let written = publish(&simulated, &args.out_dir).blame(Fault::Unexpected)?;

    if args.manifest {
        let label = args.input.display().to_string();
        manifest::write_md(
            &manifest::MdRun {
                engine: &engine,
                command: &line,
                started,
                elapsed,
                input: &label,
                input_bytes: &bytes,
                input_atoms: atoms,
                script_digest: &md::script_digest(),
                settings: &settings,
                simulated: &simulated,
                written: &written,
            },
            &written.first().map_or_else(|| args.out_dir.join("md"), Clone::clone),
        )
        .blame(Fault::Unexpected)?;
    }

    report(&simulated, &written, &work, args);
    Ok(())
}

/// Read the structure, keeping the bytes so the manifest can hash what was
/// read rather than reading it again.
fn read_structure(path: &Path) -> Result<(Structure, Vec<u8>), Failure> {
    let bytes =
        std::fs::read(path).with_context(|| format!("reading {}", path.display())).blame(Fault::Input)?;
    let text = String::from_utf8_lossy(&bytes);
    let structure = opendna_io::pdb::read(&text)
        .map_err(|e| anyhow!(e))
        .with_context(|| {
            format!(
                "{} is not a PDB this can read. OpenMM reads PDB and PDBx/mmCIF; this command \
                 takes PDB.",
                path.display()
            )
        })
        .blame(Fault::Input)?;
    Ok((structure, bytes))
}

fn count_atoms(structure: &Structure) -> usize {
    structure.chains.iter().flat_map(|c| c.residues.iter()).map(|r| r.atoms.len()).sum()
}

/// Refuse a structure with no hydrogens in it at all.
///
/// OpenDNA cannot know whether the named force field wants them: that is the
/// force field's business, and a united-atom one does not. What it can see is
/// the overwhelmingly common case -- a structure straight from the PDB, run
/// against an all-atom force field -- where OpenMM fails several seconds in
/// with a message about a missing template for residue 1 and no indication
/// that the fix is to add hydrogens or which tool adds them.
fn hydrogens(structure: &Structure, args: &Request) -> Result<(), Failure> {
    if args.allow_no_hydrogens {
        return Ok(());
    }
    let any = structure
        .chains
        .iter()
        .flat_map(|c| c.residues.iter())
        .flat_map(|r| r.atoms.iter())
        .any(|a| a.element.eq_ignore_ascii_case("H"));
    if any {
        return Ok(());
    }
    Err(Failure {
        fault: Fault::Input,
        error: anyhow!(
            "{} contains no hydrogen atoms, and an all-atom force field cannot parameterise a \
             structure without them -- OpenMM will fail partway in with a message about a \
             missing residue template. Hydrogens are added, missing atoms built and protonation \
             states chosen with `pdbfixer --pdb {} --add-atoms heavy --add-residues --output \
             prepared.pdb`, or with PDBFixer's Python interface, which is also where you choose \
             the pH. OpenDNA does not do any of that: which tautomer a histidine is at pH 7 is a \
             scientific choice, not a default. Pass --allow-no-hydrogens if the force field you \
             named is united-atom or coarse-grained and this is deliberate.",
            args.input.display(),
            args.input.display()
        ),
    })
}

fn settings(args: &Request) -> Settings {
    Settings {
        forcefields: args.forcefields.clone(),
        steps: args.steps,
        report_every: args.report_every,
        temperature_k: args.temperature,
        timestep_fs: args.timestep,
        friction_per_ps: args.friction,
        constraints: args.constraints,
        rigid_water: !args.flexible_water,
        nonbonded_cutoff_nm: args.cutoff,
        minimise_iterations: args.minimise_iterations,
        platform: args.platform.clone(),
        seed: args.seed,
    }
}

/// Say what is about to run, before it runs.
fn describe(args: &Request, engine: &opendna_engine::Engine, atoms: usize, settings: &Settings) {
    eprintln!("{} ({atoms} atoms) through {}", args.input.display(), engine.version);
    eprintln!("Force field: {}", settings.forcefields.join(" + "));
    if settings.steps == 0 {
        eprintln!("Minimisation only: no dynamics will run.");
    } else {
        let ps = (settings.steps as f64) * settings.timestep_fs / 1000.0;
        eprintln!(
            "Dynamics: {} steps x {} fs = {ps:.3} ps at {} K, constraints {}, seed {}",
            settings.steps,
            settings.timestep_fs,
            settings.temperature_k,
            settings.constraints.flag(),
            settings.seed
        );
    }
}

/// Where the engine's work lives.
struct Workspace {
    /// Everything the engine wrote, kept, including the script it ran.
    engine: PathBuf,
}

fn prepare_directories(out_dir: &Path) -> Result<Workspace> {
    let engine = out_dir.join("engine");
    std::fs::create_dir_all(&engine).with_context(|| format!("creating {}", engine.display()))?;
    Ok(Workspace { engine: absolute(&engine) })
}

fn absolute(path: &Path) -> PathBuf {
    std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf())
}

/// Copy the structures the engine wrote up beside the manifest, byte for byte.
fn publish(simulated: &Simulated, out_dir: &Path) -> Result<Vec<PathBuf>> {
    let mut written = Vec::new();
    let sources =
        [simulated.final_structure.as_ref(), Some(&simulated.minimised), simulated.trajectory.as_ref()];
    for source in sources.into_iter().flatten() {
        let Some(name) = source.file_name() else { continue };
        let destination = out_dir.join(name);
        std::fs::copy(source, &destination)
            .with_context(|| format!("copying {} to {}", source.display(), destination.display()))?;
        written.push(destination);
    }
    Ok(written)
}

fn verify(path: &Path) -> Result<()> {
    let pinned = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    opendna_engine::check(&pinned, &opendna_engine::discover_all())?;
    eprintln!("The installed engines match {}.", path.display());
    Ok(())
}

/// Whose problem each failure is.
///
/// The split is the one the other engine commands use. An interpreter that
/// fell over, or a file that could not be read, is unanticipated: exit 1, with
/// what it said. Everything else here happened while the run exited 0 — a
/// structure that came back with different atoms, an energy that is not a
/// number, a thermostat that never acted, a report that does not describe the
/// run that was asked for. Those are checks that ran and did not hold: exit 5.
fn fault_for(error: &MdError) -> Fault {
    match error {
        MdError::Refused { .. } => Fault::Input,
        MdError::Failed { .. } | MdError::Io { .. } => Fault::Unexpected,
        MdError::NoReport { .. }
        | MdError::Report { .. }
        | MdError::AtomCount { .. }
        | MdError::NotFinite { .. }
        | MdError::EnergyRose { .. }
        | MdError::Frames { .. }
        | MdError::TrajectoryFrames { .. }
        | MdError::TrajectoryAtoms { .. }
        | MdError::Temperature { .. } => Fault::Checks,
    }
}

/// What happened, for somebody reading the terminal.
fn report(simulated: &Simulated, written: &[PathBuf], work: &Workspace, args: &Request) {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "{} on {}: {} atoms, {} degrees of freedom, {} constraints, {}",
        simulated.openmm_version,
        simulated.platform,
        simulated.atoms,
        simulated.degrees_of_freedom,
        simulated.constraints,
        simulated.nonbonded_method
    );
    let _ = writeln!(
        out,
        "Potential energy: {:.3} kJ/mol as given, {:.3} constrained, {:.3} after minimisation",
        simulated.potential_as_given_kj_per_mol,
        simulated.potential_before_kj_per_mol,
        simulated.potential_after_minimisation_kj_per_mol
    );

    if !simulated.frames.is_empty() {
        let _ = writeln!(out, "{:>12} {:>16} {:>16} {:>9}", "step", "potential", "kinetic", "T (K)");
        for frame in &simulated.frames {
            let _ = writeln!(
                out,
                "{:>12} {:>16.3} {:>16.3} {:>9.1}",
                frame.step, frame.potential_kj_per_mol, frame.kinetic_kj_per_mol, frame.temperature_k
            );
        }
        if let Some(mean) = simulated.mean_temperature_k {
            let _ =
                writeln!(out, "Mean temperature: {mean:.1} K against a target of {:.1} K", args.temperature);
        }
    }
    if let Some(moved) = simulated.max_displacement_angstrom {
        let _ = writeln!(out, "Furthest any atom moved: {moved:.3} A (reported, not checked)");
    }
    for path in written {
        let _ = writeln!(out, "Wrote {}", path.display());
    }
    let _ = writeln!(out, "The script that ran and its settings are in {}", work.engine.display());
    print!("{out}");
}
