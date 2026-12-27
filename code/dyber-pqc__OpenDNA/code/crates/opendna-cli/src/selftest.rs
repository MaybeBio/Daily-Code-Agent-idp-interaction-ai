//! Does this installation actually work on this machine?
//!
//! `opendna models` answers whether the right files are present and intact.
//! That is a different question from whether running them here produces the
//! right numbers. A head can verify perfectly and still give nonsense because
//! the machine resolved a different BLAS, because the GPU path is broken, or
//! because the embedding model in the cache is not the one the head expects.
//!
//! So this runs the heads over a bundled sequence and compares the results
//! against values recorded from a named build. It deliberately goes through
//! the same functions the `predict` subcommand calls, formatting included, so
//! a pass means the path a user takes works and not that some parallel test
//! harness does.
//!
//! It tests whichever heads are installed. It used to need all four and exit 3
//! with fewer, which was wrong for the ordinary case: a lab that licensed only
//! disorder could not check the head it had. A head that is absent now makes
//! its checks *not checked* and says so, which is the same thing this file
//! already did for a pinned value recorded from another build. A head that is
//! present but corrupt is still an install failure, because that is a broken
//! file rather than a choice not to install one.
//!
//! Two kinds of check, because they fail for different reasons:
//!
//! - **Invariants** must hold for any build of these heads. They are facts
//!   about ubiquitin and about the shape of the output, so they catch a
//!   transposed tensor, a truncated sequence, or a model that has stopped
//!   tracking structure at all.
//! - **Pinned values** are numbers measured from one specific build. They
//!   catch small numerical drift that an invariant would pass. They can only
//!   be checked against the build they were taken from, so against any other
//!   build they are reported as not checked rather than quietly skipped or
//!   wrongly failed.
//!
//! A retrain is therefore expected to leave the pinned checks unchecked until
//! someone records new values. That is the honest state: nobody has measured
//! what the new head does on this fixture yet.
//!
//! What a partial run cannot tell you is anything about the heads that are not
//! there, and the report says which those were rather than printing a bare
//! "passed" that reads like the whole installation was tested. Note also that
//! solubility has no invariant of its own -- it is one number per sequence,
//! with no shape or ordering to assert -- so an installation with only that
//! head gets its pinned value and nothing else.

use crate::exit::{Classify as _, Fault::Install};
use anyhow::{anyhow, bail, Context, Result};
use opendna_ml::esm2::ModelSize;
use opendna_ml::heads::Heads;
use std::path::Path;

/// Human ubiquitin (P0CG48 residues 1-76).
///
/// Chosen because it is the most thoroughly characterised small protein there
/// is: its fold, its hydrophobic core and its Ile44 patch are textbook, so the
/// invariants below are claims anyone can check against the literature rather
/// than against our own output.
const SEQUENCE: &str = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG";

/// The FASTA name, which the mutation fixture has to match.
const NAME: &str = "ubiquitin";

/// Buried hydrophobic core positions, 1-based.
///
/// Ile44 is left out on purpose. It is hydrophobic but sits on the surface —
/// it is the patch the proteasome and most ubiquitin-binding domains read — so
/// including it would weaken a claim that is otherwise unambiguous.
const CORE: [usize; 11] = [3, 5, 13, 15, 23, 43, 50, 56, 61, 67, 69];

/// Surface lysines, 1-based: the seven chain-forming sites.
const SURFACE: [usize; 7] = [6, 11, 27, 29, 33, 48, 63];

/// Mutations the stability check scores.
const MUTATIONS: [&str; 2] = ["L8P", "L8M"];

/// A number measured from one build of one head.
struct Pinned {
    /// Which head produced it.
    task: &'static str,
    /// The build id it was measured from. Checking against a different build
    /// would be comparing two models, not testing one.
    build: &'static str,
    /// What was measured, matching the label the run reports.
    what: &'static str,
    /// The recorded value.
    expected: f64,
    /// How far from it this machine may land.
    ///
    /// Wide enough to absorb a different BLAS, a different device, or a
    /// different floating-point summation order; narrow enough that the wrong
    /// model fails. The width is a judgement rather than a measurement — these
    /// values were recorded on one machine — so a failure that lands just
    /// outside is worth reporting rather than widening away.
    tolerance: f64,
}

/// Values measured on 2026-11-15, CPU, from the builds named here.
///
/// The positions are chosen rather than sampled. Disorder and burial are the
/// same architecture differing only in the squash on the output, so at some
/// positions one head's number is close enough to the other's that a pin there
/// would survive the two being swapped. These are positions where the two
/// disagree most, which is the case a pinned value has to catch and a file
/// checksum cannot.
///
/// They had to be chosen again when the disorder head was calibrated.
/// Calibration compresses the probabilities toward zero, which shrinks every
/// such gap: position 15's margin fell from over 0.25 to 0.027, and position 5
/// took its place at 0.129. A fixture's discriminating power is a property of
/// the model it was measured against, not of the fixture.
const PINNED: [Pinned; 9] = [
    Pinned {
        task: "disorder",
        build: "f7d99273e4b9b961",
        what: "disorder probability at 3",
        expected: 0.1594,
        tolerance: 0.01,
    },
    Pinned {
        task: "disorder",
        build: "f7d99273e4b9b961",
        what: "disorder probability at 5",
        expected: 0.1383,
        tolerance: 0.01,
    },
    Pinned {
        task: "disorder",
        build: "f7d99273e4b9b961",
        what: "disorder probability at 47",
        expected: 0.0705,
        tolerance: 0.01,
    },
    Pinned {
        task: "burial",
        build: "1853a82710875d5e",
        what: "accessibility at 5",
        expected: 0.0177,
        tolerance: 0.01,
    },
    Pinned {
        task: "burial",
        build: "1853a82710875d5e",
        what: "accessibility at 48",
        expected: 0.4376,
        tolerance: 0.01,
    },
    Pinned {
        task: "burial",
        build: "1853a82710875d5e",
        what: "accessibility at 47",
        expected: 0.6791,
        tolerance: 0.01,
    },
    Pinned {
        task: "stability",
        build: "0f87e0457b663d81",
        what: "ddg of L8P",
        expected: -0.779,
        tolerance: 0.05,
    },
    Pinned {
        task: "stability",
        build: "0f87e0457b663d81",
        what: "ddg of L8M",
        expected: 0.333,
        tolerance: 0.05,
    },
    // Above 100 because the head is an unbounded regressor on a percentage
    // scale, not a classifier. Recording what it actually says is the point.
    Pinned {
        task: "solubility",
        build: "5ecb3f9d62ea7fae",
        what: "solubility percent",
        expected: 100.1,
        tolerance: 1.0,
    },
];

/// What one check concluded.
enum Outcome {
    /// It held.
    Pass,
    /// It could not be made, with the reason.
    NotChecked(String),
    /// It did not hold, with what was seen.
    Fail(String),
}

/// One check and its result.
struct Check {
    what: String,
    outcome: Outcome,
}

impl Check {
    #[cfg(test)]
    fn pass(what: impl Into<String>) -> Self {
        Self { what: what.into(), outcome: Outcome::Pass }
    }

    /// Assert a claim, recording what was seen when it fails.
    fn holds(what: impl Into<String>, held: bool, saw: impl Into<String>) -> Self {
        let outcome = if held { Outcome::Pass } else { Outcome::Fail(saw.into()) };
        Self { what: what.into(), outcome }
    }

    fn not_checked(what: impl Into<String>, why: impl Into<String>) -> Self {
        Self { what: what.into(), outcome: Outcome::NotChecked(why.into()) }
    }
}

/// What the installed heads said about the fixture.
///
/// Every field is optional because every head is. `None` means the head is not
/// installed, which is reported rather than treated as a zero -- a default
/// would turn an absent head into a passing check about nothing.
struct Numbers {
    /// Per-residue disorder probability.
    probabilities: Option<Vec<f64>>,
    /// Per-residue relative solvent accessibility.
    accessibility: Option<Vec<f64>>,
    /// Whole-protein solubility percentage.
    percent: Option<f64>,
    /// One score per entry of `MUTATIONS`, in that order.
    ddg: Option<Vec<f64>>,
    /// Which task was run a second time for the determinism check, and whether
    /// the two runs agreed.
    ///
    /// The task is recorded because it is no longer always disorder: with that
    /// head absent the check runs against whatever is installed, and a report
    /// saying a second run agreed should name what was run.
    repeated: Option<(&'static str, bool)>,
    /// The threshold the head says to call a residue disordered at.
    threshold: f64,
}

/// Every measurement the run produced, labelled the way `PINNED` names them.
struct Measured {
    values: Vec<(&'static str, String, f64)>,
}

impl Measured {
    fn get(&self, task: &str, what: &str) -> Option<f64> {
        self.values.iter().find(|(t, w, _)| *t == task && w == what).map(|(_, _, v)| *v)
    }
}

/// Pull a numeric column out of a rendered table, keyed by position.
fn column(table: &crate::Table, column: &str) -> Result<Vec<f64>> {
    let index = table
        .columns
        .iter()
        .position(|c| *c == column)
        .ok_or_else(|| anyhow!("the result table has no {column} column"))?;
    table
        .rows
        .iter()
        .map(|row| {
            row.get(index)
                .ok_or_else(|| anyhow!("a row is missing its {column} field"))
                .and_then(|v| v.parse::<f64>().with_context(|| format!("parsing {v:?} as a number")))
        })
        .collect()
}

/// The value at a 1-based position, or NaN if the run is short.
///
/// NaN rather than a default, because every comparison against it is false:
/// a missing value reports as a failure instead of passing by accident.
fn at(values: &[f64], position: usize) -> f64 {
    values.get(position - 1).copied().unwrap_or(f64::NAN)
}

/// Mean of the values at the given 1-based positions.
fn mean_at(values: &[f64], positions: &[usize]) -> f64 {
    let total: f64 = positions.iter().filter_map(|p| values.get(p - 1)).sum();
    #[allow(clippy::cast_precision_loss)]
    let count = positions.len() as f64;
    total / count
}

/// Claims that must hold for any build of these heads.
///
/// Each one is either a fact about the output's shape or a fact about
/// ubiquitin. A head that has drifted a little passes all of them; a head that
/// is the wrong model, reading the wrong tensor, or truncating the sequence
/// fails one.
fn invariants(n: &Numbers) -> Vec<Check> {
    let residues = SEQUENCE.len();
    let mut checks = Vec::new();

    // Shape. A head that silently drops or duplicates residues produces a
    // table that reads correctly and is wrong at every position after the
    // first, which is the hardest kind of error to notice downstream.
    checks.push(needs("disorder returns one value per residue", "disorder", n.probabilities.as_ref(), |p| {
        (p.len() == residues, format!("{} values for {residues} residues", p.len()))
    }));
    checks.push(needs("burial returns one value per residue", "burial", n.accessibility.as_ref(), |a| {
        (a.len() == residues, format!("{} values for {residues} residues", a.len()))
    }));
    checks.push(needs("stability scores every mutation asked for", "stability", n.ddg.as_ref(), |d| {
        (d.len() == MUTATIONS.len(), format!("{} scores for {} mutations", d.len(), MUTATIONS.len()))
    }));

    // Scale. Both per-residue heads squash their output, so a value outside
    // the range means the wrong tensor is being read, not a bad prediction.
    checks.push(needs("disorder probabilities lie in [0, 1]", "disorder", n.probabilities.as_ref(), |p| {
        let off = p.iter().filter(|&&v| !(0.0..=1.0).contains(&v)).count();
        (off == 0, format!("{off} values outside the range"))
    }));
    checks.push(needs("accessibility lies in [0, 1.25]", "burial", n.accessibility.as_ref(), |a| {
        let off = a.iter().filter(|&&v| !(0.0..=1.25).contains(&v)).count();
        (off == 0, format!("{off} values outside the range"))
    }));

    // Structure. Ubiquitin's core is buried and its chain-forming lysines are
    // not. A head that has stopped reading structure at all passes every check
    // above and fails this one.
    checks.push(needs(
        "the hydrophobic core reads as less accessible than the surface lysines",
        "burial",
        n.accessibility.as_ref(),
        |a| {
            let (core, surface) = (mean_at(a, &CORE), mean_at(a, &SURFACE));
            (core + 0.1 < surface, format!("core {core:.3}, surface lysines {surface:.3}"))
        },
    ));

    // Biology. Ubiquitin is the textbook folded protein: a compact beta-grasp
    // domain with no intrinsic disorder. A head that calls a substantial part
    // of it disordered has stopped predicting disorder, and no tolerance on
    // three individual positions would notice.
    let threshold = n.threshold;
    checks.push(needs(
        "almost none of ubiquitin is called disordered",
        "disorder",
        n.probabilities.as_ref(),
        |p| {
            let called = p.iter().filter(|v| **v >= threshold).count();
            (
                called <= residues / 10,
                format!("{called} of {residues} residues called at threshold {threshold:.2}"),
            )
        },
    ));

    // Chemistry. A proline in the middle of ubiquitin's first beta strand
    // breaks the backbone hydrogen bonding; L8M is conservative. Any head
    // worth running puts them in this order.
    checks.push(needs("L8P is predicted more destabilising than L8M", "stability", n.ddg.as_ref(), |d| {
        let (l8p, l8m) = (at(d, 1), at(d, 2));
        (l8p < l8m, format!("L8P {l8p:+.3}, L8M {l8m:+.3}"))
    }));

    // Determinism. When this fails every number the installation produces is
    // unreproducible, and nothing else it reports matters. Which is why it is
    // run against whatever head is installed rather than against disorder
    // specifically: tied to one head, the most important check in this file
    // would go missing for exactly the partial installs this now supports.
    checks.push(match &n.repeated {
        None => Check::not_checked("a second identical run gives identical values", "no head is installed"),
        Some((task, agreed)) => Check::holds(
            format!("a second identical {task} run gives identical values"),
            *agreed,
            "the two runs differ".to_string(),
        ),
    });
    checks
}

/// A check that needs a head's output, reported as not checked without it.
///
/// The reason names the head, so the report distinguishes "this was not tested
/// because you did not install that head" from "this was tested and failed".
fn needs<T>(
    what: impl Into<String>,
    task: &str,
    value: Option<&T>,
    test: impl FnOnce(&T) -> (bool, String),
) -> Check {
    match value {
        None => Check::not_checked(what, format!("the {task} head is not installed")),
        Some(value) => {
            let (held, saw) = test(value);
            Check::holds(what, held, saw)
        }
    }
}

/// The recorded numbers, each against the build it was measured from.
///
/// `installed` is separate from `build_of` because both answer `None`-ish for
/// a head that is not there, and they are not the same finding. "Recorded for
/// burial build X, this install runs an unidentified build" is a true sentence
/// about a head whose metadata lacks a build id, and a false one about a head
/// nobody installed -- which would also be counted as numerical drift in the
/// summary, sending someone to re-record values for a head they do not have.
fn pinned(
    n: &Numbers,
    build_of: &impl Fn(&str) -> Option<String>,
    installed: &impl Fn(&str) -> bool,
) -> Vec<Check> {
    // An absent head is caught by `build_of` below, which returns None and
    // reports the pin as not checked, so these only have to avoid indexing a
    // vector that is not there. `at` on an empty slice gives NaN, which fails
    // every comparison rather than passing as a zero.
    let empty: Vec<f64> = Vec::new();
    let probabilities = n.probabilities.as_ref().unwrap_or(&empty);
    let accessibility = n.accessibility.as_ref().unwrap_or(&empty);
    let ddg = n.ddg.as_ref().unwrap_or(&empty);
    let measured = Measured {
        values: vec![
            ("disorder", "disorder probability at 3".into(), at(probabilities, 3)),
            ("disorder", "disorder probability at 5".into(), at(probabilities, 5)),
            ("disorder", "disorder probability at 47".into(), at(probabilities, 47)),
            ("burial", "accessibility at 5".into(), at(accessibility, 5)),
            ("burial", "accessibility at 47".into(), at(accessibility, 47)),
            ("burial", "accessibility at 48".into(), at(accessibility, 48)),
            ("stability", "ddg of L8P".into(), at(ddg, 1)),
            ("stability", "ddg of L8M".into(), at(ddg, 2)),
            ("solubility", "solubility percent".into(), n.percent.unwrap_or(f64::NAN)),
        ],
    };
    let mut checks = Vec::with_capacity(PINNED.len());
    for pin in &PINNED {
        if !installed(pin.task) {
            checks.push(Check::not_checked(pin.what, format!("the {} head is not installed", pin.task)));
            continue;
        }
        let installed = build_of(pin.task);
        if installed.as_deref() != Some(pin.build) {
            checks.push(Check::not_checked(
                pin.what,
                format!(
                    "recorded for {} build {}, this install runs {}",
                    pin.task,
                    pin.build,
                    installed.as_deref().unwrap_or("an unidentified build")
                ),
            ));
            continue;
        }
        let Some(saw) = measured.get(pin.task, pin.what) else {
            checks.push(Check::not_checked(pin.what, "the run produced no such value"));
            continue;
        };
        checks.push(Check::holds(
            format!("{} is {:.4} ± {}", pin.what, pin.expected, pin.tolerance),
            (saw - pin.expected).abs() <= pin.tolerance,
            format!("{saw:.4}, off by {:.4}", saw - pin.expected),
        ));
    }
    checks
}

/// Run every check and report.
///
/// # Errors
/// If a head is missing or corrupt, if the embedding model cannot be loaded,
/// or if any check fails. Failure is an error rather than a warning because
/// the whole purpose is to be runnable in an installation script.
///
/// With `offline` set it will not reach the network, so on a staged bundle it
/// tests the same files the predictions will use.
///
/// `device` is passed in rather than chosen here, so the same checks can be
/// run on the CPU and on a GPU and the two compared. A head that reproduces
/// its recorded numbers on one device and not the other is worth knowing
/// about, and nothing else would report it.
///
/// `budget` comes in for the same reason, though the fixture is a single
/// sequence and so has nothing to be batched with: passing it means the
/// self-test exercises whatever a real run on this machine would use rather
/// than a path of its own.
pub fn run(
    dir: &Path,
    embedder: ModelSize,
    offline: bool,
    device: candle_core::Device,
    budget: usize,
) -> Result<(), crate::exit::Failure> {
    let found = crate::inventory::scan(dir, embedder);
    // Absent and broken are different problems and get different answers. A
    // head nobody installed is a choice; a head whose files are there and do
    // not verify is an installation to fix before trusting any number from it,
    // so that stays an exit-3 failure even though the rest could be tested.
    let absent = |task: &str| !opendna_ml::heads::HeadFiles::in_dir(dir, task).exist();
    let broken: Vec<String> = found
        .iter()
        .filter(|h| !h.ready() && !absent(h.task))
        .map(|h| format!("  {:11} {}", h.task, h.describe()))
        .collect();
    if !broken.is_empty() {
        return Err(crate::exit::Failure {
            fault: crate::exit::Fault::Install,
            error: anyhow!(
                "these heads are installed but cannot be used, so this installation cannot be \
                 tested. In {}:\n{}",
                dir.display(),
                broken.join("\n")
            ),
        });
    }
    let testable: Vec<&'static str> = found.iter().filter(|h| h.ready()).map(|h| h.task).collect();
    if testable.is_empty() {
        return Err(crate::exit::Failure {
            fault: crate::exit::Fault::Install,
            // Names what a head is on disk rather than a command to run: there
            // is no install subcommand, heads are either downloaded or built by
            // the training workspace, and an error citing a flag that does not
            // exist is worse than one that says where to look.
            error: anyhow!(
                "no heads are installed in {}, so there is nothing to test. A head is four files \
                 there -- <task>.safetensors, .metadata.json, .metrics.json and .README.md -- and \
                 selftest checks whichever tasks are present. `opendna models` lists what it \
                 finds; models/README.md says where they come from.",
                dir.display()
            ),
        });
    }
    let has = |task: &str| testable.contains(&task);
    let missing: Vec<&str> = crate::inventory::TASKS.iter().copied().filter(|t| !has(t)).collect();
    let metadata_of = |task: &str| -> Option<opendna_ml::heads::HeadMetadata> {
        found.iter().find(|h| h.task == task).and_then(|h| h.metadata.clone())
    };
    let threshold = metadata_of("disorder")
        .and_then(|m| m.calibration.map(|c| c.threshold))
        .unwrap_or(crate::DISORDER_THRESHOLD);

    let build_of = |task: &str| -> Option<String> {
        found.iter().find(|h| h.task == task).and_then(|h| h.metadata.as_ref()).and_then(|m| m.build.clone())
    };

    let description = opendna_ml::device_description(&device);
    println!("Self-test on {description}");
    println!("Fixture: {NAME}, {} residues", SEQUENCE.len());
    println!("Testing: {}", testable.join(", "));
    if !missing.is_empty() {
        println!("Not installed, so not tested: {}", missing.join(", "));
    }

    let heads = Heads::load(dir, embedder, &device).blame(Install)?;
    let model = crate::staging::open_embedder(dir, embedder, &device, offline).blame(Install)?;
    println!(
        "Embedding model: {} ({})",
        embedder.repo(),
        if crate::staging::staged_embedder(dir).is_some() {
            "staged in the models directory"
        } else {
            "Hugging Face cache"
        }
    );
    let proteins = vec![(NAME.to_string(), SEQUENCE.to_string())];
    let measure = |task: &str| one_task(task, &proteins, &heads, &model, &device, budget, threshold);

    // Each installed head once, in TASKS order. Keyed by task rather than held
    // in named variables so that re-running one for the determinism check
    // below does not need a second copy of the same match.
    let mut measured: Vec<(&'static str, Vec<f64>)> = Vec::new();
    for task in crate::inventory::TASKS {
        if has(task) {
            measured.push((task, measure(task)?));
        }
    }
    let values = |task: &str| measured.iter().find(|(t, _)| *t == task).map(|(_, v)| v.clone());

    // Nothing here is sampled, so a second run on this machine has to agree
    // with the first. Disorder answers it when installed, which keeps a full
    // installation testing exactly what it tested before; otherwise whichever
    // head is here does, because tied to one head the most important check in
    // this file would go missing for precisely the partial installs this now
    // supports.
    let repeated = match measured.iter().find(|(t, _)| *t == "disorder").or_else(|| measured.first()) {
        None => None,
        Some((task, first)) => {
            let again = measure(task)?;
            Some((*task, *first == again))
        }
    };

    let numbers = Numbers {
        repeated,
        probabilities: values("disorder"),
        accessibility: values("burial"),
        percent: values("solubility").map(|v| at(&v, 1)),
        ddg: values("stability"),
        threshold,
    };

    let mut checks = invariants(&numbers);
    checks.extend(pinned(&numbers, &build_of, &has));
    report(&checks, &missing).blame(crate::exit::Fault::Checks)
}

/// One task's numbers, through the same calls `predict` makes.
///
/// Every task comes back as a vector so that one function covers all four and
/// the determinism check can re-run any of them; solubility's is one element,
/// which the caller takes with `at`.
fn one_task(
    task: &str,
    proteins: &[(String, String)],
    heads: &Heads,
    model: &opendna_ml::esm2::Esm2,
    device: &candle_core::Device,
    budget: usize,
    threshold: f64,
) -> Result<Vec<f64>, crate::exit::Failure> {
    Ok(match task {
        "disorder" => {
            let runs = crate::disorder(proteins, heads, model, device, budget, threshold).blame(Install)?;
            column(&crate::disorder_table(&runs, threshold, None), "probability").blame(Install)?
        }
        "burial" => {
            let table = crate::burial(proteins, heads, model, device, budget).blame(Install)?;
            column(&table, "accessibility").blame(Install)?
        }
        "solubility" => {
            let table = crate::solubility(proteins, heads, model, device, budget).blame(Install)?;
            column(&table, "solubility_percent").blame(Install)?
        }
        _ => {
            let mutations: Vec<(String, String)> =
                MUTATIONS.iter().map(|m| (NAME.to_string(), (*m).to_string())).collect();
            // Through the same resolution the CLI does, so the fixture
            // exercises the wild-type agreement check as well as the head.
            let resolved = crate::resolve_mutations(proteins, &mutations).blame(Install)?;
            let table = crate::stability(proteins, &resolved, heads, model, device).blame(Install)?;
            column(&table, "ddg_kcal_per_mol").blame(Install)?
        }
    })
}

/// Print the checks and decide the exit status.
///
/// `missing` names the heads that are not installed, so a passing partial run
/// says what it did not cover. A bare "9 passed" after testing one head of four
/// would be true and misleading, which is the failure mode this whole file
/// exists to avoid.
fn report(checks: &[Check], missing: &[&str]) -> Result<()> {
    println!();
    let mut failed = 0_usize;
    let mut unchecked = 0_usize;
    for check in checks {
        match &check.outcome {
            Outcome::Pass => println!("  {:<11} {}", "ok", check.what),
            Outcome::NotChecked(why) => {
                unchecked += 1;
                println!("  {:<11} {} — {why}", "not checked", check.what);
            }
            Outcome::Fail(saw) => {
                failed += 1;
                println!("  {:<11} {} — saw {saw}", "FAILED", check.what);
            }
        }
    }
    let passed = checks.len() - failed - unchecked;
    println!("\n{passed} passed, {failed} failed, {unchecked} not checked");
    if failed > 0 {
        bail!(
            "this installation does not reproduce its recorded results. Do not trust numbers from \
             it until that is explained: re-download the heads, and if the failures persist report \
             them with the machine, the device line above and this output."
        );
    }
    if !missing.is_empty() {
        println!(
            "\nNot tested: {}. {} not installed here, so nothing above says whether {} would \
             work on this machine. This is a pass for what is installed, not for OpenDNA.",
            missing.join(", "),
            if missing.len() == 1 { "That head is" } else { "Those heads are" },
            if missing.len() == 1 { "it" } else { "they" }
        );
    }
    // Said separately from the missing heads, because it is a different reason
    // for the same word in the output: these heads are here, and nobody has
    // recorded what they do on this fixture yet.
    let drifted = checks
        .iter()
        .filter(|c| matches!(&c.outcome, Outcome::NotChecked(why) if why.contains("recorded for")))
        .count();
    if drifted > 0 {
        println!(
            "\n{drifted} numeric check{} recorded from a build this install does not run, so \
             only the invariants cover {}. Record values for these builds to get the rest back.",
            if drifted == 1 { " was" } else { "s were" },
            if drifted == 1 { "it" } else { "them" }
        );
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// The fixture's positions have to name the residues the comments claim,
    /// or every structural check is about the wrong side chains.
    #[test]
    fn the_fixture_positions_name_the_residues_they_claim() {
        let residues: Vec<char> = SEQUENCE.chars().collect();
        assert_eq!(residues.len(), 76, "ubiquitin is 76 residues");
        for p in CORE {
            assert!(
                matches!(residues[p - 1], 'I' | 'L' | 'V' | 'F' | 'M'),
                "core position {p} is {}, not hydrophobic",
                residues[p - 1]
            );
        }
        for p in SURFACE {
            assert_eq!(residues[p - 1], 'K', "surface position {p} is not a lysine");
        }
        // The mutation labels have to agree with the sequence too, or the run
        // stops with a parse error rather than a result.
        assert_eq!(residues[7], 'L', "both fixture mutations are at L8");
    }

    #[test]
    fn a_pinned_value_exists_for_every_head() {
        for task in crate::inventory::TASKS {
            assert!(PINNED.iter().any(|p| p.task == task), "no pinned value for {task}");
        }
    }

    #[test]
    fn a_mean_over_positions_is_one_based() {
        let values = [0.0, 1.0, 2.0, 3.0];
        assert!((mean_at(&values, &[1, 2]) - 0.5).abs() < 1e-12);
        assert!((mean_at(&values, &[4]) - 3.0).abs() < 1e-12);
    }

    #[test]
    fn a_failing_check_makes_the_report_an_error() {
        let ok = report(&[Check::pass("something")], &[]);
        assert!(ok.is_ok());

        let bad = report(&[Check::holds("something", false, "a wrong number")], &[]);
        let err = bad.unwrap_err().to_string();
        assert!(err.contains("does not reproduce"), "{err}");

        // Not checked is not a failure: a retrained head has not been measured
        // on this fixture, which is different from being wrong on it.
        let partial = report(&[Check::not_checked("something", "another build")], &[]);
        assert!(partial.is_ok());
    }

    /// An absent head and a head on another build are both "not checked", and
    /// the reason must say which -- one asks you to install something, the
    /// other to record values. Conflating them sends people to re-measure a
    /// head they do not have.
    #[test]
    fn an_absent_head_is_not_reported_as_a_build_mismatch() {
        let n = Numbers {
            probabilities: None,
            accessibility: None,
            percent: None,
            ddg: None,
            repeated: None,
            threshold: 0.5,
        };
        // Nothing installed: every pin must blame the absence.
        let nothing = pinned(&n, &|_| None, &|_| false);
        assert_eq!(nothing.len(), PINNED.len());
        for check in &nothing {
            let Outcome::NotChecked(why) = &check.outcome else {
                panic!("{} was decided with no head installed", check.what);
            };
            assert!(why.contains("is not installed"), "{}: {why}", check.what);
            assert!(!why.contains("recorded for"), "{}: {why}", check.what);
        }

        // Installed, but no build id: that is the mismatch message, and it
        // must still be reachable.
        let unidentified = pinned(&n, &|_| None, &|_| true);
        for check in &unidentified {
            let Outcome::NotChecked(why) = &check.outcome else {
                panic!("{} was decided against an unknown build", check.what);
            };
            assert!(why.contains("recorded for"), "{}: {why}", check.what);
        }
    }

    /// A head nobody installed must not make the run fail. This is the whole
    /// point of the change: a lab with one head gets a verdict on that head.
    #[test]
    fn an_absent_head_does_not_fail_the_report() {
        let checks = [
            Check::pass("disorder works"),
            Check::not_checked("burial works", "the burial head is not installed"),
        ];
        assert!(report(&checks, &["burial", "solubility", "stability"]).is_ok());
    }

    /// A check that is present and wrong still fails, even when other heads
    /// are absent -- a partial install must not become a way to pass.
    #[test]
    fn a_failure_still_fails_when_other_heads_are_absent() {
        let checks = [Check::holds("disorder works", false, "a wrong number")];
        let err = report(&checks, &["burial"]).unwrap_err().to_string();
        assert!(err.contains("does not reproduce"), "{err}");
    }

    /// Every invariant must be attributable to a head, so that a partial
    /// install reports it as not checked rather than silently dropping it.
    /// Written against a `Numbers` with nothing in it: every check must come
    /// back not checked, and none may pass or fail on absent data.
    #[test]
    fn with_no_heads_every_invariant_is_not_checked() {
        let empty = Numbers {
            probabilities: None,
            accessibility: None,
            percent: None,
            ddg: None,
            repeated: None,
            threshold: 0.5,
        };
        let checks = invariants(&empty);
        assert!(!checks.is_empty(), "the invariants vanished entirely");
        for check in &checks {
            assert!(
                matches!(check.outcome, Outcome::NotChecked(_)),
                "{} was decided with no head installed",
                check.what
            );
        }
    }

    /// With every head's output present, nothing should report as not checked
    /// for want of a head -- the guards must not have broken the ordinary case.
    #[test]
    fn with_every_head_no_invariant_is_skipped_for_a_missing_head() {
        let n = Numbers {
            probabilities: Some(vec![0.05; SEQUENCE.len()]),
            accessibility: Some(vec![0.5; SEQUENCE.len()]),
            percent: Some(50.0),
            ddg: Some(vec![-2.0, -0.5]),
            repeated: Some(("disorder", true)),
            threshold: 0.5,
        };
        for check in &invariants(&n) {
            if let Outcome::NotChecked(why) = &check.outcome {
                assert!(!why.contains("not installed"), "{}: {why}", check.what);
            }
        }
    }

    /// The determinism check is the most important one here, so it must be
    /// made against whatever head is installed rather than disorder alone.
    #[test]
    fn determinism_is_checked_against_whichever_head_ran() {
        let only_burial = Numbers {
            probabilities: None,
            accessibility: Some(vec![0.5; SEQUENCE.len()]),
            percent: None,
            ddg: None,
            repeated: Some(("burial", true)),
            threshold: 0.5,
        };
        let checks = invariants(&only_burial);
        let determinism =
            checks.iter().find(|c| c.what.contains("second identical")).expect("no determinism check");
        assert!(matches!(determinism.outcome, Outcome::Pass), "{}", determinism.what);
        assert!(determinism.what.contains("burial"), "{}", determinism.what);
    }

    /// Disagreement between two runs of the same head is a failure, not a
    /// missing check.
    #[test]
    fn two_runs_that_disagree_fail() {
        let n = Numbers {
            probabilities: Some(vec![0.05; SEQUENCE.len()]),
            accessibility: None,
            percent: None,
            ddg: None,
            repeated: Some(("disorder", false)),
            threshold: 0.5,
        };
        let checks = invariants(&n);
        let determinism =
            checks.iter().find(|c| c.what.contains("second identical")).expect("no determinism check");
        assert!(matches!(determinism.outcome, Outcome::Fail(_)), "{}", determinism.what);
    }

    #[test]
    fn a_column_is_read_by_name_and_not_by_position() {
        let table = crate::Table {
            columns: vec!["name", "probability"],
            rows: vec![vec!["p".into(), "0.25".into()], vec!["p".into(), "0.75".into()]],
        };
        assert_eq!(column(&table, "probability").unwrap(), vec![0.25, 0.75]);
        assert!(column(&table, "absent").is_err());
    }
}
