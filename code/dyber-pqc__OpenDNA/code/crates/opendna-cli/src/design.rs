//! `opendna design`: sequences for a backbone, from `ProteinMPNN`.
//!
//! This is the one command that answers the question the other way round.
//! Everything else here takes a sequence and says something about it; this
//! takes coordinates and says what sequence would fold into them, which is
//! what protein engineering mostly consists of.
//!
//! The port is checked against the published model rather than argued about:
//! `crates/opendna-design/tests` reproduces the reference's encoder output to
//! 3.1e-6 and its log-probabilities to 2.3e-5 on two structures. What is
//! *not* checked by anything, here or there, is whether a designed sequence
//! folds. Nothing in this repository can tell you that, and the output says
//! so.
//!
//! There is no fallback. Without the converted weights this exits 3 naming the
//! file it looked for, because a sequence from something that is not the model
//! would read exactly like a sequence from the model.

use crate::exit::{Classify as _, Failure, Fault};
use crate::manifest;
use anyhow::{anyhow, bail, Context, Result};
use opendna_design::{native_sequence, Backbone, Model, ALPHABET, WEIGHTS_SHA256};
use rand::{RngExt as _, SeedableRng as _};
use serde_json::json;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Where the converted checkpoint is expected under the models directory.
///
/// The name is the reference's own, kept so that which of its checkpoints this
/// is stays visible: `v_48_020` is 48 neighbours trained with 0.2 A of
/// backbone noise, and its siblings behave differently.
const DEFAULT_WEIGHTS: &str = "proteinmpnn/v_48_020.safetensors";

/// How to render the designs.
#[derive(Copy, Clone, PartialEq, Eq, clap::ValueEnum)]
pub enum Shape {
    /// FASTA, with each design's numbers in its description line.
    Fasta,
    /// One JSON object, carrying the per-position log-probabilities and the
    /// caveats as fields.
    Json,
}

/// What `design` was asked to do.
pub struct Request {
    /// Structure file to read -- PDB or mmCIF.
    pub input: PathBuf,
    /// Which chain to design.
    pub chain: String,
    /// The converted checkpoint. `None` looks under the models directory.
    pub weights: Option<PathBuf>,
    /// The models directory, for the default checkpoint location.
    pub models: PathBuf,
    /// How many sequences to produce.
    pub designs: usize,
    /// Sampling temperature. At or below zero it decodes greedily.
    pub temperature: f64,
    /// Seed for the decoding orders and the sampling.
    pub seed: u64,
    /// Where to write. `None` is standard output.
    pub output: Option<PathBuf>,
    /// How to render it.
    pub shape: Shape,
    /// Whether to write a manifest beside `output`.
    pub manifest: bool,
}

/// One design and what can honestly be said about it.
struct Designed {
    /// The sequence, in one-letter codes.
    sequence: String,
    /// The order positions were decoded in.
    order: Vec<usize>,
    /// Fraction of positions matching the deposited sequence.
    recovery: f64,
    /// Mean log-probability, at temperature one, of the residues chosen.
    ///
    /// The model's own confidence in what it picked, independent of the
    /// temperature it was picked at. Comparable between designs of the same
    /// backbone; not between backbones, because a longer or differently packed
    /// chain is a different problem.
    confidence: f64,
    /// Per-position log-probabilities at temperature one.
    log_probs: Vec<Vec<f32>>,
}

/// What the checkpoint beside the weights says they are.
struct Checkpoint {
    /// The file the model was loaded from.
    path: PathBuf,
    /// The published `.pt` it was converted from, when a `provenance.json`
    /// records one.
    source: Option<String>,
    /// That file's digest, when recorded.
    source_sha256: Option<String>,
    /// Whether the recorded source digest is the checkpoint this port was
    /// written against.
    source_known: bool,
}

/// Design sequences for one chain.
///
/// # Errors
///
/// A missing, unreadable or mismatched checkpoint is the installation's
/// problem; an unreadable structure, a chain that is not there, or a residue
/// with an incomplete backbone is the input's.
pub fn run(args: &Request) -> Result<(), Failure> {
    let started = chrono::Utc::now();
    let clock = std::time::Instant::now();

    if args.designs == 0 {
        return Err(Failure { fault: Fault::Usage, error: anyhow!("--designs 0 would produce nothing") });
    }

    let text = std::fs::read_to_string(&args.input)
        .with_context(|| format!("reading {}", args.input.display()))
        .blame(Fault::Input)?;
    let structure = opendna_io::read_structure(&text)
        .with_context(|| format!("parsing {}", args.input.display()))
        .blame(Fault::Input)?;

    let where_from = || format!("reading chain {} of {}", args.chain, args.input.display());
    let backbone =
        Backbone::from_structure(&structure, &args.chain).with_context(where_from).blame(Fault::Input)?;
    let native = native_sequence(&structure, &args.chain).with_context(where_from).blame(Fault::Input)?;

    if backbone.is_empty() {
        return Err(Failure {
            fault: Fault::Input,
            error: anyhow!(
                "chain {} of {} has no amino-acid residues to design",
                args.chain,
                args.input.display()
            ),
        });
    }
    // Both come from one filter inside the design crate, so this cannot
    // differ -- which is why it is worth asserting rather than assuming. If a
    // later change broke the pairing, every recovery figure below would be
    // computed against a sequence shifted from its own coordinates and would
    // still look like a percentage.
    if native.len() != backbone.len() {
        return Err(Failure {
            fault: Fault::Unexpected,
            error: anyhow!(
                "chain {} read as {} residues of backbone and {} of sequence",
                args.chain,
                backbone.len(),
                native.len()
            ),
        });
    }

    let checkpoint = resolve(args).blame(Fault::Install)?;
    let model = Model::load(&checkpoint.path)
        .with_context(|| format!("loading {}", checkpoint.path.display()))
        .blame(Fault::Install)?;

    let designs = produce(&model, &backbone, &native, args)?;

    let native_letters: String = native.iter().map(|&index| ALPHABET.as_bytes()[index] as char).collect();
    let in_file = structure.chain(&args.chain).map_or(0, |c| c.residues.len());

    let rendered = match args.shape {
        Shape::Fasta => render_fasta(args, &designs, &native_letters, in_file, &checkpoint),
        Shape::Json => render_json(args, &designs, &native_letters, in_file, &checkpoint),
    };

    let digest = manifest::sha256(text.as_bytes());
    deliver(args, &rendered, &backbone, &digest, in_file, &checkpoint, &designs, started, clock)
}

/// Produce the designs.
///
/// One generator for the whole run, so a seed reproduces the set of designs
/// and not merely each one in isolation: designs come out in order and the
/// generator is not restarted between them.
///
/// # Errors
///
/// Only if the forward pass fails, which at this point means a tensor
/// operation went wrong rather than anything about the request.
fn produce(
    model: &Model,
    backbone: &Backbone,
    native: &[usize],
    args: &Request,
) -> Result<Vec<Designed>, Failure> {
    let mut rng = rand::rngs::StdRng::seed_from_u64(args.seed);
    let mut designs = Vec::with_capacity(args.designs);

    for _ in 0..args.designs {
        // A fresh random decoding order per design, which is what the
        // reference does. The order decides what each position gets to see, so
        // a fixed order would give the same backbone the same answer for
        // reasons that have nothing to do with the structure.
        let order = shuffled(backbone.len(), &mut rng);
        let design = model
            .design(backbone, &order, args.temperature, &mut rng)
            .with_context(|| format!("designing chain {}", args.chain))
            .blame(Fault::Unexpected)?;

        let sequence: String =
            design.sequence.iter().map(|&index| ALPHABET.as_bytes()[index] as char).collect();
        let matched = design.sequence.iter().zip(native).filter(|(a, b)| a == b).count();
        #[allow(clippy::cast_precision_loss)]
        let recovery = matched as f64 / native.len() as f64;
        let chosen: f64 =
            design.sequence.iter().zip(&design.log_probs).map(|(&i, row)| f64::from(row[i])).sum();
        #[allow(clippy::cast_precision_loss)]
        let confidence = chosen / design.sequence.len() as f64;

        designs.push(Designed { sequence, order, recovery, confidence, log_probs: design.log_probs });
    }
    Ok(designs)
}

/// Write the rendered designs, and the manifest that says what produced them.
///
/// # Errors
///
/// If the output or its manifest cannot be written.
#[allow(clippy::too_many_arguments)]
fn deliver(
    args: &Request,
    rendered: &str,
    backbone: &Backbone,
    input_sha256: &str,
    in_file: usize,
    checkpoint: &Checkpoint,
    designs: &[Designed],
    started: chrono::DateTime<chrono::Utc>,
    clock: std::time::Instant,
) -> Result<(), Failure> {
    match &args.output {
        None => print!("{rendered}"),
        Some(path) => {
            std::fs::write(path, rendered)
                .with_context(|| format!("writing {}", path.display()))
                .blame(Fault::Unexpected)?;
            if args.manifest {
                let run = manifest::DesignRun {
                    started,
                    elapsed: clock.elapsed(),
                    input: &args.input,
                    input_sha256,
                    chain: &args.chain,
                    residues: backbone.len(),
                    residues_in_chain: in_file,
                    neighbours: backbone.neighbour_count(),
                    weights: &checkpoint.path,
                    weights_source: checkpoint.source.as_deref(),
                    weights_source_sha256: checkpoint.source_sha256.as_deref(),
                    weights_source_known: checkpoint.source_known,
                    temperature: args.temperature,
                    seed: args.seed,
                    output: path,
                    rendered,
                    designs: designs.len(),
                    recovery: designs.iter().map(|d| d.recovery).collect(),
                };
                let written = manifest::write_design(&run, path).blame(Fault::Unexpected)?;
                eprintln!("Wrote {} and {}", path.display(), written.display());
            } else {
                eprintln!("Wrote {}", path.display());
            }
        }
    }

    Ok(())
}

/// Find the checkpoint and check it is the one it says it is.
///
/// # Errors
///
/// If the file is not there, naming where it looked and how to make one; or if
/// a `provenance.json` beside it records a digest the file does not have.
fn resolve(args: &Request) -> Result<Checkpoint> {
    let path = args.weights.clone().unwrap_or_else(|| args.models.join(DEFAULT_WEIGHTS));
    if !path.is_file() {
        bail!(
            "no design checkpoint at {}. The weights are not redistributed by OpenDNA: fetch \
             v_48_020.pt from https://github.com/dauparas/ProteinMPNN (MIT) and convert it with\n\
             \n\
             \u{20} python scripts/convert_proteinmpnn.py --weights v_48_020.pt --out {}\n\
             \n\
             or pass --weights with the converted file.",
            path.display(),
            path.parent().unwrap_or(Path::new(".")).display()
        );
    }

    let beside = path.with_file_name("provenance.json");
    // Absent is not an error. A checkpoint converted somewhere else and copied
    // in on its own still loads, and the manifest then says plainly that its
    // source was not recorded rather than implying it was checked.
    let Ok(text) = std::fs::read_to_string(&beside) else {
        return Ok(Checkpoint { path, source: None, source_sha256: None, source_known: false });
    };
    let doc: serde_json::Value =
        serde_json::from_str(&text).with_context(|| format!("parsing {}", beside.display()))?;

    // Present and wrong is an error. The converter wrote this digest from the
    // bytes it had just saved, so a file that no longer matches it has been
    // replaced or damaged since, and loading it anyway would produce sequences
    // nothing can account for.
    if let Some(expected) = doc.get("converted_sha256").and_then(serde_json::Value::as_str) {
        let bytes = std::fs::read(&path).with_context(|| format!("reading {}", path.display()))?;
        let found = manifest::sha256(&bytes);
        if found != expected {
            bail!(
                "{} has SHA-256 {found}, but the {} beside it records {expected}. The checkpoint \
                 has been replaced or damaged since it was converted.",
                path.display(),
                beside.display()
            );
        }
    }

    let source = doc.get("source").and_then(serde_json::Value::as_str).map(ToOwned::to_owned);
    let source_sha256 = doc.get("source_sha256").and_then(serde_json::Value::as_str).map(ToOwned::to_owned);
    let source_known = source_sha256.as_deref() == Some(WEIGHTS_SHA256);
    Ok(Checkpoint { path, source, source_sha256, source_known })
}

/// A uniformly random decoding order.
///
/// Fisher-Yates from the run's one generator, so the orders are part of what
/// the seed reproduces.
fn shuffled(length: usize, rng: &mut impl rand::Rng) -> Vec<usize> {
    let mut order: Vec<usize> = (0..length).collect();
    for i in (1..length).rev() {
        order.swap(i, rng.random_range(0..=i));
    }
    order
}

/// What the numbers in this output do and do not mean.
///
/// Carried in every output file and every manifest, because a FASTA of
/// designed sequences read a month later says nothing about where it came
/// from, and sequence recovery is the figure most likely to be mistaken for a
/// success rate.
const LIMITATIONS: [&str; 5] = [
    "Nothing here says whether a designed sequence folds. The model was trained to recover \
     sequences from backbones, and this repository has no way to test a design experimentally \
     or computationally.",
    "Sequence recovery is agreement with the deposited sequence, which is one solution to this \
     backbone and not the only one. A low recovery is not by itself a worse design, and a high \
     one is not a validated design.",
    "Confidence is the model's mean log-probability for the residues it chose. It compares \
     designs of the same backbone with each other. It is not calibrated, and it does not compare \
     across backbones.",
    "The backbone is taken as given, including its errors. A structure with missing density, a \
     poorly refined loop, or coordinates from a prediction is designed against exactly as if it \
     were measured.",
    "One chain at a time. The published model conditions on every chain in an assembly, and \
     designing a chain out of its complex ignores the interface it was shaped by.",
];

/// Render the designs as FASTA.
fn render_fasta(
    args: &Request,
    designs: &[Designed],
    native: &str,
    in_file: usize,
    checkpoint: &Checkpoint,
) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "; opendna design {}", env!("CARGO_PKG_VERSION"));
    let _ = writeln!(out, "; backbone: {} chain {}", args.input.display(), args.chain);
    // Said this way round because the plain version -- "76 of 134" -- reads as
    // if 58 amino acids had been dropped. In 1UBQ's chain A the other 58 are
    // waters, and a reader should not have to open the file to find that out.
    if in_file == native.len() {
        let _ = writeln!(out, "; {} residues, all of them designed", native.len());
    } else {
        let _ = writeln!(
            out,
            "; {} amino acids designed; the chain's other {} records are not amino acids \
             (waters, ligands or modified residues) and are not part of the graph",
            native.len(),
            in_file - native.len()
        );
    }
    let _ = writeln!(out, "; model: ProteinMPNN {}", describe(checkpoint));
    let _ = writeln!(
        out,
        "; temperature {}, seed {}",
        if args.temperature <= 0.0 { "0 (greedy)".to_string() } else { args.temperature.to_string() },
        args.seed
    );
    for line in LIMITATIONS {
        let _ = writeln!(out, "; {line}");
    }
    let _ = writeln!(out, ">native description=\"the deposited sequence, for comparison\"");
    for chunk in wrapped(native) {
        let _ = writeln!(out, "{chunk}");
    }
    for (number, design) in designs.iter().enumerate() {
        let _ = writeln!(
            out,
            ">design_{} recovery={:.3} confidence={:.3} length={}",
            number + 1,
            design.recovery,
            design.confidence,
            design.sequence.len()
        );
        for chunk in wrapped(&design.sequence) {
            let _ = writeln!(out, "{chunk}");
        }
    }
    out
}

/// Sixty residues to a line, which is what every other FASTA writer here does.
fn wrapped(sequence: &str) -> impl Iterator<Item = &str> {
    sequence.as_bytes().chunks(60).map(|chunk| {
        // Every byte is an ASCII letter from the alphabet, so this cannot
        // split a character.
        std::str::from_utf8(chunk).unwrap_or("")
    })
}

/// One line saying which checkpoint this is.
fn describe(checkpoint: &Checkpoint) -> String {
    match (&checkpoint.source, checkpoint.source_known) {
        (Some(name), true) => format!("{name}, the published checkpoint this port was written against"),
        (Some(name), false) => {
            format!("{name}, which is NOT the checkpoint this port was checked against")
        }
        (None, _) => format!(
            "{}, whose source is not recorded (no provenance.json beside it)",
            checkpoint.path.display()
        ),
    }
}

/// Render the designs as one JSON object.
fn render_json(
    args: &Request,
    designs: &[Designed],
    native: &str,
    in_file: usize,
    checkpoint: &Checkpoint,
) -> String {
    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "task": "design",
        "backbone": {
            "path": args.input.display().to_string().replace('\\', "/"),
            "chain": args.chain,
            "residues_designed": native.len(),
            "residues_in_chain": in_file,
            "native_sequence": native,
        },
        "model": {
            "name": "ProteinMPNN",
            "upstream": "https://github.com/dauparas/ProteinMPNN",
            "licence": "MIT",
            "checkpoint": checkpoint.path.display().to_string().replace('\\', "/"),
            "source": checkpoint.source,
            "source_sha256": checkpoint.source_sha256,
            "source_is_the_checked_one": checkpoint.source_known,
        },
        "sampling": {
            "temperature": args.temperature,
            "greedy": args.temperature <= 0.0,
            "seed": args.seed,
            "alphabet": ALPHABET,
            "omitted": "X",
        },
        "designs": designs.iter().enumerate().map(|(number, design)| json!({
            "name": format!("design_{}", number + 1),
            "sequence": design.sequence,
            "recovery": (design.recovery * 1e6).round() / 1e6,
            "confidence": (design.confidence * 1e6).round() / 1e6,
            "decoding_order": design.order,
            "log_probs": design.log_probs,
        })).collect::<Vec<_>>(),
        "limitations": LIMITATIONS,
    });
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}
