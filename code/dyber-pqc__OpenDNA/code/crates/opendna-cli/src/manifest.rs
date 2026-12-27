//! A machine-readable record of one run.
//!
//! The `#` comments on an output file say which head produced it, which is
//! enough for a person reading the file. It is not enough to reproduce the
//! run or to answer a question about it a year later: which input, which
//! bytes of input, which build of the head, which embedding model, on what,
//! for how long. Those are the questions a reviewer asks, and reconstructing
//! them from a shell history nobody kept is how a result stops being
//! defensible.
//!
//! So every run that writes an output file writes a manifest beside it. It is
//! JSON because something else has to read it — a pipeline collecting
//! provenance, a lab notebook, a script checking that two runs used the same
//! model. One run, one file, no appending: a manifest that several processes
//! write to is a manifest with a race in it.
//!
//! Inputs and outputs are hashed from the bytes in memory rather than by
//! re-reading the files, so the digests describe what was actually used even
//! when the input came from a pipe and has no path at all.
//!
//! The embedding model is the one thing not hashed by default. It is 568 MB
//! and digesting it takes about as long as a small run, so the manifest
//! records its path and size, uses the digest a staged bundle already wrote
//! down when there is one, and otherwise says plainly that it was not
//! recorded. An absent field with a reason is honest; a missing field someone
//! assumes was checked is not.

use anyhow::{Context, Result};
use opendna_ml::heads::{HeadFiles, HeadMetadata};
use serde_json::json;
use std::path::{Path, PathBuf};

/// Where the manifest for an output file goes.
///
/// `out.csv` becomes `out.manifest.json`, matching how the CAID path already
/// places its provenance sidecar, so the two conventions do not differ.
pub fn path_for(output: &Path) -> PathBuf {
    output.with_extension("manifest.json")
}

/// A path as the manifest states it.
///
/// Forward slashes throughout, even on Windows. A path joined from a
/// forward-slash argument comes out mixed — `C:/work/bundle\\disorder.safetensors`
/// — which is valid for the operating system and awkward for everything that
/// reads the manifest afterwards.
fn shown(path: &Path) -> String {
    let text = path.display().to_string();
    // Windows verbatim prefix. The cache resolver hands back paths the
    // operating system canonicalised, which carry `\\?\` -- and replacing the
    // separators below turns that into `//?/H:/...`, which reads like a
    // malformed URL in a file a person is meant to check. The prefix says
    // nothing a reader needs; the path without it is the same file.
    let text = text.strip_prefix(r"\\?\").map_or(text.as_str(), |rest| rest);
    text.replace('\\', "/")
}

/// SHA-256 of bytes already in hand.
pub fn sha256(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    format!("{:x}", hasher.finalize())
}

/// What the run read.
pub struct Input<'a> {
    /// The path, or `-` for standard input.
    pub label: &'a str,
    /// The bytes as read, which is what gets hashed.
    pub bytes: &'a [u8],
    /// How many sequences were parsed out of it.
    pub sequences: usize,
    /// Total residues across them.
    pub residues: usize,
}

/// Which embedding model was used, and how well it can be identified.
pub struct Embedder {
    /// The Hugging Face repository the head names.
    pub repo: &'static str,
    /// Where the files came from, for a reader who has to find them again.
    pub source: &'static str,
    /// The weights file, when it is a path we resolved ourselves.
    pub weights: Option<PathBuf>,
    /// Its size in bytes, which is free to record and catches a truncated
    /// copy even without a digest.
    pub bytes: Option<u64>,
    /// Its SHA-256, when something already knew it.
    pub digest: Option<String>,
    /// Where that digest came from, or why there is none.
    pub digest_source: &'static str,
}

/// Everything one run should be able to say about itself.
pub struct Run<'a> {
    /// Which property was predicted.
    pub task: &'a str,
    /// The device description, as reported to the user.
    pub device: &'a str,
    /// When the run started, in UTC. Local time in a manifest compared across
    /// machines is a trap.
    pub started: chrono::DateTime<chrono::Utc>,
    /// How long it took, wall clock.
    pub elapsed: std::time::Duration,
    /// Padded tokens per embedding batch.
    ///
    /// Recorded because it changes the results: padding alters the order of
    /// floating-point sums, so two runs of the same input at different
    /// settings produce files that differ in the last digit of a few values.
    /// Without this the manifest would claim to identify a run it could not
    /// distinguish from a slightly different one.
    pub batch_tokens: usize,
    /// Sequences per chunk, for a run that used a checkpoint.
    ///
    /// Recorded for the same reason as `batch_tokens`: it decides which
    /// sequences are embedded together, and that changes the last digit of a
    /// few values. A run without a checkpoint has no chunking and records
    /// nothing here, which is a different run from one chunked at any size.
    pub chunk: Option<usize>,
    /// The input.
    pub input: Input<'a>,
    /// Where the table was written, if anywhere.
    pub output: Option<&'a Path>,
    /// The rendered table, hashed as the output.
    pub rendered: &'a str,
    /// How many data rows it holds.
    pub rows: usize,
    /// The mutation file, for stability runs.
    pub mutations: Option<&'a Path>,
    /// The head's recorded identity.
    pub head: &'a HeadMetadata,
    /// Where the head's files are.
    pub files: &'a HeadFiles,
    /// The embedding model.
    pub embedder: &'a Embedder,
    /// The card's limitations, carried so the manifest alone is enough to
    /// state what the numbers do not cover.
    pub limitations: &'a [String],
    /// The head's licence, as its card declares it.
    ///
    /// Part of what a methods section has to say about a number: one of these
    /// heads is trained on share-alike data and released on the same terms,
    /// and a result travelling without that is a result somebody may
    /// redistribute without knowing they have an obligation.
    pub license: Option<opendna_ml::heads::License>,
}

/// Render the manifest.
pub fn render(run: &Run<'_>) -> String {
    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "manifest_version": 1,
        "task": run.task,
        "run": {
            "started_utc": run.started.to_rfc3339_opts(chrono::SecondsFormat::Secs, true),
            "seconds": (run.elapsed.as_millis() as f64) / 1000.0,
            "device": run.device,
            "batch_tokens": run.batch_tokens,
            "chunk": run.chunk,
            // The arguments as given, so the run can be repeated verbatim.
            // Not the resolved paths: what was typed is what a reader needs to
            // recognise, and the resolved values are recorded separately.
            "arguments": std::env::args().skip(1).collect::<Vec<_>>(),
        },
        "input": {
            "path": run.input.label.replace('\\', "/"),
            "sha256": sha256(run.input.bytes),
            "bytes": run.input.bytes.len(),
            "sequences": run.input.sequences,
            "residues": run.input.residues,
        },
        "mutations": run.mutations.map(|p| json!({ "path": shown(p) })),
        "output": run.output.map(|p| json!({
            "path": shown(p),
            "sha256": sha256(run.rendered.as_bytes()),
            "bytes": run.rendered.len(),
            "rows": run.rows,
        })),
        "head": {
            "task": run.head.task,
            "version": run.head.version,
            "build": run.head.build,
            "weights_sha256": run.head.weights_sha256,
            "weights_path": shown(&run.files.weights),
            "with_burial": run.head.with_burial,
            "license": run.license.as_ref().map(|l| json!({
                "name": l.label(),
                "link": l.link,
                "share_alike": l.share_alike(),
                // The question a redistributor actually has. `share_alike`
                // answers "is this copyleft"; this answers "does passing it
                // on carry conditions", which a licence can do without being
                // copyleft at all.
                "carries_obligations": l.carries_obligations(),
            })),
        },
        "embedding_model": {
            "repo": run.embedder.repo,
            "source": run.embedder.source,
            "weights_path": run.embedder.weights.as_deref().map(shown),
            "bytes": run.embedder.bytes,
            "sha256": run.embedder.digest,
            "sha256_source": run.embedder.digest_source,
        },
        "limitations": run.limitations,
    });
    // Pretty-printed: a manifest ends up in a diff and in a code review.
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}

/// Write the manifest beside `output`.
///
/// # Errors
/// If the file cannot be written. This is an error rather than a warning: a
/// run that produced a table and silently failed to record what made it has
/// produced a number nobody can place, which is the thing this exists to
/// prevent.
pub fn write(run: &Run<'_>, output: &Path) -> Result<PathBuf> {
    let path = path_for(output);
    std::fs::write(&path, render(run)).with_context(|| format!("writing {}", path.display()))?;
    Ok(path)
}

/// What one folded structure should be able to say about itself.
///
/// Nothing here is a head or an embedding model, so none of [`Run`]'s fields
/// fit. What has to be identified instead is the engine — which one, which
/// version it reported, the digest of the file invoked and how much that
/// digest covers — and the sequence the returned chain was checked against.
pub struct FoldRun<'a> {
    /// Which engine was driven, by the name OpenDNA uses for it.
    pub folder: &'a str,
    /// The engine as discovered.
    pub engine: &'a opendna_engine::Engine,
    /// The command as run, program first.
    pub command: &'a [String],
    /// When it started, UTC.
    pub started: chrono::DateTime<chrono::Utc>,
    /// Wall clock for the whole batch, not for this one structure: the
    /// engines fold a file at a time and do not report per-sequence timings,
    /// and dividing by the sequence count would be an invention.
    pub elapsed: std::time::Duration,
    /// The input file, hashed whole, so every structure from one run points
    /// back at the same bytes.
    pub input: Input<'a>,
    /// The FASTA name of this sequence.
    pub name: &'a str,
    /// The sequence that was sent, as written.
    pub sequence: &'a str,
    /// Where the structure was written.
    pub output: &'a Path,
    /// Its bytes, which are the engine's bytes unchanged.
    pub bytes: &'a [u8],
    /// The engine's own file, kept rather than deleted.
    pub source: &'a Path,
    /// Mean B-factor over the chain's Ca atoms.
    pub mean_ca_b_factor: f64,
    /// Residues in the returned chain.
    pub residues: usize,
}

/// Render a fold manifest.
pub fn render_fold(run: &FoldRun<'_>) -> String {
    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "manifest_version": 1,
        "task": "fold",
        "run": {
            "started_utc": run.started.to_rfc3339_opts(chrono::SecondsFormat::Secs, true),
            "seconds": (run.elapsed.as_millis() as f64) / 1000.0,
            "seconds_covers": "the whole batch; the engines do not report per-sequence timings",
            "arguments": std::env::args().skip(1).collect::<Vec<_>>(),
            "engine_command": run.command,
        },
        "engine": {
            "name": run.folder,
            "version": run.engine.version,
            "path": shown(&run.engine.path),
            "sha256": run.engine.sha256,
            "identification": match run.engine.identification {
                opendna_engine::Identification::Executable => "executable",
                opendna_engine::Identification::EntryPoint => "entry-point",
            },
            "identification_covers": match run.engine.identification {
                opendna_engine::Identification::Executable =>
                    "the digest identifies the program that ran",
                opendna_engine::Identification::EntryPoint =>
                    "the digest identifies the entry point only, not the environment behind it; \
                     the version string carries the rest of the identity",
            },
        },
        "input": {
            "path": run.input.label.replace('\\', "/"),
            "sha256": sha256(run.input.bytes),
            "bytes": run.input.bytes.len(),
            "sequences": run.input.sequences,
            "residues": run.input.residues,
        },
        "sequence": {
            "name": run.name,
            "residues": run.sequence.len(),
            "one_letter": run.sequence,
        },
        "output": {
            "path": shown(run.output),
            "sha256": sha256(run.bytes),
            "bytes": run.bytes.len(),
            "engine_file": shown(run.source),
            "chain_residues": run.residues,
            "mean_ca_b_factor": (run.mean_ca_b_factor * 1000.0).round() / 1000.0,
        },
        "verification": "the chain in the output was parsed and its sequence compared with the \
                         input residue by residue; the file was matched to this sequence by those \
                         residues rather than by its filename",
        "limitations": [
            "This is a predicted model, not an experimental structure.",
            "OpenDNA did not fold anything. It ran the engine named above and checked that the \
             chain that came back is the sequence that was sent.",
            "mean_ca_b_factor is the mean of the B-factor column over the chain's Ca atoms. \
             ESMFold and ColabFold both write their per-residue confidence (pLDDT) there, but \
             nothing here verified what this engine meant by that column, and the value is the \
             engine's own estimate of its own output.",
        ],
    });
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}

/// Write the fold manifest beside `output`.
///
/// # Errors
/// If the file cannot be written, for the same reason as [`fn@write`].
pub fn write_fold(run: &FoldRun<'_>, output: &Path) -> Result<PathBuf> {
    let path = path_for(output);
    std::fs::write(&path, render_fold(run)).with_context(|| format!("writing {}", path.display()))?;
    Ok(path)
}

/// What produced a `humanness` table.
///
/// There is no head here and no embedding model, because nothing is predicted:
/// the measure is a lookup against a prevalence table. So this manifest records
/// the table instead, which is the only thing that decides what the numbers
/// mean.
pub struct HumannessRun<'a> {
    /// When the run started.
    pub started: chrono::DateTime<chrono::Utc>,
    /// How long it took.
    pub elapsed: std::time::Duration,
    /// The sequences that were scored.
    pub input: Input<'a>,
    /// Where the prevalence table came from.
    pub table: &'a Path,
    /// The table's digest, so a later run can be shown to have used the same
    /// one.
    pub table_sha256: &'a str,
    /// How many donors it counts.
    pub donors: u32,
    /// How many peptides it holds.
    pub peptides: usize,
    /// Which threshold the reported identity was computed at.
    pub stringency: &'a str,
    /// Where the table was written, if anywhere.
    pub output: Option<&'a Path>,
    /// The rendered output, hashed into the manifest.
    pub rendered: &'a str,
    /// How many sequences were scored.
    pub rows: usize,
}

/// Render the manifest for a `humanness` run.
pub fn render_humanness(run: &HumannessRun<'_>) -> String {
    let smallest = if run.donors == 0 { 0.0 } else { 1.0 / f64::from(run.donors) };
    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "manifest_version": 1,
        "task": "humanness",
        "run": {
            "started_utc": run.started.to_rfc3339_opts(chrono::SecondsFormat::Secs, true),
            "seconds": (run.elapsed.as_millis() as f64) / 1000.0,
            "arguments": std::env::args().skip(1).collect::<Vec<_>>(),
            "stringency": run.stringency,
        },
        "input": {
            "path": run.input.label.replace('\\', "/"),
            "sha256": sha256(run.input.bytes),
            "bytes": run.input.bytes.len(),
            "sequences": run.input.sequences,
            "residues": run.input.residues,
        },
        "table": {
            "path": shown(run.table),
            "sha256": run.table_sha256,
            "donors": run.donors,
            "peptides": run.peptides,
            // The floor on what a prevalence can say. A threshold finer than
            // this is refused rather than reported, and a reader of the
            // manifest should be able to check that for themselves.
            "smallest_expressible_prevalence": (smallest * 1e6).round() / 1e6,
        },
        "output": run.output.map(|p| json!({
            "path": shown(p),
            "sha256": sha256(run.rendered.as_bytes()),
            "bytes": run.rendered.len(),
            "rows": run.rows,
        })),
        "model": serde_json::Value::Null,
        "model_covers": "none. Nothing was trained and nothing was predicted: every number here \
                         is a count of donors in the table named above.",
        "limitations": [
            "Prevalence is the fraction of the table's donors whose repertoire contains that \
             exact peptide. It is a count, not a prediction, so there is no accuracy to quote \
             and no uncertainty to report.",
            "A low prevalence means the peptide was not seen in those donors' sampled sequences, \
             not that no human has it.",
            "A high prevalence means the peptide occurs in human repertoires, not that an \
             antibody carrying it is safe or non-immunogenic.",
            "The table's donor units are shallow, so every prevalence is biased down and these \
             scores are not comparable with published OASis values.",
            "Heavy chains only. Light chains have their own germline repertoire and are not \
             covered.",
        ],
    });
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}

/// Write the humanness manifest beside `output`.
///
/// # Errors
/// If the file cannot be written, for the same reason as [`fn@write`].
pub fn write_humanness(run: &HumannessRun<'_>, output: &Path) -> Result<PathBuf> {
    let path = path_for(output);
    std::fs::write(&path, render_humanness(run)).with_context(|| format!("writing {}", path.display()))?;
    Ok(path)
}

/// What produced a `design` output file.
///
/// No head and no embedding model: the only thing that decides what these
/// sequences are is which `ProteinMPNN` checkpoint produced them, so that is
/// what this records -- the converted file, the published `.pt` it came from
/// when that was written down, and whether that `.pt` is the one the port was
/// checked against.
///
/// The seed and the temperature are here because they are the whole of the
/// run's randomness. With the same checkpoint, the same structure, the same
/// chain and the same seed, the designs are the same designs.
pub struct DesignRun<'a> {
    /// When the run started.
    pub started: chrono::DateTime<chrono::Utc>,
    /// How long it took.
    pub elapsed: std::time::Duration,
    /// The structure that was designed against.
    pub input: &'a Path,
    /// Its digest, hashed from the bytes that were read.
    pub input_sha256: &'a str,
    /// Which chain.
    pub chain: &'a str,
    /// How many residues were designed.
    pub residues: usize,
    /// How many residues that chain has in the file, which is larger when the
    /// chain holds waters, ligands or modified residues.
    pub residues_in_chain: usize,
    /// Neighbours per residue in the graph, clamped to the chain length.
    pub neighbours: usize,
    /// The checkpoint that was loaded.
    pub weights: &'a Path,
    /// The published file it was converted from, if recorded.
    pub weights_source: Option<&'a str>,
    /// That file's digest, if recorded.
    pub weights_source_sha256: Option<&'a str>,
    /// Whether that digest is the checkpoint this port was written against.
    pub weights_source_known: bool,
    /// The sampling temperature.
    pub temperature: f64,
    /// The seed for the decoding orders and the draws.
    pub seed: u64,
    /// Where the designs were written.
    pub output: &'a Path,
    /// The rendered output, hashed into the manifest.
    pub rendered: &'a str,
    /// How many designs were produced.
    pub designs: usize,
    /// Each design's sequence recovery, in the order they were written.
    pub recovery: Vec<f64>,
}

/// Render the manifest for a `design` run.
pub fn render_design(run: &DesignRun<'_>) -> String {
    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "manifest_version": 1,
        "task": "design",
        "run": {
            "started_utc": run.started.to_rfc3339_opts(chrono::SecondsFormat::Secs, true),
            "seconds": (run.elapsed.as_millis() as f64) / 1000.0,
            "arguments": std::env::args().skip(1).collect::<Vec<_>>(),
            "temperature": run.temperature,
            "greedy": run.temperature <= 0.0,
            "seed": run.seed,
        },
        "input": {
            "path": shown(run.input),
            "sha256": run.input_sha256,
            "chain": run.chain,
            "residues_designed": run.residues,
            "residues_in_chain": run.residues_in_chain,
            "neighbours": run.neighbours,
        },
        "output": {
            "path": shown(run.output),
            "sha256": sha256(run.rendered.as_bytes()),
            "bytes": run.rendered.len(),
            "designs": run.designs,
            "recovery": run.recovery.iter().map(|r| (r * 1e6).round() / 1e6).collect::<Vec<_>>(),
        },
        "model": {
            "name": "ProteinMPNN",
            "upstream": "https://github.com/dauparas/ProteinMPNN",
            "licence": "MIT",
            "checkpoint": shown(run.weights),
            "source": run.weights_source,
            "source_sha256": run.weights_source_sha256,
            "source_is_the_checked_one": run.weights_source_known,
        },
        "model_covers": "backbone-conditioned sequence design. The model was trained to recover \
                         native sequences from backbone coordinates; it was not trained, and is \
                         not evaluated here, on whether its sequences fold.",
        "limitations": [
            "Nothing in this run says whether a designed sequence folds. There is no \
             computational or experimental check of that anywhere in this repository.",
            "Sequence recovery is agreement with the deposited sequence, which is one solution \
             to this backbone rather than the solution. It is not a success rate.",
            "Confidence is an uncalibrated mean log-probability. It ranks designs of the same \
             backbone against each other and says nothing across backbones.",
            "The backbone is taken as given, errors included. Missing density, a badly refined \
             loop and coordinates from a prediction are all designed against as measured fact.",
            "One chain at a time. The published model conditions on a whole assembly, so a chain \
             designed out of its complex ignores the interface that shaped it.",
            "The unknown residue X is taken off the table before each position is chosen, which \
             is the reference's default. The recorded log-probabilities are unmasked.",
        ],
    });
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}

/// Write the design manifest beside `output`.
///
/// # Errors
/// If the file cannot be written, for the same reason as [`fn@write`].
pub fn write_design(run: &DesignRun<'_>, output: &Path) -> Result<PathBuf> {
    let path = path_for(output);
    std::fs::write(&path, render_design(run)).with_context(|| format!("writing {}", path.display()))?;
    Ok(path)
}

/// One of the two files a docking run reads.
pub struct DockInput<'a> {
    /// The path as given.
    pub label: &'a str,
    /// The bytes as read, which is what gets hashed.
    pub bytes: &'a [u8],
    /// How many atoms were parsed out of it.
    pub atoms: usize,
}

/// What one docking run should be able to say about itself.
///
/// Beyond the engine, which [`FoldRun`] already records the same way, the
/// thing that has to be written down here is the search box. A docking score
/// is an answer to "how well does this ligand fit in this volume", and a
/// manifest that recorded the score without the volume would record half the
/// question. The seed is here for the same reason: Vina's search is
/// stochastic, and a run without a recorded seed cannot be repeated.
pub struct DockRun<'a> {
    /// The engine as discovered.
    pub engine: &'a opendna_engine::Engine,
    /// The command as run, program first.
    pub command: &'a [String],
    /// When it started, UTC.
    pub started: chrono::DateTime<chrono::Utc>,
    /// Wall clock for the run.
    pub elapsed: std::time::Duration,
    /// The receptor.
    pub receptor: DockInput<'a>,
    /// The ligand.
    pub ligand: DockInput<'a>,
    /// The box, the seed and the rest of what was asked for.
    pub settings: &'a opendna_engine::dock::Settings,
    /// The file the box was built around, if it was built rather than given.
    pub box_from: Option<&'a Path>,
    /// The padding used to build it, if it was built.
    pub padding: Option<f64>,
    /// Where the poses were written.
    pub output: &'a Path,
    /// The run as the engine left it.
    pub docked: &'a opendna_engine::dock::Docked,
    /// The engine's own output file, kept rather than deleted.
    pub engine_file: &'a Path,
}

/// Render a docking manifest.
pub fn render_dock(run: &DockRun<'_>) -> String {
    let site = run.settings.site;
    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "manifest_version": 1,
        "task": "dock",
        "run": {
            "started_utc": run.started.to_rfc3339_opts(chrono::SecondsFormat::Secs, true),
            "seconds": (run.elapsed.as_millis() as f64) / 1000.0,
            "arguments": std::env::args().skip(1).collect::<Vec<_>>(),
            "engine_command": run.command,
        },
        "engine": {
            "name": run.engine.name,
            "version": run.engine.version,
            "path": shown(&run.engine.path),
            "sha256": run.engine.sha256,
            "identification": match run.engine.identification {
                opendna_engine::Identification::Executable => "executable",
                opendna_engine::Identification::EntryPoint => "entry-point",
            },
            "identification_covers": "the digest identifies the vina executable that ran. It says \
                                      nothing about the tools that prepared the inputs, which are \
                                      not run by OpenDNA and are not recorded here.",
        },
        "input": {
            "receptor": {
                "path": run.receptor.label.replace('\\', "/"),
                "sha256": sha256(run.receptor.bytes),
                "bytes": run.receptor.bytes.len(),
                "atoms": run.receptor.atoms,
            },
            "ligand": {
                "path": run.ligand.label.replace('\\', "/"),
                "sha256": sha256(run.ligand.bytes),
                "bytes": run.ligand.bytes.len(),
                "atoms": run.ligand.atoms,
            },
        },
        "search_box": {
            "centre_angstrom": site.centre,
            "size_angstrom": site.size,
            "chosen_by": if run.box_from.is_some() { "box-from" } else { "centre and size given" },
            "built_around": run.box_from.map(shown),
            "padding_angstrom": run.padding,
            "receptor_atoms_inside": run.docked.receptor_atoms_in_box,
        },
        "settings": {
            "scoring": run.settings.scoring.flag(),
            "seed": run.settings.seed,
            "exhaustiveness": run.settings.exhaustiveness,
            "num_modes": run.settings.num_modes,
        },
        "output": {
            "path": shown(run.output),
            "sha256": sha256(&run.docked.bytes),
            "bytes": run.docked.bytes.len(),
            "engine_file": shown(run.engine_file),
            "poses": run.docked.poses.iter().map(|pose| json!({
                "model": pose.model,
                "affinity_kcal_per_mol": pose.result.affinity,
                "rmsd_lower_bound_angstrom": pose.result.rmsd_lb,
                "rmsd_upper_bound_angstrom": pose.result.rmsd_ub,
                "atoms": pose.atoms,
                "centroid_angstrom": pose.centroid,
                "furthest_atom_outside_box_angstrom":
                    (pose.furthest_atom_outside * 1000.0).round() / 1000.0,
            })).collect::<Vec<_>>(),
        },
        "verification": "every pose was read back and compared with the ligand that was sent, \
                         atom for atom by AutoDock type; each pose's centre was confirmed to be \
                         inside the search box; and the poses were confirmed to be ordered by \
                         affinity, as Vina writes them. A run that produced no poses is an error \
                         here rather than an empty success, because Vina exits 0 in that case.",
        "limitations": [
            "OpenDNA did not dock anything. It ran the engine named above and checked that what \
             came back is the ligand that was sent, in the box that was asked for.",
            "The affinity is the scoring function's own estimate in kcal/mol. It is not a \
             measured binding constant, and nothing here compared these poses with an \
             experimental structure.",
            "The receptor was rigid. No side chain was allowed to move, there is no explicit \
             water, and nothing was minimised afterwards.",
            "The search box was chosen by whoever ran the command. A different box can give a \
             different answer, and nothing here checked that this box is a binding site.",
            "Scores are comparable between ligands docked into the same receptor with the same \
             box and the same scoring function. Across receptors, boxes or scoring functions \
             they are not.",
            "The inputs were prepared by tools OpenDNA did not run and cannot identify. \
             Different preparation of the same molecule gives different atom types and partial \
             charges, and so a different score.",
        ],
    });
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}

/// Write the docking manifest beside `output`.
///
/// # Errors
/// If the file cannot be written, for the same reason as [`fn@write`].
pub fn write_dock(run: &DockRun<'_>, output: &Path) -> Result<PathBuf> {
    let path = path_for(output);
    std::fs::write(&path, render_dock(run)).with_context(|| format!("writing {}", path.display()))?;
    Ok(path)
}

/// One molecular dynamics run, for the manifest.
pub struct MdRun<'a> {
    /// The interpreter as discovered.
    pub engine: &'a opendna_engine::Engine,
    /// The command as run, program first.
    pub command: &'a [String],
    /// When it started, UTC.
    pub started: chrono::DateTime<chrono::Utc>,
    /// Wall clock for the run.
    pub elapsed: std::time::Duration,
    /// The input structure's path, as given.
    pub input: &'a str,
    /// Its bytes, for the digest.
    pub input_bytes: &'a [u8],
    /// How many atoms were read from it.
    pub input_atoms: usize,
    /// SHA-256 of the Python that ran.
    pub script_digest: &'a str,
    /// Everything that was asked for.
    pub settings: &'a opendna_engine::md::Settings,
    /// The run as it came back.
    pub simulated: &'a opendna_engine::md::Simulated,
    /// The files written beside this manifest.
    pub written: &'a [std::path::PathBuf],
}

/// Render the molecular dynamics manifest.
/// The method block: what ran, and the fact that the program is OpenDNA's.
fn method_of(run: &MdRun<'_>) -> serde_json::Value {
    let settings = run.settings;
    let simulated = run.simulated;
    json!({
            "script": "md.py, written into the engine directory beside this manifest",
            "script_sha256": run.script_digest,
            "script_is_opendnas": "OpenMM is a library and has no command line, so the program \
                                   that ran is OpenDNA's rather than the engine's. It is embedded \
                                   in the binary, written out next to this result, and hashed \
                                   above. A result from this command can be traced to the exact \
                                   program that produced it.",
            "forcefields": settings.forcefields,
            "constraints": settings.constraints.flag(),
            "rigid_water": settings.rigid_water,
            "nonbonded_method": simulated.nonbonded_method,
            "nonbonded_cutoff_nm": if simulated.periodic { json!(settings.nonbonded_cutoff_nm) } else { json!(null) },
            "periodic": simulated.periodic,
            "integrator": "LangevinMiddleIntegrator",
            "timestep_fs": settings.timestep_fs,
            "temperature_k": settings.temperature_k,
            "friction_per_ps": settings.friction_per_ps,
            "minimise_iterations": settings.minimise_iterations,
            "seed": settings.seed,
            "platform_requested": settings.platform,
            "platform_used": simulated.platform,
    })
}

#[must_use]
pub fn render_md(run: &MdRun<'_>) -> String {
    let settings = run.settings;
    let simulated = run.simulated;
    let frames: Vec<_> = simulated
        .frames
        .iter()
        .map(|f| {
            json!({
                "step": f.step,
                "potential_kj_per_mol": f.potential_kj_per_mol,
                "kinetic_kj_per_mol": f.kinetic_kj_per_mol,
                "temperature_k": f.temperature_k,
            })
        })
        .collect();

    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "manifest_version": 1,
        "task": "md",
        "run": {
            "started_utc": run.started.to_rfc3339_opts(chrono::SecondsFormat::Secs, true),
            "seconds": (run.elapsed.as_millis() as f64) / 1000.0,
            "arguments": std::env::args().skip(1).collect::<Vec<_>>(),
            "engine_command": run.command,
        },
        "engine": {
            "name": run.engine.name,
            "version": run.engine.version,
            "path": shown(&run.engine.path),
            "sha256": run.engine.sha256,
            "identification": "entry-point",
            "identification_covers": "the digest identifies the Python interpreter, not OpenMM. \
                                      OpenMM is a library inside that interpreter's environment, \
                                      and the version string above is what it reported when asked. \
                                      Nothing here identifies the compiled kernels it used.",
        },
        "method": method_of(run),
        "input": {
            "path": run.input.replace('\\', "/"),
            "sha256": sha256(run.input_bytes),
            "bytes": run.input_bytes.len(),
            "atoms": run.input_atoms,
            "preparation": "prepared by tools OpenDNA did not run. Hydrogens, missing atoms, \
                            protonation states, solvent and counter-ions are all decisions taken \
                            before this command and are not recorded here.",
        },
        "system": {
            "atoms": simulated.atoms,
            "degrees_of_freedom": simulated.degrees_of_freedom,
            "constraints": simulated.constraints,
        },
        "output": {
            "steps": settings.steps,
            "simulated_ps": (settings.steps as f64) * settings.timestep_fs / 1000.0,
            "potential_as_given_kj_per_mol": simulated.potential_as_given_kj_per_mol,
            "potential_before_kj_per_mol": simulated.potential_before_kj_per_mol,
            "potential_after_minimisation_kj_per_mol": simulated.potential_after_minimisation_kj_per_mol,
            "mean_temperature_k": simulated.mean_temperature_k,
            "max_displacement_angstrom": simulated.max_displacement_angstrom,
            "frames": frames,
            "files": run.written.iter().map(|p| shown(p)).collect::<Vec<_>>(),
        },
        "verification": "the structures the engine wrote were read back and confirmed to hold the \
                         same atoms as the structure sent to it, with every coordinate a finite \
                         number; minimisation was confirmed not to have raised the potential \
                         energy, measured from the constrained structure the minimiser starts at \
                         rather than from the file as given; \
                         the run was confirmed to have reported as many samples as were asked for, \
                         each with finite energies; the trajectory was read frame by frame and \
                         confirmed to hold one model per sample, each with the atoms that were \
                         sent and every coordinate a finite number; and the mean temperature was confirmed to be \
                         within ten standard deviations of the thermostat's target, which detects \
                         a thermostat that is not acting and is far too loose to detect anything \
                         subtler.",
        "limitations": [
            "OpenDNA did not integrate anything. It ran the script named above through the \
             interpreter named above, and checked that what came back describes the system that \
             was sent.",
            "This is a trajectory and a set of energies. It is not a measurement of stability, \
             binding affinity, or free energy of any kind: those are analyses that sit on top of \
             dynamics and none of them is in this release.",
            "The force field was chosen by whoever ran the command, and it decides what every \
             energy here means. Energies from different force fields are not comparable.",
            "A short run samples almost nothing. Equilibration alone is conventionally tens to \
             hundreds of picoseconds, and a run started from a minimised structure spends its \
             first part heating.",
            "Every frame of the trajectory was read -- model count against the samples \
             reported, atom count per model, and every coordinate parsed as a finite number -- \
             but that is a check on the file, not on the physics. A frame holding the right \
             number of finite numbers in the wrong places would pass, and nothing here \
             recomputes an energy to compare against the one the engine reported.",
            "Repeating this run is not promised to reproduce it bit for bit. The seed fixes the \
             starting velocities and the integrator's noise, and on OpenMM's Reference platform a \
             repeat of the same seed did reproduce the final structure byte for byte when this \
             was tested -- but OpenMM's results depend on the platform, the thread count and the \
             hardware. The same seed on the CPU platform gave a different structure, and GPU \
             platforms are not bitwise reproducible even on the same machine. Compare digests \
             only within one platform.",
        ],
    });
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}

/// Write the dynamics manifest beside `output`.
///
/// # Errors
/// If the file cannot be written, for the same reason as [`fn@write`].
pub fn write_md(run: &MdRun<'_>, output: &Path) -> Result<PathBuf> {
    let path = path_for(output);
    std::fs::write(&path, render_md(run)).with_context(|| format!("writing {}", path.display()))?;
    Ok(path)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use opendna_ml::esm2::ModelSize;

    fn metadata() -> HeadMetadata {
        HeadMetadata {
            task: "disorder".into(),
            embedding_model: ModelSize::Large150M.repo().into(),
            embedding_dim: 640,
            version: "1.0.0".into(),
            build: Some("adbdc038cbd171ff".into()),
            weights_sha256: Some("ff".repeat(32)),
            with_burial: false,
            calibration: None,
            abstention: None,
            intervals: None,
        }
    }

    /// A manifest is read by a person checking where a number came from, and
    /// `//?/H:/...` reads like a malformed URL. The prefix arrives on any path
    /// the operating system canonicalised, which is every path the Hugging
    /// Face cache resolver returns.
    #[test]
    fn a_windows_verbatim_prefix_is_not_carried_into_the_manifest() {
        let shown_path = shown(Path::new(r"\\?\H:\cache\model.safetensors"));
        assert_eq!(shown_path, "H:/cache/model.safetensors");
        assert!(!shown_path.contains('?'), "{shown_path}");
    }

    /// An ordinary path must come through unchanged apart from its separators.
    #[test]
    fn a_plain_path_only_has_its_separators_swapped() {
        assert_eq!(shown(Path::new(r"models\disorder.safetensors")), "models/disorder.safetensors");
        assert_eq!(shown(Path::new("models/disorder.safetensors")), "models/disorder.safetensors");
    }

    fn embedder() -> Embedder {
        Embedder {
            repo: ModelSize::Large150M.repo(),
            source: "staged bundle",
            weights: Some(PathBuf::from("bundle/embedder/model.safetensors")),
            bytes: Some(595_257_706),
            digest: Some("ab".repeat(32)),
            digest_source: "sha256sums.txt in the staged bundle",
        }
    }

    fn manifest(output: Option<&Path>) -> serde_json::Value {
        let meta = metadata();
        let files = HeadFiles::in_dir(Path::new("models"), "disorder");
        let emb = embedder();
        let limitations = ["not a measurement".to_string()];
        let text = render(&Run {
            task: "disorder",
            device: "CPU",
            started: chrono::DateTime::from_timestamp(1_763_000_000, 0).unwrap(),
            elapsed: std::time::Duration::from_millis(2500),
            batch_tokens: 0,
            chunk: None,
            input: Input { label: "seqs.fasta", bytes: b">a\nMQIF\n", sequences: 1, residues: 4 },
            output,
            rendered: "name,position\na,1\n",
            rows: 1,
            mutations: None,
            head: &meta,
            files: &files,
            embedder: &emb,
            limitations: &limitations,
            license: Some(opendna_ml::heads::License {
                identifier: "other".into(),
                name: Some("cc-by-sa-2.1-jp".into()),
                link: None,
            }),
        });
        serde_json::from_str(&text).unwrap()
    }

    /// The manifest has to identify the input by its bytes, not its name: the
    /// same filename holding different sequences is the ordinary way a
    /// reproduction quietly fails.
    #[test]
    fn the_input_is_identified_by_its_contents() {
        let m = manifest(Some(Path::new("out.csv")));
        assert_eq!(m["input"]["sha256"], sha256(b">a\nMQIF\n"));
        assert_eq!(m["input"]["bytes"], 8);
        assert_eq!(m["input"]["sequences"], 1);
        assert_eq!(m["input"]["residues"], 4);
        assert_ne!(sha256(b">a\nMQIF\n"), sha256(b">a\nMQIFV\n"), "different bytes, different digest");
    }

    #[test]
    fn the_head_is_identified_by_version_build_and_hash() {
        let m = manifest(Some(Path::new("out.csv")));
        assert_eq!(m["head"]["version"], "1.0.0");
        assert_eq!(m["head"]["build"], "adbdc038cbd171ff");
        assert_eq!(m["head"]["weights_sha256"], "ff".repeat(32));
    }

    /// An unhashed embedding model must say so rather than leaving a field
    /// out, because a reader cannot tell a missing field from a checked one.
    #[test]
    fn an_unhashed_embedding_model_says_why() {
        let meta = metadata();
        let files = HeadFiles::in_dir(Path::new("models"), "disorder");
        let emb = Embedder {
            repo: ModelSize::Large150M.repo(),
            source: "Hugging Face cache",
            weights: None,
            bytes: None,
            digest: None,
            digest_source: "not recorded: hashing 568 MB costs more than most runs",
        };
        let text = render(&Run {
            task: "disorder",
            device: "CPU",
            started: chrono::Utc::now(),
            elapsed: std::time::Duration::from_secs(1),
            batch_tokens: 8192,
            chunk: Some(64),
            input: Input { label: "-", bytes: b">a\nM\n", sequences: 1, residues: 1 },
            output: None,
            rendered: "",
            rows: 0,
            mutations: None,
            head: &meta,
            files: &files,
            embedder: &emb,
            limitations: &[],
            license: None,
        });
        let m: serde_json::Value = serde_json::from_str(&text).unwrap();
        assert!(m["embedding_model"]["sha256"].is_null());
        assert!(
            m["embedding_model"]["sha256_source"].as_str().unwrap().contains("not recorded"),
            "{}",
            m["embedding_model"]["sha256_source"]
        );
        // Standard input has no path, and the manifest says so rather than
        // inventing one.
        assert_eq!(m["input"]["path"], "-");
        assert!(m["output"].is_null());
    }

    /// Paths are stated with forward slashes so a manifest written on
    /// Windows reads the same as one written anywhere else.
    #[test]
    fn paths_do_not_mix_separators() {
        let m = manifest(Some(Path::new("out.csv")));
        for field in [&m["head"]["weights_path"], &m["output"]["path"], &m["input"]["path"]] {
            let text = field.as_str().unwrap_or_default();
            assert!(!text.contains('\\'), "{text} contains a backslash");
        }
        assert_eq!(shown(Path::new("a/b")), "a/b");
    }

    #[test]
    fn the_manifest_goes_beside_the_output() {
        assert_eq!(path_for(Path::new("out.csv")), PathBuf::from("out.manifest.json"));
        assert_eq!(path_for(Path::new("a/b/ddg.tsv")), PathBuf::from("a/b/ddg.manifest.json"));
        // A name with no extension still gets one rather than overwriting the
        // output it describes.
        assert_eq!(path_for(Path::new("results")), PathBuf::from("results.manifest.json"));
    }

    /// A run is not identified unless everything that changed its numbers is
    /// written down, and the batch size changes them.
    /// A share-alike licence that does not reach the manifest is one the
    /// reader of a result file has no way to discover.
    #[test]
    fn a_share_alike_licence_is_recorded_and_flagged() {
        let m = manifest(Some(Path::new("out.csv")));
        assert_eq!(m["head"]["license"]["name"], "cc-by-sa-2.1-jp");
        assert_eq!(m["head"]["license"]["share_alike"], true);
    }

    #[test]
    fn the_batch_size_is_recorded() {
        let m = manifest(Some(Path::new("out.csv")));
        assert_eq!(m["run"]["batch_tokens"], 0);
    }

    #[test]
    fn the_time_is_utc_and_the_duration_is_seconds() {
        let m = manifest(Some(Path::new("out.csv")));
        let started = m["run"]["started_utc"].as_str().unwrap();
        assert!(started.ends_with('Z'), "{started}");
        assert_eq!(m["run"]["seconds"], 2.5);
        assert_eq!(m["manifest_version"], 1);
    }
}
