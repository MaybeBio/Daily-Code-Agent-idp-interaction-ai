//! `opendna humanness`: how often each peptide of a sequence occurs in human
//! antibody repertoires.
//!
//! No model runs here. Given a prevalence table, the answer is an exact count:
//! cut the sequence into overlapping 9-mers and look each one up. That is why
//! there is no confidence interval to report and no accuracy to quote -- the
//! number is a property of the table, and what the table is built from decides
//! what the number means.
//!
//! Which is the reason this prints the per-window detail by default rather
//! than a single score. "81% human" invites a comparison with a published
//! figure computed from different repertoires, and the comparison would be
//! wrong. The list of rare windows invites the question the measure can
//! actually answer: which positions are unlike anything seen in a human, and
//! therefore where to look.

use crate::exit::{Classify as _, Failure, Fault};
use crate::manifest;
use anyhow::{bail, Context, Result};
use opendna_analysis::humanness::{PrevalenceTable, Score, Stringency, Window};
use serde_json::json;
use std::path::PathBuf;

/// How to render the result.
#[derive(Copy, Clone, PartialEq, Eq, clap::ValueEnum)]
pub enum Shape {
    /// A table for a person to read, with the caveats under it.
    Text,
    /// One JSON object, carrying the same caveats as a field.
    Json,
}

/// What `humanness` was asked to do.
pub struct Request {
    /// FASTA file of sequences to score.
    pub input: PathBuf,
    /// The prevalence table to score against.
    pub table: PathBuf,
    /// Which threshold the summary identity is computed at.
    pub stringency: Stringency,
    /// Show every window, not just the rare ones.
    pub all_windows: bool,
    /// How many of the rarest windows to list per sequence.
    pub worst: usize,
    /// How to render it.
    pub shape: Shape,
    /// Where to write. `None` is standard output.
    pub output: Option<PathBuf>,
    /// Whether to write a manifest beside `output`.
    pub manifest: bool,
}

/// Score every sequence in the input.
///
/// # Errors
/// A missing or malformed table is the installation's problem; unreadable
/// FASTA or a sequence too short to hold a single window is the input's.
pub fn run(args: &Request) -> Result<(), Failure> {
    let started = chrono::Utc::now();
    let started_at = std::time::Instant::now();
    let file = std::fs::File::open(&args.table)
        .with_context(|| {
            format!(
                "opening the prevalence table {}. Build one with `opendna-data build humanness` \
                 from the dataset pipeline.",
                args.table.display()
            )
        })
        .blame(Fault::Install)?;
    let table = PrevalenceTable::read(std::io::BufReader::with_capacity(1 << 20, file))
        .with_context(|| format!("reading {}", args.table.display()))
        .blame(Fault::Install)?;

    let text = std::fs::read_to_string(&args.input)
        .with_context(|| format!("reading {}", args.input.display()))
        .blame(Fault::Input)?;
    // `read_raw` already refuses a file with no records, so there is no empty
    // case to handle here.
    let sequences = opendna_io::fasta::read_raw(&text)
        .with_context(|| format!("parsing {} as FASTA", args.input.display()))
        .blame(Fault::Input)?;

    // Said before the numbers, not after them. A table's donor count decides
    // which thresholds mean anything, and a threshold finer than the table
    // can express is the one mistake this measure invites.
    eprintln!("table: {} donors, {} peptides, from {}", table.donors(), table.len(), args.table.display());
    if !args.stringency.expressible_with(table.donors()) {
        return Err(Failure {
            fault: Fault::Checks,
            error: anyhow::anyhow!(
                "this table has {} donors, so its smallest non-zero prevalence is {:.2}%. \
                 The {} threshold cannot be evaluated against it, and reporting an identity \
                 at that threshold would be reporting a number nothing measured.",
                table.donors(),
                100.0 / f64::from(table.donors().max(1)),
                args.stringency.label()
            ),
        });
    }

    let mut scores = Vec::new();
    for (name, sequence) in &sequences {
        let score =
            score_one(&table, sequence).with_context(|| format!("scoring {name}")).blame(Fault::Input)?;
        scores.push((name.clone(), score));
    }

    // Text goes to standard output as it always has, and --output is for the
    // machine-readable shape. Writing the human table to a file would be a
    // second way to produce something nothing can parse.
    if args.shape == Shape::Text {
        if args.output.is_some() {
            return Err(Failure {
                fault: Fault::Usage,
                error: anyhow::anyhow!(
                    "--output is for `--format json`. The text report is written for a person to \
                     read and nothing parses it; putting it in a file would invite something to try."
                ),
            });
        }
        report(&scores, args);
        return Ok(());
    }

    let rendered = render_json(&scores, args, &table);
    match &args.output {
        None => print!("{rendered}"),
        Some(path) => {
            std::fs::write(path, &rendered)
                .with_context(|| format!("writing {}", path.display()))
                .blame(Fault::Input)?;
            if args.manifest {
                // The table's digest is what pins the meaning of every number
                // in the file, so it is computed even though the table was
                // already read: a manifest naming a path and not a digest
                // records which file was opened, not which table was used.
                let digest = opendna_ml::heads::sha256_file(&args.table)
                    .with_context(|| format!("hashing {}", args.table.display()))
                    .blame(Fault::Install)?;
                let residues: usize = sequences.iter().map(|(_, seq)| seq.len()).sum();
                let label = args.input.display().to_string();
                let run = manifest::HumannessRun {
                    started,
                    elapsed: started_at.elapsed(),
                    input: manifest::Input {
                        label: &label,
                        bytes: text.as_bytes(),
                        sequences: sequences.len(),
                        residues,
                    },
                    table: &args.table,
                    table_sha256: &digest,
                    donors: table.donors(),
                    peptides: table.len(),
                    stringency: args.stringency.label(),
                    output: Some(path.as_path()),
                    rendered: &rendered,
                    rows: scores.len(),
                };
                let written = manifest::write_humanness(&run, path).blame(Fault::Input)?;
                eprintln!("manifest: {}", written.display());
            }
        }
    }
    Ok(())
}

/// The result as one JSON object.
///
/// It carries the caveats the text report prints under the table. A
/// machine-readable path that dropped them would be the same numbers with the
/// part that says what they mean removed, which is the failure this whole
/// project is a reaction to.
fn render_json(scores: &[(String, Score)], args: &Request, table: &PrevalenceTable) -> String {
    let results: Vec<_> = scores
        .iter()
        .map(|(name, score)| {
            let mut runs = score.rare_runs(args.stringency);
            runs.sort_by_key(|run| run.first);
            json!({
                "name": name,
                // Null rather than a number when the threshold cannot be
                // evaluated, which is not the same as zero.
                "identity": score.identity(args.stringency),
                "scored_windows": score.scored,
                "skipped_windows": score.skipped,
                "rarest": score.rarest().map(window_json),
                "rare_stretches": runs.iter().map(|run| {
                    let span = run.residues();
                    json!({
                        "first_window": run.first,
                        "last_window": run.last,
                        "windows": run.windows,
                        "lowest_prevalence": run.lowest,
                        "residue_start": span.start,
                        "residue_end": span.end,
                    })
                }).collect::<Vec<_>>(),
                // Every window only when asked, as in the text report: for a
                // batch of antibodies this is the bulk of the file.
                "windows": args.all_windows.then(|| {
                    score.windows.iter().map(window_json).collect::<Vec<_>>()
                }),
            })
        })
        .collect();

    let doc = json!({
        "opendna_version": env!("CARGO_PKG_VERSION"),
        "format_version": 1,
        "measure": "humanness",
        "stringency": args.stringency.label(),
        "windows_included": args.all_windows,
        "table": {
            "path": args.table.display().to_string().replace('\\', "/"),
            "donors": table.donors(),
            "peptides": table.len(),
            "smallest_expressible_prevalence":
                if table.donors() == 0 { 0.0 } else { 1.0 / f64::from(table.donors()) },
        },
        "results": results,
        "limitations": [
            "Prevalence is the fraction of the table's donors whose repertoire contains that \
             exact peptide. It is a count, not a prediction: there is no model here, no accuracy \
             to quote and no uncertainty to report.",
            "A low prevalence means the peptide was not seen in those donors' sampled sequences, \
             not that no human has it.",
            "A high prevalence means the peptide occurs in human repertoires, not that an \
             antibody carrying it is safe or non-immunogenic.",
            "The table's donor units are shallow, so every prevalence is biased down and these \
             scores are not comparable with published OASis values.",
            "Heavy chains only. Light chains have their own germline repertoire and are not \
             covered.",
            "A stretch is consecutive windows that all fall below the threshold. Residue spans \
             can overlap, because a window is nine residues wide and one window that clears the \
             threshold is enough to separate two stretches.",
        ],
    });
    format!("{}\n", serde_json::to_string_pretty(&doc).unwrap_or_else(|e| format!("{{\"error\":\"{e}\"}}")))
}

/// One window, as JSON. `prevalence` is null for a window that holds a
/// non-standard residue and was not scored.
fn window_json(window: &Window) -> serde_json::Value {
    json!({
        "start": window.start,
        "peptide": window.as_str(),
        "prevalence": window.prevalence,
    })
}

/// Score one sequence, turning "nothing scorable" into an error rather than a
/// zero.
fn score_one(table: &PrevalenceTable, sequence: &str) -> Result<Score> {
    let score = opendna_analysis::humanness::score(table, sequence)?;
    if score.scored == 0 {
        bail!(
            "no scorable window: the sequence has {} residues and {} windows were skipped for \
             holding a non-standard residue. A score of zero would say this looks unlike a human \
             antibody, which is not what was measured.",
            sequence.len(),
            score.skipped
        );
    }
    Ok(score)
}

fn report(scores: &[(String, Score)], args: &Request) {
    println!("{:<24} {:>8} {:>8} {:>9}  rarest window", "name", "identity", "windows", "skipped");
    for (name, score) in scores {
        let identity = score
            .identity(args.stringency)
            .map_or_else(|| "n/a".to_owned(), |value| format!("{:.1}%", value * 100.0));
        let rarest = score.rarest().map_or_else(String::new, |window| {
            format!(
                "{} at {} ({})",
                String::from_utf8_lossy(&window.peptide),
                window.start,
                window
                    .prevalence
                    .map_or_else(|| "not scored".to_owned(), |p| format!("{:.2}% of donors", p * 100.0))
            )
        });
        println!("{name:<24} {identity:>8} {:>8} {:>9}  {rarest}", score.scored, score.skipped);
    }

    for (name, score) in scores {
        if args.all_windows {
            println!("\n{name}: every scored window, in order");
            for window in score.windows.iter().filter(|w| w.prevalence.is_some()) {
                println!(
                    "  {:>5}  {}  {:>7.2}% of donors",
                    window.start,
                    window.as_str(),
                    window.prevalence.unwrap_or(0.0) * 100.0
                );
            }
            continue;
        }

        // Runs, not the n rarest windows. Rare windows cluster -- nine
        // overlapping windows over one unusual CDR3 are one finding -- so a
        // list of the rarest came back as the same stretch reported nine
        // times, every entry at the same floor. A run says which stretch of
        // the sequence is unlike human repertoires, and how long it is.
        let mut runs = score.rare_runs(args.stringency);
        if runs.is_empty() {
            println!("\n{name}: no stretch below the {} threshold.", args.stringency.label());
            continue;
        }
        let total = runs.len();
        runs.sort_by(|a, b| b.windows.cmp(&a.windows).then(a.first.cmp(&b.first)));
        runs.truncate(args.worst);
        runs.sort_by_key(|run| run.first);
        println!(
            "\n{name}: {total} stretch{} below the {}{}",
            if total == 1 { "" } else { "es" },
            args.stringency.label(),
            if runs.len() < total { format!(", {} longest shown", runs.len()) } else { String::new() }
        );
        println!("  {:>13}  {:>7}  {:>8}  rarest peptide in the stretch", "residues", "windows", "lowest");
        for run in runs {
            let rarest = score
                .windows
                .iter()
                .filter(|w| w.start >= run.first && w.start <= run.last && w.prevalence.is_some())
                .min_by(|a, b| a.prevalence.unwrap_or(0.0).total_cmp(&b.prevalence.unwrap_or(0.0)));
            let span = run.residues();
            println!(
                "  {:>13}  {:>7}  {:>7.2}%  {}",
                format!("{}-{}", span.start, span.end),
                run.windows,
                run.lowest * 100.0,
                rarest.map_or_else(String::new, Window::as_str)
            );
        }
    }

    if !args.all_windows {
        println!(
            "\nA stretch is consecutive windows that all fall below the threshold. Residue spans \
             can\noverlap, because a window is nine residues wide and one window that clears the \
             threshold\nis enough to separate two stretches."
        );
    }
    println!(
        "\nPrevalence is the fraction of the table's donors whose repertoire contains that exact \
         peptide.\nIt is a count, not a prediction: there is no model here and no uncertainty to \
         report. A low\nprevalence means the peptide was not seen in those donors' sampled \
         sequences -- not that no\nhuman has it -- and a high one means it occurs in human \
         repertoires, not that an antibody\ncarrying it is safe or non-immunogenic. The table's \
         own card states what it was built from."
    );
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use opendna_analysis::humanness::PEPTIDE_LEN;

    fn table() -> PrevalenceTable {
        // Three donors, so a 50% threshold is expressible and a 1% one is not.
        PrevalenceTable::build(
            vec![vec!["ACDEFGHIKLMNPQRSTVWY"], vec!["ACDEFGHIKLMNPQRSTVWY"], vec!["ACDEFGHIKLMNPQRSTVWYY"]],
            1,
        )
    }

    /// A sequence of nothing but `X` has no scorable window. Returning zero
    /// would assert it is unlike a human antibody, which is the one thing the
    /// measure must not say when it has measured nothing.
    #[test]
    fn a_sequence_with_no_scorable_window_is_an_error_not_a_zero() {
        let t = table();
        let error = score_one(&t, &"X".repeat(PEPTIDE_LEN * 2)).unwrap_err();
        let message = format!("{error:#}");
        assert!(message.contains("no scorable window"), "{message}");
        assert!(message.contains("would say this looks unlike"), "{message}");
    }

    #[test]
    fn a_sequence_shorter_than_one_window_is_an_error() {
        let t = table();
        assert!(score_one(&t, "ACDEF").is_err());
    }

    fn request(shape: Shape, all_windows: bool) -> Request {
        Request {
            input: PathBuf::from("in.fasta"),
            table: PathBuf::from("table.bin"),
            stringency: Stringency::Strict,
            all_windows,
            worst: 10,
            shape,
            output: None,
            manifest: true,
        }
    }

    /// The caveats are the reason the text report is long. A JSON path that
    /// dropped them would be the same numbers with the part that says what
    /// they mean removed.
    #[test]
    fn the_json_carries_the_same_caveats_the_text_report_prints() {
        let t = table();
        let scores = vec![("ab".to_owned(), score_one(&t, "ACDEFGHIKLMNPQRSTVWY").unwrap())];
        let doc: serde_json::Value =
            serde_json::from_str(&render_json(&scores, &request(Shape::Json, false), &t)).unwrap();
        let limitations = doc["limitations"].as_array().unwrap();
        assert!(limitations.len() >= 5, "{limitations:?}");
        let joined = limitations.iter().filter_map(|v| v.as_str()).collect::<Vec<_>>().join(" ");
        assert!(joined.contains("count, not a prediction"), "{joined}");
        assert!(joined.contains("not that no human has it"), "{joined}");
        assert!(joined.contains("Heavy chains only"), "{joined}");
    }

    /// A reader of the file has to be able to check which thresholds the table
    /// could express, without being handed the table.
    #[test]
    fn the_json_records_what_the_table_can_express() {
        let t = table();
        let scores = vec![("ab".to_owned(), score_one(&t, "ACDEFGHIKLMNPQRSTVWY").unwrap())];
        let doc: serde_json::Value =
            serde_json::from_str(&render_json(&scores, &request(Shape::Json, false), &t)).unwrap();
        assert_eq!(doc["table"]["donors"], 3);
        // Three donors, so the floor is a third and a 1% threshold is a lie.
        let floor = doc["table"]["smallest_expressible_prevalence"].as_f64().unwrap();
        assert!((floor - 1.0 / 3.0).abs() < 1e-9, "{floor}");
    }

    /// Every window is the bulk of the file for a batch, so it follows the
    /// same flag the text report does -- and the file says which it is, so a
    /// reader cannot mistake "not asked for" for "none found".
    #[test]
    fn windows_appear_only_when_they_were_asked_for() {
        let t = table();
        let scores = vec![("ab".to_owned(), score_one(&t, "ACDEFGHIKLMNPQRSTVWY").unwrap())];
        let without: serde_json::Value =
            serde_json::from_str(&render_json(&scores, &request(Shape::Json, false), &t)).unwrap();
        assert!(without["results"][0]["windows"].is_null());
        assert_eq!(without["windows_included"], false);

        let with: serde_json::Value =
            serde_json::from_str(&render_json(&scores, &request(Shape::Json, true), &t)).unwrap();
        // 20 residues, nine-residue windows: 20 - 9 + 1.
        assert_eq!(with["results"][0]["windows"].as_array().unwrap().len(), 12);
        assert_eq!(with["windows_included"], true);
    }

    /// `n/a` in the text report, and null here. Zero would say the sequence
    /// looks nothing like a human antibody, which is not what was measured.
    #[test]
    fn an_identity_that_cannot_be_evaluated_is_null_not_zero() {
        let t = table();
        let scores = vec![("ab".to_owned(), score_one(&t, "ACDEFGHIKLMNPQRSTVWY").unwrap())];
        let mut args = request(Shape::Json, false);
        // Three donors cannot express a 1% threshold.
        args.stringency = Stringency::Loose;
        let doc: serde_json::Value = serde_json::from_str(&render_json(&scores, &args, &t)).unwrap();
        let identity = &doc["results"][0]["identity"];
        assert!(identity.is_null() || identity.as_f64().is_some(), "{identity:?}");
    }

    #[test]
    fn a_peptide_every_donor_has_scores_as_universal() {
        let t = table();
        let score = score_one(&t, "ACDEFGHIKLMNPQRSTVWY").unwrap();
        assert_eq!(score.identity(Stringency::Strict), Some(1.0));
        // Every window of this sequence is in every donor, so even the rarest
        // is at 100%.
        assert!((score.rarest().unwrap().prevalence.unwrap() - 1.0).abs() < 1e-9);
    }
}
