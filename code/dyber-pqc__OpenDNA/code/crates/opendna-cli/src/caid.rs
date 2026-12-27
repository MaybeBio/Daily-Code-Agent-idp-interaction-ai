//! The CAID prediction format, for submitting the disorder head to the
//! Critical Assessment of Intrinsic Disorder.
//!
//! CAID participants hand the organisers software that is run on blind
//! targets, which is what makes a CAID ranking worth more than any number we
//! compute ourselves: we never see the answers. This module writes the file
//! their scorer reads.
//!
//! # The format, as their parser defines it
//!
//! Verified against `vectorized_metrics/parsers.py` in `BioComputingUP/CAID`
//! and against `AIUPred.caid`, a real CAID3 entry, rather than inferred from
//! prose:
//!
//! ```text
//! >DP02732
//! 1\tM\t0.868\t1
//! 2\tE\t0.870\t1
//! ```
//!
//! One `>accession` block per target, then one tab-separated line per
//! residue: 1-based position, residue, score, and the binary call. Their
//! parser accepts three columns and derives the call by thresholding at 0.5
//! — the same threshold the head was evaluated at — but we emit four, so the
//! call is ours on the record rather than inferred.
//!
//! # Why there are no comments in this format
//!
//! Every other output this CLI writes carries a `#` provenance block. This
//! one cannot. Their reader groups lines on whether they begin with `>`, so a
//! leading comment becomes a block of its own, is read as an accession, and
//! shifts every subsequent target's body onto the wrong protein. The result
//! would parse without complaint and score nonsense. Provenance therefore
//! goes to a sidecar file instead, and the reason is written here because the
//! omission otherwise looks like an oversight.

use anyhow::{bail, Context as _, Result};
use std::fmt::Write as _;

/// Decimal places used for the score column, matching the published entries
/// and the default their parser rounds to.
pub const DECIMALS: usize = 3;

/// One residue's prediction.
pub struct Residue {
    /// 1-based position.
    pub position: usize,
    /// Amino acid, one letter.
    pub code: char,
    /// Disorder probability.
    pub score: f64,
    /// Whether the score is at or above the calling threshold, at full
    /// precision. [`called`] is what a written file should use.
    pub disordered: bool,
}

/// Whether a score counts as disordered once written to `decimals` places.
///
/// Thresholding the full-precision score and then printing it rounded leaves
/// a file that contradicts itself: a probability of 0.49951 prints as `0.500`
/// and is called ordered, so anyone who thresholds the published number gets
/// the opposite answer. CAID's own parser prefers the state column and would
/// score it faithfully, but a file whose two columns disagree reads as
/// malformed to anyone checking it, and that is not a thing to hand an
/// assessment.
///
/// So the call follows the number actually published. It changes the answer
/// only for residues within half a printed unit of the threshold, where
/// either call is equally defensible, and in exchange every written file is
/// internally consistent.
pub fn called(score: f64, threshold: f64, decimals: usize) -> bool {
    let scale = 10f64.powi(decimals as i32);
    (score * scale).round() / scale >= threshold
}

/// Render per-target predictions in CAID format.
///
/// `targets` is `(accession, residues)` in the order they should appear.
///
/// # Errors
/// If a target has no residues, or if its positions are not the contiguous
/// 1..=n a per-residue prediction must cover. Their scorer joins on position,
/// so a gap would silently align our scores to the wrong residues.
pub fn render(targets: &[(String, Vec<Residue>)], threshold: f64) -> Result<String> {
    if targets.is_empty() {
        bail!("no targets to write");
    }
    let mut out = String::new();
    for (accession, residues) in targets {
        if residues.is_empty() {
            bail!("{accession}: no residues predicted");
        }
        for (expected, residue) in (1..=residues.len()).zip(residues) {
            if residue.position != expected {
                bail!(
                    "{accession}: expected position {expected}, found {}. CAID joins on position, \
                     so a gap or a repeat would align these scores to the wrong residues.",
                    residue.position
                );
            }
        }
        let _ = writeln!(out, ">{accession}");
        for r in residues {
            // Three decimals is what their parser rounds to and what the
            // published entries use.
            // The call follows the score as published, not the full-precision
            // one, so the two columns of this file cannot disagree.
            let _ = writeln!(
                out,
                "{}\t{}\t{:.*}\t{}",
                r.position,
                r.code,
                DECIMALS,
                r.score,
                u8::from(called(r.score, threshold, DECIMALS))
            );
        }
    }
    Ok(out)
}

/// The accession CAID will match against its reference.
///
/// Their reference parser takes `acc, *desc = header[1:].split()`, so the
/// accession is the first whitespace-delimited token of the FASTA header and
/// anything after it is a description. Emitting the whole header would
/// produce an accession that matches nothing, and their parser skips
/// unmatched targets silently — so the submission would score zero targets
/// and look like it simply failed.
pub fn accession(header: &str) -> &str {
    header.split_whitespace().next().unwrap_or(header)
}

/// The directory CAID's harness reads a predictor's output from.
///
/// A container may expose more than one "flavour" -- CAID's own example is a
/// method that predicts both `disorder` and `binding` -- and each flavour's
/// files go in a directory of that name. This head predicts disorder, so
/// there is one.
pub const FLAVOUR: &str = "disorder";

/// The extension on each target's file, as their example shows it.
pub const EXTENSION: &str = "caid";

/// Refuse a directory holding targets this run will not overwrite.
///
/// A submission is the whole directory, not the files one run wrote. Run
/// against 400 targets and then against 319, and the 81 from the first run
/// are still there and still get submitted -- scored against a reference that
/// may no longer contain them, from a model that may no longer be the one
/// claimed. Overwriting what this run covers is fine and makes a re-run after
/// a fixed FASTA work as anyone would expect; leaving a target behind from a
/// different input is not.
///
/// # Errors
/// If the directory cannot be read, or holds `.caid` files for accessions
/// that are not in `targets`.
fn stale_targets_are_refused(flavour: &std::path::Path, targets: &[(String, Vec<Residue>)]) -> Result<()> {
    let wanted: std::collections::HashSet<&str> = targets.iter().map(|(a, _)| a.as_str()).collect();
    let mut stale: Vec<String> = Vec::new();
    for entry in
        std::fs::read_dir(flavour).with_context(|| format!("reading {}", flavour.display()))?.flatten()
    {
        let name = entry.file_name();
        let name = name.to_string_lossy();
        if let Some(accession) = name.strip_suffix(&format!(".{EXTENSION}")) {
            if !wanted.contains(accession) {
                stale.push(accession.to_string());
            }
        }
    }
    if stale.is_empty() {
        return Ok(());
    }
    stale.sort();
    let shown = stale.iter().take(5).cloned().collect::<Vec<_>>().join(", ");
    let rest = if stale.len() > 5 { format!(" and {} more", stale.len() - 5) } else { String::new() };
    bail!(
        "{} already holds {} target file(s) this run does not cover ({shown}{rest}). A submission \
         is the whole directory, so those would go with it. Remove the directory, or point \
         --caid-dir somewhere else.",
        flavour.display(),
        stale.len()
    );
}

/// Whether `accession` can be used as a file name as it stands.
///
/// Each target becomes a file named for its accession, and the accession
/// comes from the input FASTA, which the submitter does not necessarily
/// write. A header of `>../../etc/passwd` would otherwise place a file
/// outside the directory that was asked for. Accessions in CAID's own
/// references are of the form `DP02732` or `P04637`, so the safe set is
/// deliberately narrow rather than merely traversal-free: letters, digits,
/// dot, dash and underscore, and not starting with a dot.
pub fn usable_as_a_file_name(accession: &str) -> bool {
    !accession.is_empty()
        && !accession.starts_with('.')
        && accession.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '-' | '_'))
}

/// Write one file per target, in the layout CAID's harness reads.
///
/// Returns the directory the files went into, which is `dir/`[`FLAVOUR`].
///
/// # Errors
/// If an accession cannot be a file name, if a target has no residues or
/// positions that do not run 1..n, or if anything cannot be written.
pub fn write_targets(
    dir: &std::path::Path,
    targets: &[(String, Vec<Residue>)],
    threshold: f64,
) -> Result<std::path::PathBuf> {
    if targets.is_empty() {
        bail!("no targets to write");
    }
    // Checked for every target before anything is written, so a bad header
    // half way down does not leave a directory of files that is neither the
    // old state nor a complete submission.
    for (accession, _) in targets {
        if !usable_as_a_file_name(accession) {
            bail!(
                "{accession:?} cannot be a file name, and each target is written to one. CAID                  accessions look like `DP02732`; fix the FASTA header rather than this check."
            );
        }
    }

    let flavour = dir.join(FLAVOUR);
    std::fs::create_dir_all(&flavour).with_context(|| format!("creating {}", flavour.display()))?;
    stale_targets_are_refused(&flavour, targets)?;
    for target in targets {
        // One target at a time through the same writer the single-document
        // form uses, so the two cannot drift apart in format.
        let body = render(std::slice::from_ref(target), threshold)?;
        let path = flavour.join(format!("{}.{}", target.0, EXTENSION));
        std::fs::write(&path, body).with_context(|| format!("writing {}", path.display()))?;
    }
    Ok(flavour)
}

/// The name CAID gives the timing file. It sits at the root of the output
/// directory, beside the flavour directories rather than inside one.
pub const TIMINGS: &str = "timings.csv";

/// One target's measured prediction time.
///
/// Milliseconds, because that is the unit their example file uses, and a
/// finer one would claim a precision that timing a whole pipeline does not
/// have.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Timing {
    /// The accession, matching the target file's name.
    pub accession: String,
    /// Wall-clock milliseconds spent on this target alone.
    pub milliseconds: u128,
}

/// Render CAID's `timings.csv`.
///
/// The shape is theirs, from the developer guidelines: a `#` line naming what
/// ran and when, a `sequence,milliseconds` header, then one row per target.
/// Unlike the prediction files, this one is *allowed* a comment -- it is read
/// by people and by their own tooling, not by the parser that groups on `>`.
#[must_use]
pub fn render_timings(tool: &str, started: &str, rows: &[Timing]) -> String {
    let mut out = format!("# Running {tool}, started {started}\n");
    out.push_str("sequence,milliseconds\n");
    for row in rows {
        let _ = writeln!(out, "{},{}", row.accession, row.milliseconds);
    }
    out
}

/// Write CAID's `timings.csv`, creating the parent directory if needed.
///
/// # Errors
/// If the directory cannot be created or the file cannot be written.
pub fn write_timings(path: &std::path::Path, tool: &str, started: &str, rows: &[Timing]) -> Result<()> {
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent).with_context(|| format!("creating {}", parent.display()))?;
    }
    std::fs::write(path, render_timings(tool, started, rows))
        .with_context(|| format!("writing {}", path.display()))?;
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn residues(scores: &[f64]) -> Vec<Residue> {
        scores
            .iter()
            .enumerate()
            .map(|(i, s)| Residue {
                position: i + 1,
                code: "MKVLA".chars().nth(i).unwrap_or('X'),
                score: *s,
                disordered: *s >= 0.5,
            })
            .collect()
    }

    fn scratch(tag: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "opendna-caid-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn each_target_becomes_one_file_under_the_flavour_directory() {
        let dir = scratch("layout");
        let targets = vec![
            ("DP02732".to_string(), residues(&[0.9, 0.8])),
            ("P04637".to_string(), residues(&[0.1, 0.2, 0.3])),
        ];
        let flavour = write_targets(&dir, &targets, 0.5).unwrap();

        assert_eq!(flavour, dir.join(FLAVOUR), "the files go in the flavour directory");
        let first = std::fs::read_to_string(flavour.join("DP02732.caid")).unwrap();
        let second = std::fs::read_to_string(flavour.join("P04637.caid")).unwrap();

        // Each file holds its own target and nothing else: their harness reads
        // one protein per file, so a second accession in one would be scored
        // against the wrong reference.
        assert!(first.starts_with(">DP02732\n"), "{first}");
        assert_eq!(first.matches('>').count(), 1, "{first}");
        assert_eq!(first.lines().count(), 3, "one header and two residues:\n{first}");
        assert!(second.starts_with(">P04637\n"), "{second}");
        assert_eq!(second.lines().count(), 4, "one header and three residues:\n{second}");

        // Byte-for-byte what the single-document writer produces for that
        // target, so the two forms cannot disagree about the format.
        assert_eq!(first, render(&targets[..1], 0.5).unwrap());
    }

    #[test]
    fn a_target_left_from_an_earlier_run_is_refused() {
        let dir = scratch("stale");
        let first =
            vec![("DP00001".to_string(), residues(&[0.9])), ("DP00002".to_string(), residues(&[0.9]))];
        write_targets(&dir, &first, 0.5).unwrap();

        // The same targets again: a re-run overwrites and is allowed, because
        // refusing it would make fixing a FASTA and running again an error.
        write_targets(&dir, &first, 0.5).expect("re-running the same targets must be allowed");

        // A smaller set leaves DP00002 behind, and a submission is the whole
        // directory, so that target would be submitted from the earlier run.
        let fewer = vec![("DP00001".to_string(), residues(&[0.9]))];
        let message = write_targets(&dir, &fewer, 0.5).unwrap_err().to_string();
        assert!(message.contains("DP00002"), "it did not name the stale target:\n{message}");
        assert!(message.contains("does not cover"), "{message}");

        // A file that is not a target is left alone: it is not ours to judge.
        std::fs::write(dir.join(FLAVOUR).join("notes.txt"), "ignore me").unwrap();
        std::fs::remove_file(dir.join(FLAVOUR).join("DP00002.caid")).unwrap();
        write_targets(&dir, &fewer, 0.5).expect("a non-target file must not block a run");
    }

    #[test]
    fn an_accession_that_is_not_a_file_name_is_refused() {
        for bad in ["../escape", "with/slash", ".hidden", "", "with space", "C:name"] {
            assert!(!usable_as_a_file_name(bad), "{bad:?} was accepted as a file name");
        }
        for good in ["DP02732", "P04637", "sp_P04637-2", "a.b"] {
            assert!(usable_as_a_file_name(good), "{good:?} was refused");
        }

        // And the writer refuses before it writes anything, so a bad header
        // part way down a FASTA cannot leave a half-written submission.
        let dir = scratch("escape");
        let targets =
            vec![("GOOD001".to_string(), residues(&[0.9])), ("../escape".to_string(), residues(&[0.9]))];
        let message = write_targets(&dir, &targets, 0.5).unwrap_err().to_string();
        assert!(message.contains("cannot be a file name"), "{message}");
        assert!(!dir.join(FLAVOUR).join("GOOD001.caid").is_file(), "a file was written anyway");
        assert!(!dir.parent().unwrap().join("escape.caid").exists(), "a file escaped the directory");
    }

    #[test]
    fn the_layout_matches_a_published_entry() {
        let out = render(&[("DP02732".to_string(), residues(&[0.868, 0.870]))], 0.5).unwrap();
        assert_eq!(out, ">DP02732\n1\tM\t0.868\t1\n2\tK\t0.870\t1\n");
    }

    #[test]
    fn the_binary_call_follows_the_threshold() {
        let out = render(&[("A".to_string(), residues(&[0.49, 0.5, 0.51]))], 0.5).unwrap();
        assert!(out.contains("1\tM\t0.490\t0"), "{out}");
        assert!(out.contains("2\tK\t0.500\t1"), "{out}");
        assert!(out.contains("3\tV\t0.510\t1"), "{out}");
    }

    #[test]
    fn several_targets_are_separate_blocks() {
        let out =
            render(&[("A".to_string(), residues(&[0.9])), ("B".to_string(), residues(&[0.1]))], 0.5).unwrap();
        assert_eq!(out.matches('>').count(), 2);
        assert!(out.starts_with(">A\n1\tM\t0.900\t1\n>B\n"), "{out}");
    }

    /// Their scorer joins on position. A gap would align our scores to the
    /// wrong residues and still parse.
    #[test]
    fn a_gap_in_the_positions_is_refused() {
        let mut r = residues(&[0.9, 0.8, 0.7]);
        r[1].position = 5;
        let err = render(&[("A".to_string(), r)], 0.5).unwrap_err().to_string();
        assert!(err.contains("expected position 2, found 5"), "{err}");
        assert!(err.contains("wrong residues"), "{err}");
    }

    #[test]
    fn an_empty_target_is_refused() {
        assert!(render(&[("A".to_string(), vec![])], 0.5).is_err());
        assert!(render(&[], 0.5).is_err());
    }

    /// Found by validating a real 319-target file: a probability of 0.49951
    /// printed as `0.500` while the call said ordered, so the two columns of
    /// the file contradicted each other. CAID's parser prefers the state
    /// column and would have scored it faithfully, but a self-contradicting
    /// file reads as malformed to anyone who checks it.
    #[test]
    fn the_call_agrees_with_the_score_as_published() {
        let r = vec![Residue { position: 1, code: 'M', score: 0.499_51, disordered: false }];
        let out = render(&[("A".to_string(), r)], 0.5).unwrap();
        assert_eq!(out, ">A\n1\tM\t0.500\t1\n", "the printed score and the call must agree");
    }

    #[test]
    fn calling_follows_the_published_precision() {
        // Rounds up to the threshold, so it is called.
        assert!(called(0.499_51, 0.5, 3));
        // Rounds below it, so it is not.
        assert!(!called(0.499_49, 0.5, 3));
        assert!(called(0.5, 0.5, 3));
        assert!(!called(0.0, 0.5, 3));
        assert!(called(1.0, 0.5, 3));
    }

    /// A header with a description must yield only the accession, or the
    /// submission matches no targets at all.
    #[test]
    fn the_accession_is_the_first_token_of_the_header() {
        assert_eq!(accession("DP02732 some description here"), "DP02732");
        assert_eq!(accession("DP02732"), "DP02732");
        assert_eq!(accession("sp|P04637|P53_HUMAN Cellular tumor antigen"), "sp|P04637|P53_HUMAN");
    }

    /// Their guidelines show a comment, a header and one row per sequence, in
    /// that order. A reader that splits on the header would see nothing if the
    /// order moved.
    #[test]
    fn timings_follow_their_example() {
        let rows = vec![
            Timing { accession: "P04637".to_string(), milliseconds: 1827 },
            Timing { accession: "DP02732".to_string(), milliseconds: 4 },
        ];
        let out = render_timings("OpenDNA 0.6.0 (disorder)", "Mon Dec 22 10:20:57 UTC 2026", &rows);
        let lines: Vec<&str> = out.lines().collect();
        assert_eq!(lines[0], "# Running OpenDNA 0.6.0 (disorder), started Mon Dec 22 10:20:57 UTC 2026");
        assert_eq!(lines[1], "sequence,milliseconds");
        assert_eq!(lines[2], "P04637,1827");
        assert_eq!(lines[3], "DP02732,4");
        assert_eq!(lines.len(), 4, "no blank or trailing rows: {out:?}");
        assert!(out.ends_with('\n'), "the file must end in a newline");
    }

    /// Every target that was scored has to appear, including a zero. A
    /// prediction fast enough to round to 0 ms is still a prediction, and
    /// dropping the row would make the timing file disagree with the
    /// directory beside it about which targets ran.
    #[test]
    fn a_zero_millisecond_target_still_gets_a_row() {
        let rows = vec![Timing { accession: "FAST".to_string(), milliseconds: 0 }];
        assert!(render_timings("t", "now", &rows).ends_with("FAST,0\n"));
    }

    /// No line may start with '#': their reader groups on '>' and would read
    /// a comment as an accession, shifting every later target's body onto the
    /// wrong protein.
    #[test]
    fn the_output_carries_no_comments() {
        let out = render(&[("A".to_string(), residues(&[0.9, 0.1]))], 0.5).unwrap();
        assert!(!out.lines().any(|l| l.starts_with('#')), "{out}");
    }
}
