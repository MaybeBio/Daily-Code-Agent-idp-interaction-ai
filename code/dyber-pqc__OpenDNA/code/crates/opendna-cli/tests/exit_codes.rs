//! The exit-code contract, checked against the real binary.
//!
//! A pipeline reads the status, not the message. The codes are documented in
//! the README and in `exit.rs`, and a documented contract nobody exercises is
//! a comment. So this runs the compiled `opendna` and asserts what each kind
//! of failure returns.
//!
//! It needs trained heads, which are not in the repository: they are hundreds
//! of kilobytes of weights published separately. With none installed the test
//! prints what it would have needed and passes, rather than failing on every
//! machine that has not downloaded them. That is a deliberate trade — a test
//! that fails for everybody gets disabled, and then it checks nothing at all.
//!
//! Every fixture is built in a temporary directory from a copy of the real
//! models, so nothing here can damage the installation it is testing.
//!
//! The cases split by cost. Most of the contract is about refusing before any
//! inference happens, which is fast even unoptimised. Two cases have to embed
//! a sequence, and candle in a debug build turns that from seconds into
//! minutes, so they are `#[ignore]`d and run deliberately:
//!
//! ```text
//! cargo test --release -p opendna-cli -- --ignored
//! ```

#![allow(clippy::unwrap_used, clippy::print_stdout)]

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Where the heads are, if they are anywhere.
fn models() -> Option<PathBuf> {
    let dir = std::env::var_os("OPENDNA_MODELS").map_or_else(|| PathBuf::from("models"), PathBuf::from);
    // The second candidate is relative to the workspace root, since cargo may
    // run us from either there or the crate directory.
    [dir.clone(), Path::new("../..").join(&dir)]
        .into_iter()
        .find(|candidate| candidate.join("disorder.safetensors").is_file())
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("opendna-exit-{name}-{}", std::process::id()));
    std::fs::remove_dir_all(&dir).ok();
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Copy a directory's files one level deep, which is all a models directory is.
fn copy_models(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for entry in std::fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        if entry.file_type().unwrap().is_file() {
            std::fs::copy(entry.path(), to.join(entry.file_name())).unwrap();
        }
    }
}

fn sha256(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    format!("{:x}", hasher.finalize())
}

// The two tests below used to take a mutex so that only one of them embedded
// anything at a time. The reason was real: `download_file` took a lock and
// wrote inside the Hugging Face cache even for a file already in it, and on
// Windows the second process was refused the weights outright. `weights::fetch`
// now resolves a cached repository itself and reads it, so that is no longer
// true and the lock is gone.
//
// Them running in parallel is the regression test. Cargo runs tests in a
// thread each, so `cargo test --release -- --ignored` puts two processes
// through the cache at once, which is exactly the thing that used to fail.
// Restoring a lock here would make the suite pass while the bug came back.

/// Run the binary and return (status code, stdout).
fn run(args: &[&str]) -> (i32, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_opendna")).args(args).output().unwrap();
    (output.status.code().unwrap_or(-1), String::from_utf8_lossy(&output.stdout).into_owned())
}

/// A stand-in for a folding engine: answers `--version`, and writes a
/// two-residue structure into whatever directory it is given with `-o`.
///
/// Not a mock of anything in this repository. It stands where `ESMFold` stands and is
/// driven through the same discovery, the same command line and the same
/// checks, which is the only way to exercise a contract whose other side is
/// a 2.6 GB download nobody can require to run a test.
fn stand_in_engine(dir: &Path) -> PathBuf {
    // One Ca per residue is all the matcher reads: MET then GLN, with the
    // two confidence values in the B-factor column.
    let met = "ATOM      1  CA  MET A   1       0.000   0.000   0.000  1.00 88.00           C";
    let gln = "ATOM      2  CA  GLN A   2       3.800   0.000   0.000  1.00 78.00           C";

    #[cfg(windows)]
    {
        let path = dir.join("stand-in-fold.cmd");
        std::fs::write(
            &path,
            format!(
                "@echo off\r\n\
                 if \"%1\"==\"--version\" (echo stand-in 1.0 & exit /b 0)\r\n\
                 > \"%4\\model.pdb\" echo {met}\r\n\
                 >>\"%4\\model.pdb\" echo {gln}\r\n\
                 >>\"%4\\model.pdb\" echo END\r\n\
                 exit /b 0\r\n"
            ),
        )
        .unwrap();
        path
    }

    #[cfg(not(windows))]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let path = dir.join("stand-in-fold.sh");
        std::fs::write(
            &path,
            format!(
                "#!/bin/sh\n\
                 if [ \"$1\" = \"--version\" ]; then echo 'stand-in 1.0'; exit 0; fi\n\
                 printf '%s\\n%s\\nEND\\n' '{met}' '{gln}' > \"$4/model.pdb\"\n\
                 exit 0\n"
            ),
        )
        .unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
        path
    }
}

/// Run the binary with the environment a fold test needs.
///
/// Both override variables are always set: pointing the unused one at a file
/// that is not there is what stops a machine that happens to have `ColabFold`
/// installed from turning "no engine" into "two engines".
fn run_fold(engine: Option<&Path>, args: &[&str]) -> (i32, String, String) {
    let nowhere = std::env::temp_dir().join("opendna-no-such-engine");
    let esmfold = engine.map_or(nowhere.clone(), Path::to_path_buf);
    let output = Command::new(env!("CARGO_BIN_EXE_opendna"))
        .args(args)
        .env("OPENDNA_ESMFOLD", &esmfold)
        .env("OPENDNA_COLABFOLD", &nowhere)
        .output()
        .unwrap();
    (
        output.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&output.stdout).into_owned(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// Run the binary with no engines and no models, for commands that need none.
fn run_bare(args: &[&str]) -> (i32, String) {
    let output = Command::new(env!("CARGO_BIN_EXE_opendna")).args(args).output().unwrap();
    let said =
        format!("{}{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
    (output.status.code().unwrap_or(-1), said)
}

/// The input refusals `predict` makes before any model is loaded.
///
/// Both are checked against the compiled binary because both are about the
/// shape of a file, not about a head: they must fire on a machine with no
/// weights installed, which is where a reader's typo is cheapest to catch.
#[test]
fn predict_refuses_input_it_cannot_score_honestly() {
    let base = scratch("predict-input");
    let mut failures = Vec::new();

    // A sequence with a gap. Scoring the dash would give a value for a
    // position the protein does not have.
    let aligned = base.join("aligned.fasta");
    std::fs::write(&aligned, ">one\nMKT--AYIA\n").unwrap();
    let (code, said) = run_bare(&["predict", "--task", "disorder", "-i", aligned.to_str().unwrap()]);
    check(&mut failures, 4, "an aligned FASTA", code, "`-` is not a residue", &said);

    // CAID's reference file is three lines per record. The digits of the
    // label line are stripped as FASTA line numbers; its dashes are not, and
    // would be appended to the sequence. 239 of the 319 CAID3 targets have
    // one.
    let reference = base.join("reference.fasta");
    std::fs::write(&reference, ">DP00001\nMKTAYIA\n1111---\n").unwrap();
    let (code, said) = run_bare(&["predict", "--task", "disorder", "-i", reference.to_str().unwrap()]);
    check(&mut failures, 4, "a CAID reference file", code, "label line", &said);

    // The submission layout belongs to one format.
    let plain = base.join("plain.fasta");
    std::fs::write(&plain, ">one\nMKTAYIA\n").unwrap();
    let (code, said) = run_bare(&[
        "predict",
        "--task",
        "disorder",
        "--format",
        "csv",
        "-i",
        plain.to_str().unwrap(),
        "--caid-dir",
        base.join("nowhere").to_str().unwrap(),
    ]);
    check(&mut failures, 2, "--caid-dir without --format caid", code, "--format caid", &said);

    // So does the timing file CAID requires: it names its rows by accession,
    // which only the CAID writer produces.
    let (code, said) = run_bare(&[
        "predict",
        "--task",
        "disorder",
        "--format",
        "csv",
        "-i",
        plain.to_str().unwrap(),
        "--timings",
        base.join("timings.csv").to_str().unwrap(),
    ]);
    check(&mut failures, 2, "--timings without --format caid", code, "--format caid", &said);

    // A thread count of zero would leave nothing to run the maths, and is
    // caught before any model is touched rather than deadlocking later.
    let (code, said) =
        run_bare(&["--threads", "0", "predict", "--task", "disorder", "-i", plain.to_str().unwrap()]);
    check(&mut failures, 2, "--threads 0", code, "at least 1", &said);

    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// `humanness`'s share of the contract, which needs no heads and no engines.
///
/// The case worth having is the last one: a table too narrow to express the
/// threshold asked for. Nothing crashes and every lookup succeeds; the
/// resulting percentage is simply a number that measured nothing, and it is
/// refused for that reason alone.
#[test]
fn humanness_refuses_in_the_ways_the_contract_promises() {
    let base = scratch("humanness");
    let fasta = base.join("ab.fasta");
    std::fs::write(&fasta, ">h1\nACDEFGHIKLMNPQRSTVWY\n").unwrap();
    let missing = base.join("absent.bin");
    let garbage = base.join("garbage.bin");
    std::fs::write(&garbage, b"this is not a prevalence table, and is not 16 bytes of magic").unwrap();

    // A ten-donor table, written through the real writer so the format under
    // test is the one the builder produces. Ten puts the boundary exactly on
    // a threshold: 1/10 is 10%, so `medium` is expressible and `loose` (1%)
    // is not.
    let table = base.join("ten.bin");
    {
        use opendna_analysis::humanness::PrevalenceTable;
        let built = PrevalenceTable::build(std::iter::repeat_n(vec!["ACDEFGHIKLMNPQRSTVWY"], 10), 1);
        assert_eq!(built.donors(), 10);
        built.write(std::fs::File::create(&table).unwrap()).unwrap();
    }

    let f = fasta.to_str().unwrap();
    let t = table.to_str().unwrap();
    let mut failures = Vec::new();

    // No table: an installation problem, and there is nothing to fall back on
    // -- a score without a table would be a number with no denominator.
    let (code, said) = run_bare(&["humanness", "-i", f, "-t", missing.to_str().unwrap()]);
    check(&mut failures, 3, "no prevalence table", code, "opendna-data build humanness", &said);

    // A file that is not a table at all.
    let (code, said) = run_bare(&["humanness", "-i", f, "-t", garbage.to_str().unwrap()]);
    check(&mut failures, 3, "table is not a table", code, "expected magic", &said);

    // Unreadable input.
    let (code, said) = run_bare(&["humanness", "-i", base.join("none.fasta").to_str().unwrap(), "-t", t]);
    check(&mut failures, 4, "missing input", code, "reading", &said);

    // A sequence with no scorable window: refusing beats scoring it zero,
    // which would assert it looks nothing like a human antibody.
    let allx = base.join("allx.fasta");
    std::fs::write(&allx, format!(">x\n{}\n", "X".repeat(30))).unwrap();
    let (code, said) = run_bare(&["humanness", "-i", allx.to_str().unwrap(), "-t", t]);
    check(&mut failures, 4, "nothing scorable", code, "no scorable window", &said);

    // A threshold finer than ten donors can express. Checks ran and did not
    // hold: the install is fine and so is the input, and every lookup would
    // have succeeded -- the percentage would simply have measured nothing.
    let (code, said) = run_bare(&["humanness", "-i", f, "-t", t, "--stringency", "loose"]);
    check(&mut failures, 5, "threshold not expressible", code, "cannot be evaluated", &said);

    // And the cases that must work: the default threshold, which ten donors
    // can express exactly, and the strictest one.
    let (code, said) = run_bare(&["humanness", "-i", f, "-t", t]);
    check(&mut failures, 0, "the default threshold", code, "of donors", &said);
    let (code, said) = run_bare(&["humanness", "-i", f, "-t", t, "--stringency", "strict"]);
    check(&mut failures, 0, "the strictest threshold", code, "100.0%", &said);

    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
}

/// Record a case that did not behave as the contract promises.
fn check(into: &mut Vec<String>, want: i32, what: &str, got: i32, needle: &str, said: &str) {
    if got != want {
        into.push(format!("{what}: wanted {want}, got {got}\n{said}"));
    } else if !said.contains(needle) {
        into.push(format!("{what}: exit {got} was right but it did not say {needle:?}\n{said}"));
    }
}

/// `fold`'s share of the contract, which needs no heads at all.
///
/// The case that matters most is the last one: an engine that ran, exited
/// cleanly and returned a structure of the wrong protein. That is not a
/// crash, and nothing in the engine's own output says anything is wrong; it
/// is caught only because the chain that came back is compared with the
/// sequence that went out.
#[test]
fn folding_refuses_in_the_ways_the_contract_promises() {
    let base = scratch("fold");
    let right = base.join("right.fasta");
    std::fs::write(&right, ">p1\nMQ\n").unwrap();
    let wrong = base.join("wrong.fasta");
    std::fs::write(&wrong, ">p1\nMQAAK\n").unwrap();
    let clash = base.join("clash.fasta");
    std::fs::write(&clash, ">p 1\nMQ\n>p|1\nMA\n").unwrap();
    let engine = stand_in_engine(&base);
    let out = |name: &str| base.join(name).to_str().unwrap().to_string();

    let mut failures = Vec::new();

    // No engine: an installation problem, and nothing to fall back on.
    let (code, _, said) = run_fold(None, &["fold", "-i", right.to_str().unwrap(), "-o", &out("a")]);
    check(&mut failures, 3, "no engine installed", code, "no folding engine is installed", &said);

    // Two sequences whose names become one filename. Refused before the
    // engine is started, which is the point: the engine is the slow part.
    let (code, _, said) = run_fold(Some(&engine), &["fold", "-i", clash.to_str().unwrap(), "-o", &out("b")]);
    check(&mut failures, 4, "names that collide", code, "would both be written to", &said);
    if said.contains("Running:") {
        failures.push("a name collision started the engine before refusing".to_string());
    }

    // The engine works and the structure is the sequence that was sent.
    //
    // With an `--engine-arg` whose value starts with a dash, which is the
    // shape every engine flag has and which clap refuses unless the argument
    // allows hyphen values. Without that, the documented example exited 2
    // with OpenDNA's own usage and never reached the engine.
    #[rustfmt::skip]
    let (code, printed, said) = run_fold(
        Some(&engine),
        &["fold", "-i", right.to_str().unwrap(), "-o", &out("c"),
          "--engine-arg", "--num-recycles", "--engine-arg", "4"],
    );
    check(&mut failures, 0, "a working fold", code, "structure(s)", &printed);
    if code == 0 {
        let written = base.join("c").join("p1.pdb");
        if !written.is_file() {
            failures.push(format!("nothing was written to {}", written.display()));
        }
        if !base.join("c").join("p1.manifest.json").is_file() {
            failures.push("no manifest was written beside the structure".to_string());
        }
        // Matched by its residues: the engine named its file `model.pdb`,
        // which has nothing to do with `p1`.
        if !said.contains("Running:") {
            failures.push("the command that ran should be printed".to_string());
        }
    }

    // The engine returned a structure of something else, and said nothing
    // was wrong. A check ran and did not hold.
    let (code, _, said) = run_fold(Some(&engine), &["fold", "-i", wrong.to_str().unwrap(), "-o", &out("d")]);
    check(
        &mut failures,
        5,
        "a structure of the wrong sequence",
        code,
        "did not return a structure matching",
        &said,
    );

    std::fs::remove_dir_all(&base).ok();
    assert!(failures.is_empty(), "the fold contract does not hold:\n  {}", failures.join("\n  "));
}

/// The failures that are refused before any inference starts.
// Long because it is a list. Splitting a table of cases across functions to
// satisfy a line count would make it harder to read and easier to forget a
// case in.
#[allow(clippy::too_many_lines)]
#[test]
fn every_kind_of_failure_returns_the_status_the_contract_promises() {
    let Some(installed) = models() else {
        println!("no heads installed; skipping. Set OPENDNA_MODELS or run `opendna stage`.");
        return;
    };
    let base = scratch("fixtures");
    let fasta = base.join("ubq.fasta");
    std::fs::write(
        &fasta,
        ">ubiquitin\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG\n",
    )
    .unwrap();

    // Each case is (expected status, what it is, arguments).
    let empty = base.join("empty");
    std::fs::create_dir_all(&empty).unwrap();

    // Corrupt: one byte appended, so the weights no longer hash to what the
    // metadata records. This is what a truncated download looks like.
    let corrupt = base.join("corrupt");
    copy_models(&installed, &corrupt);
    {
        let path = corrupt.join("disorder.safetensors");
        let mut bytes = std::fs::read(&path).unwrap();
        bytes.push(b'x');
        std::fs::write(&path, bytes).unwrap();
    }

    // Swapped: burial's weights presented as the disorder head, with the
    // metadata rewritten to match so the file verifies. Nothing about the
    // files is wrong; the numbers are.
    let swapped = base.join("swapped");
    copy_models(&installed, &swapped);
    {
        let weights = std::fs::read(swapped.join("burial.safetensors")).unwrap();
        std::fs::write(swapped.join("disorder.safetensors"), &weights).unwrap();
        let path = swapped.join("disorder.metadata.json");
        let mut meta: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        meta["weights_sha256"] = sha256(&weights).into();
        std::fs::write(&path, serde_json::to_string_pretty(&meta).unwrap()).unwrap();
    }

    let bad_fasta = base.join("bad.fasta");
    std::fs::write(&bad_fasta, "not a fasta at all\n").unwrap();
    let wrong_mutation = base.join("wrong.csv");
    // Position 8 is a leucine, so a label calling it Q cannot be scored: a
    // list numbered against a different construct must stop the run.
    std::fs::write(&wrong_mutation, "name,mutation\nubiquitin,Q8P\n").unwrap();

    // A lockfile pinning an engine that is certainly not installed, so the
    // check has something to fail against. Engines are a different kind of
    // dependency from heads and reach the same exit code, which is the part
    // worth holding: a pipeline reads the number, not the noun.
    let engines_lock = base.join("engines.lock");
    std::fs::write(
        &engines_lock,
        "engine vina version = AutoDock Vina v1.2.5 sha256 = ".to_owned()
            + &"ab".repeat(32)
            + " identification = executable
",
    )
    .unwrap();
    let engines_lock = engines_lock.to_str().unwrap().to_owned();

    let checkpoint = base.join("run.jsonl");
    let checkpoint = checkpoint.to_str().unwrap().to_owned();
    let installed = installed.to_str().unwrap().to_owned();
    let (fasta, bad_fasta) = (fasta.to_str().unwrap(), bad_fasta.to_str().unwrap());
    let wrong_mutation = wrong_mutation.to_str().unwrap();
    let (empty, corrupt, swapped) =
        (empty.to_str().unwrap(), corrupt.to_str().unwrap(), swapped.to_str().unwrap());

    let cases: Vec<(i32, &str, Vec<&str>)> = vec![
        (2, "an unknown flag", vec!["predict", "--task", "disorder", "--nonsense"]),
        (
            2,
            "stability without --mutations",
            vec!["--models", &installed, "predict", "--task", "stability", "-i", fasta],
        ),
        (
            2,
            "the CAID format on the wrong task",
            vec!["--models", &installed, "predict", "--task", "burial", "--format", "caid", "-i", fasta],
        ),
        (3, "no heads installed", vec!["--models", empty, "predict", "--task", "disorder", "-i", fasta]),
        (3, "corrupt weights", vec!["--models", corrupt, "predict", "--task", "disorder", "-i", fasta]),
        (
            3,
            "--offline with nothing staged",
            vec!["--models", &installed, "--offline", "predict", "--task", "disorder", "-i", fasta],
        ),
        (
            4,
            "a file that is not FASTA",
            vec!["--models", &installed, "predict", "--task", "disorder", "-i", bad_fasta],
        ),
        (3, "an engine lockfile that no longer matches", vec!["engines", "--check", &engines_lock]),
        (
            2,
            "a chunk size of zero",
            vec![
                "--models",
                &installed,
                "predict",
                "--task",
                "disorder",
                "-i",
                fasta,
                "--checkpoint",
                &checkpoint,
                "--chunk",
                "0",
            ],
        ),
        (
            2,
            "a checkpoint with the CAID format",
            vec![
                "--models",
                &installed,
                "predict",
                "--task",
                "disorder",
                "--format",
                "caid",
                "-i",
                fasta,
                "--checkpoint",
                &checkpoint,
            ],
        ),
        (
            4,
            "a mutation the sequence contradicts",
            vec![
                "--models",
                &installed,
                "predict",
                "--task",
                "stability",
                "-i",
                fasta,
                "--mutations",
                wrong_mutation,
            ],
        ),
    ];
    let _ = swapped;

    let mut wrong = Vec::new();
    for (want, what, args) in &cases {
        let (got, stdout) = run(args);
        if got != *want {
            wrong.push(format!("{what}: wanted {want}, got {got}"));
        }
        // `predict` streams results to standard output, so a failing run must
        // leave it empty: a pipe collecting results must never receive an
        // error as though it were data. `selftest` is a report command whose
        // standard output is the report, so this does not apply to it.
        if got != 0 && args.contains(&"predict") && !stdout.is_empty() {
            wrong.push(format!("{what}: wrote {} bytes to stdout while failing", stdout.len()));
        }
    }
    // A refused run must not leave a checkpoint behind. A file created by a
    // run that never started would be resumed by the next one.
    if Path::new(&checkpoint).exists() {
        wrong.push("a refused run created its checkpoint file".to_string());
    }
    std::fs::remove_dir_all(&base).ok();
    assert!(wrong.is_empty(), "the exit-code contract does not hold:\n  {}", wrong.join("\n  "));
}

/// Resuming is only safe if continuing the wrong checkpoint is impossible.
///
/// Needs real inference, because the checkpoint under test has to be one the
/// binary itself wrote: hand-building the header here would be a second
/// statement of its shape, and the two would drift.
#[test]
#[ignore = "embeds a sequence; run with --release -- --ignored"]
fn a_checkpoint_from_another_run_is_refused_and_an_interrupted_one_is_continued() {
    let Some(installed) = models() else {
        println!("no heads installed; skipping.");
        return;
    };
    let installed = installed.to_str().unwrap().to_owned();
    let base = scratch("resume");
    let ubq = base.join("ubq.fasta");
    std::fs::write(
        &ubq,
        ">ubiquitin\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG\n",
    )
    .unwrap();
    // Two sequences, so a chunk size of one gives a run with two chunks.
    let pair = base.join("pair.fasta");
    std::fs::write(
        &pair,
        ">ubiquitin\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG\n\
         >fragment\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEG\n",
    )
    .unwrap();

    let reference = base.join("reference.csv");
    let checkpoint = base.join("run.jsonl");
    let predict = |input: &Path, output: &Path, checkpoint: &Path| -> (i32, String) {
        let output = Command::new(env!("CARGO_BIN_EXE_opendna"))
            .args([
                "--models",
                &installed,
                "predict",
                "--task",
                "disorder",
                "-i",
                input.to_str().unwrap(),
                "-o",
                output.to_str().unwrap(),
                "--checkpoint",
                checkpoint.to_str().unwrap(),
                "--chunk",
                "1",
                "--no-manifest",
            ])
            .output()
            .unwrap();
        (output.status.code().unwrap_or(-1), String::from_utf8_lossy(&output.stderr).into_owned())
    };

    let (code, stderr) = predict(&pair, &reference, &checkpoint);
    assert_eq!(code, 0, "the reference run must finish:\n{stderr}");

    // The same checkpoint against a different input. The rows in it describe
    // sequences this run is not predicting, so continuing would produce a
    // table that is half one run and half another.
    let (code, stderr) = predict(&ubq, &base.join("wrong.csv"), &checkpoint);
    assert_eq!(code, 4, "a checkpoint for another input must be refused:\n{stderr}");
    assert!(stderr.contains("input digest"), "the refusal must name the field:\n{stderr}");

    // An interrupted run, as a kill partway through a write leaves it: the
    // first chunk intact and the second one half-written.
    let interrupted = base.join("interrupted.jsonl");
    let full = std::fs::read_to_string(&checkpoint).unwrap();
    let mut lines = full.lines();
    let header = lines.next().unwrap();
    let first = lines.next().unwrap();
    let torn = &lines.next().unwrap()[..20];
    std::fs::write(&interrupted, format!("{header}\n{first}\n{torn}")).unwrap();

    let resumed = base.join("resumed.csv");
    let (code, stderr) = predict(&pair, &resumed, &interrupted);
    assert_eq!(code, 0, "an interrupted run must continue:\n{stderr}");
    assert!(stderr.contains("Resuming"), "it should say it is resuming:\n{stderr}");

    // The point of the whole exercise: being interrupted changed nothing.
    assert_eq!(
        std::fs::read_to_string(&resumed).unwrap(),
        std::fs::read_to_string(&reference).unwrap(),
        "a resumed run must produce the same bytes as an uninterrupted one"
    );
    std::fs::remove_dir_all(&base).ok();
}

/// The two cases that need real inference.
///
/// Slow unoptimised, so run with `--release -- --ignored`. They are still
/// worth having: a contract that only describes failures says nothing about
/// the success it is contrasted with, and exit 5 is the only code that proves
/// the checks themselves can fail the run.
#[test]
#[ignore = "embeds a sequence; run with --release -- --ignored"]
fn a_working_run_exits_zero_and_a_wrong_model_exits_five() {
    let Some(installed) = models() else {
        println!("no heads installed; skipping.");
        return;
    };
    let base = scratch("inference");
    let fasta = base.join("ubq.fasta");
    std::fs::write(
        &fasta,
        ">ubiquitin\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG\n",
    )
    .unwrap();

    let (code, out) = run(&[
        "--models",
        installed.to_str().unwrap(),
        "predict",
        "--task",
        "disorder",
        "-i",
        fasta.to_str().unwrap(),
    ]);
    assert_eq!(code, 0, "a good install must predict");
    assert!(out.contains("probability"), "the table should reach standard output");

    // Burial's weights as the disorder head, metadata rewritten so the file
    // verifies: the install is intact and the numbers are wrong, which is
    // exactly what exit 5 is for.
    let swapped = base.join("swapped");
    copy_models(&installed, &swapped);
    let weights = std::fs::read(swapped.join("burial.safetensors")).unwrap();
    std::fs::write(swapped.join("disorder.safetensors"), &weights).unwrap();
    let path = swapped.join("disorder.metadata.json");
    let mut meta: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    meta["weights_sha256"] = sha256(&weights).into();
    std::fs::write(&path, serde_json::to_string_pretty(&meta).unwrap()).unwrap();

    let (code, out) = run(&["--models", swapped.to_str().unwrap(), "selftest"]);
    assert_eq!(code, 5, "a model that does not reproduce must exit 5");
    assert!(out.contains("FAILED"), "the report should name what failed:\n{out}");
    std::fs::remove_dir_all(&base).ok();
}

/// A corrupt head must stop `models` too, not only a prediction: the whole
/// point of the command is to be the thing an install script runs first.
#[test]
fn models_fails_on_corrupt_weights_and_passes_on_a_good_install() {
    let Some(installed) = models() else {
        println!("no heads installed; skipping.");
        return;
    };
    let base = scratch("models");
    let good = base.join("good");
    copy_models(&installed, &good);
    assert_eq!(run(&["--models", good.to_str().unwrap(), "models"]).0, 0);

    let path = good.join("stability.safetensors");
    let mut bytes = std::fs::read(&path).unwrap();
    bytes.push(0);
    std::fs::write(&path, bytes).unwrap();
    assert_eq!(run(&["--models", good.to_str().unwrap(), "models"]).0, 3);
    std::fs::remove_dir_all(&base).ok();
}

/// A small PDB with one chain of `count` residues.
///
/// Coordinates are a straight line rather than a real backbone, which is fine:
/// every case below refuses before anything is designed, and the ones that
/// reach the model fail on the checkpoint. `drop` leaves one atom out of one
/// residue, which is how the incomplete-backbone case is built -- by not
/// writing the atom rather than by filtering the text afterwards, so a change
/// to the column layout cannot silently turn that case into a different one.
fn straight_chain(count: usize, chain: char, drop: Option<(usize, &str)>) -> String {
    let mut text = String::new();
    let mut serial = 1;
    for residue in 0..count {
        #[allow(clippy::cast_precision_loss)]
        let base = residue as f64 * 3.8;
        for (name, offset) in [("N", 0.0), ("CA", 1.0), ("C", 2.0), ("O", 2.5)] {
            if drop == Some((residue, name)) {
                continue;
            }
            // Columns as the format defines them: serial 7-11, atom name
            // 13-16, residue name 18-20, chain 22, sequence number 23-26,
            // coordinates from 31.
            let _ = writeln!(
                text,
                "ATOM  {serial:>5} {name:^4} ALA {chain}{:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00",
                residue + 1,
                base + offset,
                0.0,
                0.0
            );
            serial += 1;
        }
    }
    text.push_str("END\n");
    text
}

/// `design`'s share of the contract.
///
/// None of this needs the `ProteinMPNN` weights, which are not redistributed
/// here. Every case either refuses before the checkpoint is opened or refuses
/// the checkpoint itself, and the two digest cases are the ones worth having:
/// a checkpoint that no longer matches the digest its converter recorded is
/// not a crash and not a bad input, and loading it anyway would produce
/// sequences nothing could account for.
#[test]
fn design_refuses_in_the_ways_the_contract_promises() {
    let base = scratch("design");
    let pdb = base.join("chain.pdb");
    std::fs::write(&pdb, straight_chain(6, 'A', None)).unwrap();
    let p = pdb.to_str().unwrap();

    let empty = base.join("empty-models");
    std::fs::create_dir_all(&empty).unwrap();
    let e = empty.to_str().unwrap();

    let mut failures = Vec::new();

    // No checkpoint: an installation problem, and the message has to say how
    // to make one, because the weights are deliberately not in this
    // repository and a bare "not found" sends the reader nowhere.
    let (code, said) = run_bare(&["design", "-i", p, "--models", e]);
    check(&mut failures, 3, "no checkpoint", code, "convert_proteinmpnn.py", &said);

    // Unreadable structure, checked before anything is loaded.
    let (code, said) = run_bare(&["design", "-i", base.join("none.pdb").to_str().unwrap(), "--models", e]);
    check(&mut failures, 4, "missing structure", code, "reading", &said);

    // A chain that is not there says which chains are.
    let (code, said) = run_bare(&["design", "-i", p, "--chain", "Q", "--models", e]);
    check(&mut failures, 4, "no such chain", code, "it has A", &said);

    // A request that cannot produce anything.
    let (code, said) = run_bare(&["design", "-i", p, "--designs", "0", "--models", e]);
    check(&mut failures, 2, "zero designs", code, "would produce nothing", &said);

    // A residue missing a backbone atom is an error naming the atom, not a
    // dropped residue and not an invented coordinate.
    let gappy = base.join("gappy.pdb");
    std::fs::write(&gappy, straight_chain(3, 'A', Some((1, "O")))).unwrap();
    let (code, said) = run_bare(&["design", "-i", gappy.to_str().unwrap(), "--models", e]);
    check(&mut failures, 4, "incomplete backbone", code, "backbone is incomplete", &said);

    // A checkpoint whose recorded digest is not the digest it has. Nothing is
    // corrupt as far as the operating system is concerned and the file opens
    // fine; it is simply not the file its provenance describes.
    let wrong = base.join("wrong-digest");
    std::fs::create_dir_all(wrong.join("proteinmpnn")).unwrap();
    std::fs::write(wrong.join("proteinmpnn/v_48_020.safetensors"), b"not a checkpoint").unwrap();
    std::fs::write(
        wrong.join("proteinmpnn/provenance.json"),
        r#"{"converted_sha256": "0000000000000000000000000000000000000000000000000000000000000000"}"#,
    )
    .unwrap();
    let (code, said) = run_bare(&["design", "-i", p, "--models", wrong.to_str().unwrap()]);
    check(&mut failures, 3, "digest does not match provenance", code, "replaced or damaged", &said);

    // The same file with an honest digest gets past that check and is refused
    // by the loader instead, which is the behaviour that matters: a matching
    // digest is not a claim that the bytes are a model.
    let honest = base.join("honest-digest");
    std::fs::create_dir_all(honest.join("proteinmpnn")).unwrap();
    std::fs::write(honest.join("proteinmpnn/v_48_020.safetensors"), b"not a checkpoint").unwrap();
    std::fs::write(
        honest.join("proteinmpnn/provenance.json"),
        format!(r#"{{"converted_sha256": "{}"}}"#, sha256(b"not a checkpoint")),
    )
    .unwrap();
    let (code, said) = run_bare(&["design", "-i", p, "--models", honest.to_str().unwrap()]);
    check(&mut failures, 3, "digest matches but the bytes are not a model", code, "will not load", &said);

    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
}

/// A PDBQT atom record in the columns Vina reads.
///
/// Written out here rather than borrowed from the engine crate's tests, so
/// that a change to the reader cannot quietly change the fixture it is tested
/// against as well.
fn pdbqt_atom(serial: u32, name: &str, ad: &str, xyz: [f64; 3]) -> String {
    format!(
        "ATOM  {serial:>5} {name:<4} UNL     1    {:8.3}{:8.3}{:8.3}  1.00  0.00     0.000 {ad:<2}",
        xyz[0], xyz[1], xyz[2]
    )
}

/// A prepared ligand: three atoms and the TORSDOF record Vina requires.
fn ligand_pdbqt(types: &[&str]) -> String {
    let mut text = String::from("ROOT\n");
    for (index, kind) in types.iter().enumerate() {
        let serial = u32::try_from(index).unwrap() + 1;
        writeln!(text, "{}", pdbqt_atom(serial, &format!(" C{serial}"), kind, [f64::from(serial), 0.0, 0.0]))
            .unwrap();
    }
    text.push_str("ENDROOT\nTORSDOF 2\n");
    text
}

/// What Vina writes: one MODEL per pose, each with its affinity remark.
fn poses_pdbqt(entries: &[(f64, &[&str])]) -> String {
    let mut text = String::new();
    for (index, (affinity, types)) in entries.iter().enumerate() {
        writeln!(text, "MODEL {}", index + 1).unwrap();
        writeln!(text, "REMARK VINA RESULT: {affinity:9.3}  {:9.3}  {:9.3}", 0.0, 0.0).unwrap();
        for (i, kind) in types.iter().enumerate() {
            let serial = u32::try_from(i).unwrap() + 1;
            writeln!(
                text,
                "{}",
                pdbqt_atom(serial, &format!(" C{serial}"), kind, [f64::from(serial), 0.0, 0.0])
            )
            .unwrap();
        }
        text.push_str("TORSDOF 2\nENDMDL\n");
    }
    text
}

/// A stand-in for Vina: answers `--version`, and otherwise exits 0 having
/// written nothing.
///
/// Writing nothing is not a simplification -- it is what Vina does when its
/// search finds no pose, and the case the contract has to get right. The
/// tests that need an output file put one where the engine would have left
/// it, which is the state a real run leaves behind.
fn stand_in_vina(dir: &Path) -> PathBuf {
    #[cfg(windows)]
    {
        let path = dir.join("stand-in-vina.cmd");
        std::fs::write(
            &path,
            // `echo %* | findstr` rather than `if "%1"=="--version"`: cmd
            // treats `=` as an argument separator, so Vina's own
            // `--receptor=path` spelling arrives as two batch parameters and
            // the `if` is a syntax error rather than a false comparison.
            "@echo off\r\n\
             echo %* | findstr /C:\"--version\" >nul && (echo AutoDock Vina stand-in & exit /b 0)\r\n\
             echo WARNING: Could not find any poses. No poses were written. 1>&2\r\n\
             exit /b 0\r\n",
        )
        .unwrap();
        path
    }

    #[cfg(not(windows))]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let path = dir.join("stand-in-vina.sh");
        std::fs::write(
            &path,
            "#!/bin/sh\n\
             if [ \"$1\" = \"--version\" ]; then echo 'AutoDock Vina stand-in'; exit 0; fi\n\
             echo 'WARNING: Could not find any poses. No poses were written.' >&2\n\
             exit 0\n",
        )
        .unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
        path
    }
}

/// Run the binary with the environment a dock test needs.
///
/// The override is always set, so a machine with a real Vina on `PATH` cannot
/// turn "no engine" into a docking run -- or, worse, into a docking run of
/// these fixtures.
fn run_dock(engine: Option<&Path>, args: &[&str]) -> (i32, String) {
    let nowhere = std::env::temp_dir().join("opendna-no-such-engine");
    let vina = engine.map_or(nowhere, Path::to_path_buf);
    let output =
        Command::new(env!("CARGO_BIN_EXE_opendna")).args(args).env("OPENDNA_VINA", &vina).output().unwrap();
    let said =
        format!("{}{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
    (output.status.code().unwrap_or(-1), said)
}

/// `dock`'s share of the contract, which needs no heads and no real engine.
///
/// Two cases carry most of the weight, and both are runs where Vina reported
/// success:
///
/// * it wrote no poses at all, which it does by exiting 0 with a warning on
///   standard error;
/// * it left a file holding poses of a different molecule, which is what a
///   stale output from an earlier run looks like.
///
/// Neither is a crash and neither shows up in an exit status, so each is
/// caught only by reading the output back and comparing it with the input.
#[test]
fn docking_refuses_in_the_ways_the_contract_promises() {
    let base = scratch("dock");
    let mut failures = Vec::new();

    let receptor = base.join("receptor.pdbqt");
    std::fs::write(
        &receptor,
        format!(
            "{}\n{}\n",
            pdbqt_atom(1, " N  ", "N", [0.0, 0.0, 0.0]),
            pdbqt_atom(2, " CA ", "C", [1.5, 0.0, 0.0])
        ),
    )
    .unwrap();

    let ligand = base.join("ligand.pdbqt");
    std::fs::write(&ligand, ligand_pdbqt(&["C", "N", "O"])).unwrap();

    let r = receptor.to_str().unwrap();
    let l = ligand.to_str().unwrap();
    let out = |tag: &str| base.join(tag).to_str().unwrap().to_string();

    // A box is a scientific choice, so there is no default and no guess.
    let (code, said) = run_dock(None, &["dock", "-r", r, "-l", l, "-o", &out("a")]);
    check(&mut failures, 2, "no search box", code, "decides which pocket", &said);

    // An input that is not there is the input's problem, named.
    let (code, said) = run_dock(
        None,
        &[
            "dock",
            "-r",
            r,
            "-l",
            "nope.pdbqt",
            "-o",
            &out("b"),
            "--center",
            "0",
            "0",
            "0",
            "--size",
            "20",
            "20",
            "20",
        ],
    );
    check(&mut failures, 4, "a ligand that is not there", code, "nope.pdbqt", &said);

    // A PDB has coordinates in the same columns, so it parses -- and is still
    // not a prepared ligand. The message has to name the tool that prepares
    // one, because that is the whole of the fix.
    let unprepared = base.join("unprepared.pdbqt");
    std::fs::write(
        &unprepared,
        "ATOM      1  C1  UNL A   1       1.000   0.000   0.000  1.00  0.00           C\n",
    )
    .unwrap();
    let (code, said) = run_dock(
        None,
        &[
            "dock",
            "-r",
            r,
            "-l",
            unprepared.to_str().unwrap(),
            "-o",
            &out("c"),
            "--center",
            "0",
            "0",
            "0",
            "--size",
            "20",
            "20",
            "20",
        ],
    );
    check(&mut failures, 4, "a ligand that was never prepared", code, "mk_prepare_ligand.py", &said);

    // A box nowhere near the receptor would score the ligand against empty
    // space, and the run is refused before the engine is even looked for.
    let (code, said) = run_dock(
        None,
        &[
            "dock",
            "-r",
            r,
            "-l",
            l,
            "-o",
            &out("d"),
            "--center",
            "500",
            "500",
            "500",
            "--size",
            "20",
            "20",
            "20",
        ],
    );
    check(&mut failures, 4, "a box that misses the receptor", code, "none of the receptor's", &said);

    // No engine is an installation problem, and nothing here docks without it.
    let (code, said) = run_dock(
        None,
        &["dock", "-r", r, "-l", l, "-o", &out("e"), "--center", "0", "0", "0", "--size", "20", "20", "20"],
    );
    check(&mut failures, 3, "no vina installed", code, "vina is not installed", &said);

    assert!(failures.is_empty(), "the dock contract does not hold:\n\n{}", failures.join("\n\n"));
}

/// What `dock` does with what the engine wrote, which is where the two
/// quiet failures live.
///
/// Both are runs where Vina reported success: one wrote no poses at all,
/// which it does by exiting 0 with a warning on standard error, and one left
/// a file holding poses of a different molecule, which is what a stale output
/// from an earlier run looks like. Neither is a crash and neither shows up in
/// an exit status, so each is caught only by reading the output back and
/// comparing it with the input.
#[test]
fn docking_checks_what_the_engine_wrote() {
    let base = scratch("dock-output");
    let mut failures = Vec::new();

    let receptor = base.join("receptor.pdbqt");
    std::fs::write(
        &receptor,
        format!(
            "{}\n{}\n",
            pdbqt_atom(1, " N  ", "N", [0.0, 0.0, 0.0]),
            pdbqt_atom(2, " CA ", "C", [1.5, 0.0, 0.0])
        ),
    )
    .unwrap();
    let ligand = base.join("ligand.pdbqt");
    std::fs::write(&ligand, ligand_pdbqt(&["C", "N", "O"])).unwrap();

    let r = receptor.to_str().unwrap();
    let l = ligand.to_str().unwrap();
    let out = |tag: &str| base.join(tag).to_str().unwrap().to_string();
    let engine = stand_in_vina(&base);
    // The engine ran, exited 0 and wrote nothing. This is the case a caller
    // that only reads the exit status gets wrong.
    let (code, said) = run_dock(
        Some(&engine),
        &["dock", "-r", r, "-l", l, "-o", &out("f"), "--center", "0", "0", "0", "--size", "20", "20", "20"],
    );
    check(&mut failures, 5, "an engine that wrote no poses", code, "wrote no poses", &said);

    // A file left over from a run of something else: right name, right place,
    // wrong molecule.
    let stale = base.join("g");
    std::fs::create_dir_all(stale.join("engine")).unwrap();
    std::fs::write(stale.join("engine/poses.pdbqt"), poses_pdbqt(&[(-9.5, &["C", "N", "S"])])).unwrap();
    let (code, said) = run_dock(
        Some(&engine),
        &["dock", "-r", r, "-l", l, "-o", &out("g"), "--center", "0", "0", "0", "--size", "20", "20", "20"],
    );
    check(&mut failures, 5, "poses of another molecule", code, "not the ligand that was docked", &said);

    // And the run that should work: the same stand-in, over an output file
    // holding poses of the ligand that was sent.
    let good = base.join("h");
    std::fs::create_dir_all(good.join("engine")).unwrap();
    std::fs::write(
        good.join("engine/poses.pdbqt"),
        poses_pdbqt(&[(-9.5, &["C", "N", "O"]), (-8.0, &["C", "N", "O"])]),
    )
    .unwrap();
    // The `--engine-arg` values start with a dash, which clap refuses unless
    // the argument allows hyphen values -- the defect that reached `fold`'s
    // documented example and was found by running `dock` against a real Vina.
    #[rustfmt::skip]
    let (code, said) = run_dock(
        Some(&engine),
        &["dock", "-r", r, "-l", l, "-o", &out("h"), "--center", "0", "0", "0",
          "--size", "20", "20", "20", "--engine-arg", "--cpu", "--engine-arg", "2"],
    );
    check(&mut failures, 0, "a working dock", code, "2 pose(s)", &said);
    if !said.contains("--cpu 2") {
        failures.push(format!("--engine-arg did not reach the command line:\n{said}"));
    }
    if code == 0 {
        let written = std::fs::read(good.join("poses.pdbqt")).unwrap();
        let engine_file = std::fs::read(good.join("engine/poses.pdbqt")).unwrap();
        if written != engine_file {
            failures.push("the poses written are not the bytes the engine wrote".to_string());
        }

        // The manifest is written by default, and a docking manifest without
        // the box is a score without the question it answers.
        let manifest = std::fs::read_to_string(good.join("poses.manifest.json")).unwrap();
        for needed in [
            "\"task\": \"dock\"",
            "\"centre_angstrom\"",
            "\"size_angstrom\"",
            "\"seed\": 0",
            "\"receptor_atoms_inside\": 2",
            "\"affinity_kcal_per_mol\": -9.5",
        ] {
            if !manifest.contains(needed) {
                failures.push(format!("the manifest does not record {needed}:\n{manifest}"));
            }
        }
    }

    assert!(failures.is_empty(), "the dock contract does not hold:\n\n{}", failures.join("\n\n"));
}

/// A PDB with hydrogens, the shape a prepared structure has.
fn prepared_pdb() -> String {
    let mut text = String::new();
    for (serial, name, element, x) in
        [(1u32, "N", "N", 0.000_f64), (2, "H", "H", 0.900), (3, "CA", "C", 1.458), (4, "HA", "H", 1.800)]
    {
        let _ = writeln!(
            text,
            "ATOM  {serial:>5}  {name:<3} ALA A   1    {x:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {element:>2}",
            0.0, 0.0
        );
    }
    text.push_str("END\n");
    text
}

/// The same structure as it comes out of the PDB: no hydrogens anywhere.
fn unprepared_pdb() -> String {
    prepared_pdb().lines().filter(|l| !l.ends_with(" H")).collect::<Vec<_>>().join("\n") + "\n"
}

/// An interpreter that answers the version probe and then does nothing.
///
/// Doing nothing is the case worth having: `OpenMM` is driven by a script this
/// binary writes, so an interpreter that exits 0 without running it leaves no
/// report, and a command that took that for success would report a dynamics
/// run that never happened.
fn silent_interpreter(dir: &Path) -> PathBuf {
    #[cfg(windows)]
    {
        let path = dir.join("stand-in-python.cmd");
        std::fs::write(
            &path,
            "@echo off\r\n\
             echo %* | findstr /C:\"import openmm\" >nul && (echo openmm 8.2.0-stand-in & exit /b 0)\r\n\
             exit /b 0\r\n",
        )
        .unwrap();
        path
    }

    #[cfg(not(windows))]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let path = dir.join("stand-in-python.sh");
        std::fs::write(
            &path,
            "#!/bin/sh\n\
             case \"$*\" in *'import openmm'*) echo 'openmm 8.2.0-stand-in'; exit 0;; esac\n\
             exit 0\n",
        )
        .unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
        path
    }
}

/// An interpreter that answers the version probe and then refuses the run.
///
/// Exit 4 is the script's own convention for a request it will not carry out,
/// as opposed to a defect: `OpenDNA` has to read it as a bad input rather
/// than as something to report.
fn refusing_interpreter(dir: &Path) -> PathBuf {
    #[cfg(windows)]
    {
        let path = dir.join("refusing-python.cmd");
        std::fs::write(
            &path,
            "@echo off\r\n\
             echo %* | findstr /C:\"import openmm\" >nul && (echo openmm 8.6.1-stand-in & exit /b 0)\r\n\
             echo ERROR: force field would not load 1>&2\r\n\
             exit /b 4\r\n",
        )
        .unwrap();
        path
    }

    #[cfg(not(windows))]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let path = dir.join("refusing-python.sh");
        std::fs::write(
            &path,
            "#!/bin/sh\n\
             case \"$*\" in *'import openmm'*) echo 'openmm 8.6.1-stand-in'; exit 0;; esac\n\
             echo 'ERROR: force field would not load' >&2\n\
             exit 4\n",
        )
        .unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
        path
    }
}

fn run_md(engine: Option<&Path>, args: &[&str]) -> (i32, String) {
    let nowhere = std::env::temp_dir().join("opendna-no-such-interpreter");
    let python = engine.map_or(nowhere, Path::to_path_buf);
    let output = Command::new(env!("CARGO_BIN_EXE_opendna"))
        .args(args)
        .env("OPENDNA_OPENMM_PYTHON", &python)
        .output()
        .unwrap();
    let said =
        format!("{}{}", String::from_utf8_lossy(&output.stdout), String::from_utf8_lossy(&output.stderr));
    (output.status.code().unwrap_or(-1), said)
}

/// `md`'s share of the contract.
///
/// The refusals here are the ones that have to happen before anything runs,
/// because each of them is a run that would otherwise finish and mean nothing:
/// no force field, a timestep the constraints do not support, a structure with
/// no hydrogens in it. The last case is the one that needs an engine -- an
/// interpreter that exits 0 having run nothing -- and is exit 5 rather than 0
/// for the same reason Vina writing no poses is.
#[test]
fn dynamics_refuses_in_the_ways_the_contract_promises() {
    let base = scratch("md");
    let good = base.join("prepared.pdb");
    std::fs::write(&good, prepared_pdb()).unwrap();
    let bare = base.join("no-hydrogens.pdb");
    std::fs::write(&bare, unprepared_pdb()).unwrap();
    let out = |tag: &str| base.join(tag).display().to_string();
    let input = good.to_str().unwrap().to_string();
    let mut failures = Vec::new();

    // No force field, and there is no default: a usage error, like a missing
    // search box in `dock`.
    let (code, said) = run_md(None, &["md", "-i", &input, "-o", &out("a")]);
    check(&mut failures, 2, "dynamics with no force field", code, "no default", &said);

    // A timestep the constraints do not support. This one matters most: the
    // run would finish.
    let (code, said) = run_md(
        None,
        &[
            "md",
            "-i",
            &input,
            "-o",
            &out("b"),
            "-f",
            "amber14-all.xml",
            "--timestep",
            "2.0",
            "--constraints",
            "none",
        ],
    );
    check(&mut failures, 2, "a 2 fs step with nothing constrained", code, "--constraints none", &said);

    // A structure with no hydrogens, which an all-atom force field cannot
    // parameterise. Refused with the tool that fixes it.
    let (code, said) =
        run_md(None, &["md", "-i", bare.to_str().unwrap(), "-o", &out("c"), "-f", "amber14-all.xml"]);
    check(&mut failures, 4, "a structure with no hydrogens", code, "pdbfixer", &said);

    // The same structure, asserted to be deliberate, gets as far as looking
    // for an interpreter.
    let (code, said) = run_md(
        None,
        &[
            "md",
            "-i",
            bare.to_str().unwrap(),
            "-o",
            &out("d"),
            "-f",
            "amber14-all.xml",
            "--allow-no-hydrogens",
        ],
    );
    check(&mut failures, 3, "--allow-no-hydrogens reaching the engine check", code, "import openmm", &said);

    // A structure that is not there at all.
    let (code, said) =
        run_md(None, &["md", "-i", &out("missing.pdb"), "-o", &out("e"), "-f", "amber14-all.xml"]);
    check(&mut failures, 4, "a structure that is not there", code, "reading", &said);

    // No interpreter.
    let (code, said) = run_md(None, &["md", "-i", &input, "-o", &out("f"), "-f", "amber14-all.xml"]);
    check(&mut failures, 3, "no openmm", code, "import openmm", &said);

    // An interpreter that exits 0 having run nothing.
    let engine = silent_interpreter(&base);
    let (code, said) = run_md(Some(&engine), &["md", "-i", &input, "-o", &out("g"), "-f", "amber14-all.xml"]);
    check(&mut failures, 5, "an interpreter that ran nothing", code, "wrote no report", &said);
    if code == 5 {
        let script = base.join("g").join("engine").join("md.py");
        if script.is_file() {
            let written = std::fs::read_to_string(&script).unwrap();
            if written != opendna_engine::md::SCRIPT {
                failures.push("the script written out is not the script that is embedded".into());
            }
        } else {
            failures.push(format!("the method was not written to {}", script.display()));
        }
        let settings = base.join("g").join("engine").join("settings.json");
        let text = std::fs::read_to_string(&settings).unwrap_or_default();
        for expected in ["amber14-all.xml", "\"constraints\": \"hbonds\"", "\"seed\": 0"] {
            if !text.contains(expected) {
                failures.push(format!("the settings file does not record {expected}:\n{text}"));
            }
        }
    }

    // A cutoff the periodic box cannot hold. OpenMM refuses this itself, but
    // as a traceback asking to be reported; a real run of a 1.44 nm water box
    // is what put this check in front of the launch.
    let boxed = base.join("periodic.pdb");
    std::fs::write(
        &boxed,
        format!("CRYST1   14.380   14.380   14.380  90.00  90.00  90.00 P 1           1\n{}", prepared_pdb()),
    )
    .unwrap();
    let (code, said) =
        run_md(None, &["md", "-i", boxed.to_str().unwrap(), "-o", &out("h"), "-f", "amber14-all.xml"]);
    check(&mut failures, 2, "a cutoff larger than half the box", code, "shortest box edge", &said);

    // The script's own refusals -- a force field that will not load, a
    // structure it cannot parameterise -- come back as exit 4, not as a
    // request for a bug report. A real run of a misspelled force field name
    // asked for one before this existed.
    let refusing = refusing_interpreter(&base);
    let (code, said) =
        run_md(Some(&refusing), &["md", "-i", &input, "-o", &out("i"), "-f", "not-a-forcefield.xml"]);
    check(&mut failures, 4, "a force field the engine will not load", code, "refused the request", &said);

    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
