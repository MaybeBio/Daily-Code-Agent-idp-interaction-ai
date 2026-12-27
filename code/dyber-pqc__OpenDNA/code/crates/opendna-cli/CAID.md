# Submitting the disorder head to CAID

[CAID](https://caid.idpcentral.org) is the Critical Assessment of Intrinsic
Disorder: the organisers run participants' software on blind targets and score
it themselves. That is the point. Our own CAID3 number is a reimplementation
of their protocol against their published reference file — honest, but we held
the answers while computing it. A CAID ranking is the same measurement made
by someone who does not.

The disorder head is the one worth entering. On CAID3 Disorder-PDB it scores
AUROC 0.941 by our reckoning, against published figures of 0.925 for AIUPred
v3 and 0.954 for MUSE-IDR.

## What CAID needs, and what we hand over

CAID wants runnable software, not a file of predictions, which is why the CLI
is the submission. Given a FASTA of targets it writes their format directly:

```bash
opendna --models models predict --task disorder \
    -i targets.fasta --format caid -o OpenDNA.caid
```

The format, verified against `vectorized_metrics/parsers.py` in
[BioComputingUP/CAID](https://github.com/BioComputingUP/CAID) and against
`AIUPred.caid`, a real CAID3 entry, rather than inferred from prose:

```text
>DP02732
1	M	0.727	1
2	E	0.774	1
```

One `>accession` block per target; tab-separated 1-based position, residue,
score, and the binary call. Their parser accepts three columns and derives the
call by thresholding at 0.5; we emit four, so the call is ours on the record.

**The two do not agree, and that is deliberate.** This head's threshold is
0.34, read from `disorder.metadata.json` rather than compiled in — calibration
moved it there and the reasoning is in
[VALIDATION.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/docs/VALIDATION.md). So a scorer that uses our fourth
column scores the operating point we chose, and one that derives its own from
0.5 scores a different, worse one. AUROC and AUPRC are threshold-free and are
identical either way, which is why those are the figures to compare; only the
MCC, F1 and balanced-accuracy columns depend on which call is used.

### Three things that will silently ruin a submission

**The accession must be the first token of the FASTA header.** Their reference
parser does `acc, *desc = header[1:].split()`, and `parse_prediction` skips
any target whose accession is not in the reference *without complaining*. Emit
the whole header and the submission scores zero targets while looking like it
merely failed. The CLI takes the first token.

**This format carries no provenance comments.** Every other output the CLI
writes has a `#` block with the model version and the card's limitations. Here
it cannot: their reader groups lines on whether they start with `>`, so a
leading comment becomes a block of its own, is read as an accession, and
shifts every later target's body onto the wrong protein. It would parse
without error and score nonsense. Provenance goes to a sidecar
`<output>.provenance.txt` instead.

**CAID's reference file is not a FASTA you can feed straight in.** It is three
lines per record — header, sequence, then a per-residue label line of `0`, `1`
and `-` for "not assessed". A FASTA reader strips digits from sequence lines,
because numbered sequence lines are an old convention, so the `0`s and `1`s
vanish; the dashes do not, and get appended to the sequence as residues. On
CAID3 Disorder-PDB that is 239 of the 319 targets and 61,183 phantom
positions. `predict` now refuses any sequence containing `-` for this reason
and tells you which it thinks you have; pass the sequences alone. Nothing
strips the dashes for you, because for a genuinely aligned FASTA that would
silently renumber every residue after the gap, and position is what a
submission is joined on.

No published number came from this: `scripts/validate_caid.py` refuses a
prediction whose length or residue column disagrees with the reference, so the
mistake fails loudly there rather than scoring. It is still worth a refusal in
the tool, because someone scoring their own way gets a plausible-looking
result instead.

## The container, and the layout their harness reads

CAID does not take a file of predictions. It takes a **CPU-only container**:
the organisers run it on blind targets themselves, which is the whole point of
the exercise. Their harness hands the container a FASTA of many sequences and
reads one file per protein back out, under a directory named for the
"flavour" being predicted — a method entering both disorder and binding writes
`disorder/P04637.caid` and `binding/P04637.caid`. Per-sequence execution time
is recorded.

`--caid-dir` writes exactly that layout:

```bash
opendna --models models predict --task disorder \
    -i targets.fasta --format caid --caid-dir out/
```

```text
out/disorder/DP03818.caid
out/disorder/DP03819.caid
...
out/provenance.txt
```

One flavour, `disorder`, because there is one head. The provenance that cannot
go inside the files sits beside the flavour directory rather than in it, so
nothing in `disorder/` is anything but a target.

A run that would leave a target behind from an earlier one is refused. The
submission is the whole directory, not the files the last run wrote, so a run
over 400 targets followed by one over 319 would submit the 81 stragglers --
scored against a reference that may no longer list them, from a model that may
no longer be the one claimed. Re-running the *same* targets overwrites them
and is allowed, because fixing a FASTA and running again should work. Files
that are not targets are left alone.

`-o` and `--caid-dir` can be given together: the single document is what you
score a reference set with, the directory is what the harness reads, and
wanting both is ordinary. Given neither, the document goes to standard output
as before.

### What their guidelines actually require

Read from <https://caid.idpcentral.org/challenge> on 2026-12-23, under
"Developers guidelines". Two things this document previously asserted were
wrong, and both were wrong in the expensive direction — they would have
produced an image the organisers reject:

| Said here before | What they ask for |
| --- | --- |
| The 600 MB ESM-2 model "must also be inside the image" | The opposite: "do not include the model or its weights inside the container". Large models are mounted at run time, or they precompute the embeddings |
| Per-sequence timing: "the harness records it; we do not" | "The software has to create the `timings.csv` file" — it is our obligation, not theirs |

Their hard requirements, and where each is met:

| Requirement | Met by |
| --- | --- |
| Runs on CPU, no GPU | No CUDA in `caid/Dockerfile`; the CPU is what `--device auto` finds in it |
| Command line, no interaction | One entrypoint taking two paths |
| Works with no internet access | `--offline`, and `--network none` in the documented run; the image carries no certificate roots at all, so there is nothing for a reader to wonder about |
| Under 48 GB of RAM | A 150M-parameter embedder and a 3.4 MB head |
| No more than 24 threads | `--threads`, which sets `RAYON_NUM_THREADS` before the tensor library builds its pool. `OPENDNA_THREADS` in the image, default 4 |
| Under 6 hours for one sequence | Measured over all 319 CAID3 Disorder-PDB targets, one at a time at 8 threads: slowest 14.0 s, median 0.70 s, fastest 0.06 s |
| Ambiguous residues must score, not crash | `B Z J U O X` all score — checked by running them, not assumed. ESM-2 has its own token for `B U Z O X`; `J` becomes `<unk>`, which is defined behaviour and not a crash |
| One file per protein, named for the FASTA identifier | `--caid-dir`, above |
| `timings.csv` | `--timings`, below |

### The image

```bash
docker build -f caid/Dockerfile -t opendna-caid .
docker run --rm --network none \
    -v "$PWD/in:/in:ro" -v "$PWD/out:/out" \
    -v /srv/esm2_t30_150M_UR50D:/embedder:ro \
    opendna-caid /in/targets.fasta /out
```

Both paths are arguments, because their guidelines ask for no hard-coded paths.
The embedding model is **not** in the image, as they ask: the directory holding
it is named by `OPENDNA_EMBEDDER` and mounted read only, and it needs exactly
the two files `opendna stage --to <dir>` writes. The submission form has to
tell them that path — their guidelines require the documentation to state where
additional input is mounted.

What it writes, and nothing else:

```text
out/disorder/DP03818.caid
out/provenance.txt
out/timings.csv
```

### `timings.csv`

```bash
opendna --models models --offline predict --task disorder \
    -i targets.fasta --format caid --caid-dir out/ --timings out/timings.csv
```

```text
# Running OpenDNA 0.6.0-rc1 (disorder head 1.1.0, facebook/esm2_t30_150M_UR50D), started Wed Dec 23 12:15:57 UTC 2026
sequence,milliseconds
DP02732,6450
DP03818,57
```

A timed run and a batched run are not byte-identical, and that is the already
documented consequence of changing the batch: padding changes the order of
floating-point sums. Measured across all 319 targets, batched against one at a
time: **3 residues of 160,422 differ**, each by 0.001 in the third decimal, and
**no binary call changes**. Worth knowing before submitting, because the file
their harness scores is the timed one and the file you validated may be the
batched one.

Over the whole CAID3 Disorder-PDB set at 8 threads, measured rather than
estimated: 319 targets in 426.7 s unbatched, median 0.70 s, slowest 14.0 s
(`DP04005`, a windowed target), fastest 0.06 s. Their limit is 6 hours for one
sequence, so there is no target here within three orders of magnitude of it.

**Asking for it turns batching off.** The fast path embeds many sequences in
one pass, which is why 319 targets take minutes; it also means the time a
batch took belongs to no single sequence in it. Dividing shared work by the
number of sequences and calling the quotient a measurement would be a fabricated
number in a file whose entire purpose is to report a measured one. So each
target is embedded and scored alone when timings are asked for. The run is
slower and every row is true.

### What is still not done

* **Precomputed embeddings are not supported.** Their preferred arrangement is
  that they compute the language-model embeddings and hand the software a
  `.npy` or `.h5` file. Nothing here reads one, so the image mounts the model
  instead — which their guidelines do sanction for large models, but it is the
  second choice, and it means they must mount a 568 MB directory for us. A
  `--embeddings` flag reading `.npy` would also need the shape and the layer
  pinned: this head wants the final hidden state of
  `facebook/esm2_t30_150M_UR50D`, 640 values per residue, and an embedding
  from any other model or layer would produce confident nonsense rather than
  an error unless the width is checked.
* **The image has never run a prediction.** Everything above the weights is
  checked on every commit by the `CAID container` job: the image builds, the
  entrypoint runs, and all four refusals fire with the exit code this
  project's contract gives them. But CI has no weights — they are published
  separately and `models/*.safetensors` is not in git — so no run through the
  container has produced a `.caid` file. The prediction path itself is
  verified outside the container, over all 319 CAID3 targets, which is the
  same binary with the same arguments. That is not the same as having run the
  thing being submitted.
* **There is no open round to submit to.** CAID4's submission deadline was
  30 June 2026 and its preliminary results were due 1 December 2026; the
  challenge page lists no CAID5 timeline. Whatever is built here waits for
  the next call, so the date this was last checked against their page matters
  and is recorded above.

## Before submitting

1. **Check the deadline and the current categories** on
   <https://caid.idpcentral.org>. CAID4 has launched, with disorder, binding
   and linker categories, but the dates are on the site and are not reproduced
   here because a stale deadline in a repository is worse than none.

2. **Enter only the disorder category.** There is no binding or linker head,
   and entering a category you cannot predict wastes the organisers' compute.

3. **Confirm the targets parse.** Real CAID targets contain residues the
   strict FASTA reader refuses — `DP03745` has a selenocysteine at position
   48. The CLI reads sequences as written for exactly this reason, and ESM-2
   has a distinct token for `U`, so the residue is used rather than collapsed
   to `X`. If a future target carries something stranger, the run should still
   complete; check the output covers every target.

4. **Expect windowing on long targets.** 34 of the 319 CAID3 Disorder-PDB
   proteins exceed ESM-2's 1024-residue limit and are covered by overlapping
   windows. No published CAID entrant does this, so those targets are not
   scored the way another method would score them. It is in the benchmark
   report's caveats and should be mentioned in the submission notes.

5. **State what the head is.** A small network on frozen ESM-2 150M
   embeddings — not a fine-tuned language model. Trained on DisProt 2025_12
   with CAID3 proteins held out of training entirely, which was verified
   rather than assumed: 318 of the 319 appear only in our test split, and
   none in train or validation.

## Validating the output without running their code

```bash
python scripts/validate_caid.py OpenDNA.caid reference.fasta
```

It reads the head's threshold from `disorder.metadata.json` and says which it
used. It held the column to 0.5 until this was found, and so rejected the
CLI's own output — the disagreement a second implementation exists to catch.
Pass a threshold as a third argument to check against a different one.

`parse_prediction` is short enough to reimplement, and doing so avoids
executing a cloned repository. The checks worth making are: every accession
matches the reference; the residue column equals the reference sequence;
positions are contiguous from 1; the binary column equals the scores
thresholded at the head's own threshold; and the recomputed AUROC over assessed residues matches
what `opendna-train bench` reported. If the last two agree, the file and the
benchmark describe the same model.
