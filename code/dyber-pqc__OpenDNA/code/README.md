# OpenDNA

Protein property prediction that runs on your own machine. No server, no
account, no network: sequences stay where you opened them.

Four trained models score candidate sequences for per-residue disorder,
per-residue solvent accessibility (`burial`), solubility, and the stability
effect of a point mutation. Each is a small head
on frozen [ESM-2](https://huggingface.co/facebook/esm2_t30_150M_UR50D)
embeddings. When a model is missing the answer is an error saying so — there
is no heuristic fallback anywhere, and no number in the interface comes from
anything but a trained model.

## Who this is for

**If you have candidate sequences you cannot upload, and you want to triage
them before committing bench time**, this is built for you. Of the commercial
protein-design platforms, essentially all are cloud-only; the reason to use
OpenDNA is usually not that it predicts better but that it predicts at all
inside an environment where sending unpublished constructs to a vendor is not
allowed.

Concretely, it is useful today if you are:

- **Working on intrinsic disorder.** The disorder head is competitive with the
  CAID3 field (below), runs over a whole proteome from one command, and costs
  nothing.
- **Screening constructs under IP or data-governance constraints.** Nothing
  leaves the machine, so there is no review to pass.
- **Somewhere that has to show its work.** Every prediction carries the model
  version, the embedding model, and the limitations from that model's card;
  every dataset file is checksummed; the published models and this repository
  provably describe the same build.

It is **not** yet useful if you need free-energy calculation, a trained
antibody model, a signed installer, or a support contract. Those are either
absent or unfinished, and the section below says which. Structures it will
predict, ligands it will dock and dynamics it will run, but only by driving an
ESMFold, ColabFold, AutoDock Vina or OpenMM you installed yourself. For antibodies it will tell you how often each 9-residue
window of a heavy chain occurs in human repertoires, which is a count over a
published table rather than a model — see below.

## Quick start

Take `opendna` for your platform from
[v0.6.0-rc1](https://github.com/dyber-pqc/OpenDNA/releases/tag/v0.6.0-rc1),
check it against the `SHA256SUMS` published beside it, and put it on your
path. There is nothing to install and no runtime to bring along. To build it
instead, see [Build](#build).

That tag is the newest build and the only one this repository describes. It is
marked a pre-release because the desktop installers are unsigned and none of
them has been opened on a machine; the command-line binary is the part that
has been exercised. The v0.4.x releases still on the
[releases page](https://github.com/dyber-pqc/OpenDNA/releases) are the earlier
Python and React program, which no longer exists — do not install them.

Predictions need the trained heads, which are not bundled:

```bash
hf auth login                 # once; the three gated heads need it
hf download dyber-pqc/opendna-disorder --local-dir models
export OPENDNA_MODELS=$PWD/models
```

`disorder`, `burial` and `stability` are **gated**: the first download asks you
to accept the [model licence](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE-MODELS.md), and acceptance is granted
automatically — there is nobody to wait for. The gate is there because the
licence reserves redistribution and network serving, and what that restriction
actually rests on is the agreement somebody accepted, not the licence file
sitting beside the weights. Without a login those three fail with
`GatedRepoError`, which is the gate working rather than a fault.

`solubility` is not gated and downloads anonymously. It is CC BY-SA 2.1 JP,
which grants redistribution outright, so gating a file anyone may then pass on
would be friction protecting nothing — and its share-alike obligation travels
with it.

Check what you got against what this repository says it should be:

```bash
opendna --models models models        # verifies each file against its metadata
```

Check that this machine reproduces the numbers the heads were published with:

```bash
opendna selftest
```

Then score a whole FASTA file:

```bash
opendna predict --task disorder --input candidates.fasta --output disorder.csv
```

`--task` takes `disorder`, `burial`, `solubility` or `stability`; `--format`
takes `csv`, `tsv`, `json`, or `caid` for a CAID submission. A run that will
take hours can be made interruptible with `--checkpoint`. See
[crates/opendna-cli](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/crates/opendna-cli) for the command, and
[CAID.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/crates/opendna-cli/CAID.md) for the assessment format.

To design a sequence for a backbone instead of scoring a sequence you already
have — the question the other way round:

```bash
python scripts/convert_proteinmpnn.py --weights v_48_020.pt --out models/proteinmpnn
opendna design --input 1crn.pdb --chain A --designs 8 --temperature 0.1
```

This is a port of [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) (MIT),
checked against the published model rather than reimplemented from the paper:
on two structures it reproduces the reference's encoder output to 3.1e-6 and
its per-position log-probabilities to 2.3e-5. The weights are not
redistributed here; fetch `v_48_020.pt` from that repository and convert it
once with the script above, which refuses a checkpoint whose digest it does not
recognise. Without it the command exits 3 naming the file it looked for.

**Nothing in this repository says whether a designed sequence folds.** The
model was trained to recover native sequences from backbones, and sequence
recovery against the deposited sequence — which is what the output reports — is
not a success rate. The output and its manifest say so in full.

To dock a ligand into a receptor, with an AutoDock Vina you installed:

```bash
opendna dock -r receptor.pdbqt -l ligand.pdbqt -o poses/ \
  --center 15.190 53.903 16.917 --size 20 20 20
```

Both inputs must already be PDBQT, from `prepare_receptor` (ADFR suite) and
Meeko's `mk_prepare_ligand.py`; OpenDNA will not assign AutoDock types and
partial charges, and refuses an unprepared file with the name of the tool that
prepares it. There is no default search box, because the box decides which
pocket is being asked about. Every pose that comes back is compared with the
ligand that was sent, atom for atom — which is what catches a run that reported
success and wrote nothing, or wrote a file from somewhere else.

To minimise a structure and run dynamics on it, with an OpenMM you installed:

```bash
opendna md -i prepared.pdb -o run/ \
  --forcefield amber14-all.xml --steps 5000 --report-every 1000
```

The structure must already be prepared — hydrogens present, and solvated if it
is to be solvated — which PDBFixer does and OpenDNA does not. There is no
default force field, because a force field decides what every energy means, and
a timestep longer than the constraints support is refused rather than run.
OpenMM is a library rather than a program, so the method is a Python script
OpenDNA carries: it is written into `run/engine/md.py` and hashed into the
manifest, so the exact program that produced a number can be read. What comes
out is a trajectory and some energies, and nothing more — no stability, no
affinity, no free energy.

The desktop application is the same models with a structure viewer; see
[Build](#build).

From a notebook instead, with the provenance attached to the frame rather than
left behind in a CSV:

```python
import opendna
run = opendna.predict("disorder", {"ubiquitin": sequence})
run.frame.head()
run.cite()
```

See [bindings/python](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/bindings/python). What changed between releases, and what
each one does not cover, is in [docs/CHANGELOG.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/docs/CHANGELOG.md).

## What it looks like

The desktop application, with ubiquitin (PDB `1UBQ`) imported from a local
file. The structure comes from the file itself; everything in the right-hand
panel is computed on this machine.

![The OpenDNA desktop application showing the 1UBQ structure, with sequence properties, a hydropathy profile and per-chain structure statistics](https://github.com/dyber-pqc/OpenDNA/raw/HEAD/docs/images/desktop-1ubq-properties.png)

Predictions run from the same panel, against the heads installed locally. Each
head reports the version that produced the number, and what the number does
not cover is written next to it rather than in a footnote somewhere else:

![The predictions panel after running disorder on 1UBQ: zero of 76 residues called disordered, the threshold, and the caveats about how the training set was annotated](https://github.com/dyber-pqc/OpenDNA/raw/HEAD/docs/images/desktop-1ubq-disorder.png)

Ubiquitin is a small, compactly folded protein, so zero disordered residues is
the answer one would hope for. One agreeable result is not evidence that a
model works; the numbers that speak to that are below, and they come from the
command line, not from this window.

## How good the models are

Two kinds of number, and the distinction matters more than the values.
**In-domain** is our own held-out test split: how a head does on data drawn
the way its training data was drawn. **External** is a reference set that
other published methods also report on, which is the only kind that says where
a head stands relative to the field.

| Head | In-domain test | External |
|---|---|---|
| **Disorder** | AUROC 0.883 | **AUROC 0.941** on CAID3 Disorder-PDB |
| Accessibility | Spearman 0.737 | not benchmarked externally yet |
| Stability (ΔΔG) | Spearman 0.674 | Spearman 0.442 over 4 ProteinGym assays |
| Solubility | Spearman 0.701 | none exists under usable terms |

**Disorder is the strong one.** Published CAID3 Disorder-PDB figures include
AIUPred v3 at 0.925 and MUSE-IDR at 0.954, so 0.941 sits inside that field.
Two caveats, both ours: this is a reimplementation of the CAID protocol
against their published reference file, not an official CAID entry; and 34 of
the 319 targets exceed ESM-2's length limit and were covered by overlapping
windows, which no published entrant does. The number was independently
recomputed in numpy at 0.9409 by `scripts/validate_caid.py`, so it is not an
artefact of one implementation.

It scores *higher* externally than in-domain, which is not an improvement but
a different target: our split labels unannotated residues ordered, because
DisProt records only demonstrated disorder, so the negative class contains
disordered residues nobody has shown yet. CAID masks what it did not assess.

**Stability is a ranking signal, not a measurement.** It falls from 0.674 to
0.442 out of domain because it trains on single domains of 32–74 residues and
the external assays are whole proteins of 164–403. The in-domain figure
overstates generalisation by roughly 0.23 Spearman. All four assays correlate
positively, so the ordering is right; treat an individual ΔΔG as weak.

**Solubility has no external number** because the benchmarks for it come from
sources whose terms forbid redistribution, or from services that have been
retired. Saying so beats quoting the in-domain figure as though it were
comparable.

Both suites are reproducible with `opendna-train bench`; the reports and the
reasoning are in [training/benchmarks](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/training/benchmarks). A bigger
embedding model was tried and rejected: ESM-2 650M made the disorder head
*worse* on every external metric, for 2.61 GB of weights against 0.60 GB.

## What it does not do

Earlier versions of this README advertised all of these. None of them is
implemented here:

- free-energy calculation of any kind
- backbone design — generating a fold, rather than a sequence for one
- any trained antibody model, light-chain or paired-chain scoring, or
  developability beyond humanness
- any HTTP API or hosted service

Sequence design has since arrived, and the rest changed shape rather than
arriving. OpenDNA still computes no structure, no pose and no
trajectory itself; what it has for those is an adapter that finds, identifies
and pins external programs, and three commands that use it:

- **`opendna fold`** predicts structures by driving an ESMFold or ColabFold
  that you installed. With neither installed it exits 3 naming what it looked
  for. It checks that the chain each engine returns is the sequence it was
  sent, and records which engine produced each structure. See
  [the CLI reference](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/crates/opendna-cli/README.md#folding-a-sequence).
- **`opendna dock`** docks a prepared ligand into a prepared receptor by
  driving an AutoDock Vina that you installed. It will not prepare the inputs —
  assigning AutoDock types and partial charges is left to Meeko and the ADFR
  suite — and it will not choose a search box, because the box decides which
  pocket is being asked about. Every pose is compared with the ligand that was
  sent, atom for atom, which is what catches the run that reports success and
  leaves nothing, or leaves a file from somewhere else. See
  [the CLI reference](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/crates/opendna-cli/README.md#docking-a-ligand).
- **`opendna md`** minimises a structure and runs molecular dynamics by
  driving an OpenMM that you installed. OpenMM is a library rather than a
  program, so the method — force field, integrator, timestep, constraints — is
  a Python script this binary carries, writes out beside the result and records
  by digest. It prepares nothing, has no default force field, and refuses a
  timestep the constraints do not support. What it produces is a trajectory and
  some energies, not a measurement of stability or affinity. See
  [the CLI reference](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/crates/opendna-cli/README.md#running-dynamics).
- **`opendna engines`** says which external programs are present, which
  version each reports, and pins them in an `engines.lock`. All four declared
  engines are now driven by a command.
- **`opendna design`** designs sequences for a backbone, running a port of
  `ProteinMPNN` in process rather than driving anything. What it does *not* do
  is say whether a design folds — see [Quick start](#quick-start).

The heads call a notebook through [Python bindings](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/bindings/python), which is
the only way OpenDNA is reachable from outside a terminal. There is still no
server. [The roadmap](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/docs/ROADMAP.md) says what is next and in what order.

## Datasets

Built by [datasets/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/datasets) from pinned upstream sources, every file
checksummed, with a licence review recorded per source — including the sources
**excluded** because their terms forbid redistribution.

| Dataset | Rows | Source |
|---|---:|---|
| stability | 389,068 | Tsuboyama et al. 2023 |
| solubility | 3,127 | eSOL, UniProtKB |
| disorder | 3,186 | DisProt 2025_12 |
| structures | 106,910 | CATH v4.4.0, wwPDB |

Splits are by 30% sequence-identity cluster, so no close homolog spans two
splits. Validation chooses the epoch; the test split is scored once,
afterwards; external benchmarks are never tuned against at all. The published
datasets and heads are listed in [models/README.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/models/README.md).

## Build

Rust 1.95 or newer. `unsafe` is forbidden across the workspace.

```bash
cargo test --workspace
cargo run --release -p opendna-cli -- models
```

The desktop application is a separate workspace:

```bash
cd app
rustup target add wasm32-unknown-unknown
cargo install trunk
cargo run -p xtask -- fetch-molstar
cd ui && trunk build --release && cd ..
cargo run -p opendna-desktop
```

GPU builds need a `cuda` feature and a toolkit candle supports; on Windows use
`scripts/cargo-cuda.ps1`, which loads nvcc and MSVC and documents the version
bounds and the PowerShell argument traps.

## Layout

| Directory | Workspace | Contents |
|---|---|---|
| [crates/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/crates) | root | core types, I/O, analysis, storage, ESM-2, the heads, the CLI |
| [app/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/app) | `app` | Tauri desktop shell, Leptos UI, IPC protocol |
| [datasets/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/datasets) | `datasets` | the dataset builder |
| [training/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/training) | `training` | embedding cache, training, model cards, benchmarks |
| [pipelines/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/pipelines) | — | Nextflow and Snakemake modules for running parts in parallel |
| [bindings/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/bindings/python) | — | Python package, for calling the heads from a notebook |
| [docs/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/docs) | — | the documentation site, including [VALIDATION.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/docs/VALIDATION.md) |
| [models/](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/models) | — | trained heads and their cards; weights are not committed |

Each workspace is built, linted with `clippy -D warnings`, and tested in CI.
[DEVELOPMENT.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/DEVELOPMENT.md) has the ground rules a change is held to.

## Licence

The code is **[AGPL-3.0-only](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE)**, which is what the `LICENSE` file and
every workspace's metadata say. Use it, change it, run it on your own
sequences: that costs nothing and is the point. What the Affero licence asks is
that if you *distribute* it, or let others use it *over a network*, or combine
it with code you want to keep closed, the source goes with it under the same
terms. Running it internally on your own data triggers none of that.

A separate commercial licence, which removes those conditions, is available for
anyone the Affero terms do not suit — see **[COMMERCIAL.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/COMMERCIAL.md)**.
Asking which side of the line you are on is free, and the answer is often "you
are fine under the AGPL".

Releases up to `v0.6.0-rc1` were Apache-2.0, and that grant cannot be
withdrawn from the code as it then stood: anyone may fork the last Apache-2.0
commit and continue under those terms. Its text is kept at
[LICENSE-APACHE](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE-APACHE). An even earlier README claimed "Apache 2.0 +
Commons Clause", a grant that appeared nowhere in the repository; it was
removed rather than acted on.

**The model weights are licensed separately from the code**, because they are
a different kind of thing. Disorder, stability and burial are under the
[OpenDNA Community Model Licence 1.0](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE-MODELS.md): research, evaluation
and internal use are free and need no permission, while shipping them to a
third party in a product or serving predictions from them over a network needs
an agreement. That is not an open-source licence, it restricts a field of use,
and this file is not going to call it one. Their CC BY and CC0 training data
placed no condition on the choice — it is a commercial decision, and the cards
say that rather than implying the data forced it.

The solubility head is **CC BY-SA 2.1 JP**, following eSOL, and that one is
not a choice: whether weights are a derivative work of their training data is
unsettled, and a share-alike condition is not something to assume away in our
own favour. No payment changes it. If you are embedding OpenDNA commercially,
that head is the one to take to counsel. Each model card states its own licence
and the reasoning.
