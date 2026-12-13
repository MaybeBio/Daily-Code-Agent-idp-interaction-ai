
![header](https://github.com/sokrypton/colabfold-jax/blob/main/docs/header.jpg?raw=true)

# Overview

This page orients you in **colabfold-jax** — a fork of DeepMind's AlphaFold 3 inference pipeline that has been extended to run **nineteen biomolecular structure-prediction models** in [JAX](https://jax.readthedocs.io), all behind a single command-line entry point and a single input format. It covers what the project is, how its two engines are organised, how a prediction flows from JSON to coordinates, and where each responsibility lives in the tree. For installation steps and deeper architecture detail, follow the reading path at the end.

## What This Repository Is

At its foundation this is the AlphaFold 3 (AF3) inference package — the code that takes a described biomolecular complex (proteins, DNA, RNA, ligands, modifications) and produces predicted 3D coordinates plus confidence scores. The fork, published on PyPI as `alphafold3-colabfold`, keeps that foundation and adds a weight-conversion and registry layer so that one shared codebase can also run third-party AF3-family models (OpenFold3, Boltz-2, Protenix, chai-1, and others), two AlphaFold 2 checkpoints, and BioEmu2. AlphaFold 3's own model parameters remain governed by DeepMind's terms and must be requested directly from Google.

Sources: [README.md](/README.md#L1-L32), [pyproject.toml](/pyproject.toml#L11-L26), [run_alphafold.py](/run_alphafold.py#L20-L29)

The project is the engine behind ColabFold's next-generation notebook — the Colab notebook installs this package from PyPI — but everything here also runs locally from the command line or via Docker. The runtime stack is deliberately small: JAX 0.10.2, Haiku (DeepMind's neural-network library), NumPy, RDKit, and the `tokamax` kernel library, with `zstandard` used to compress weight files.

Sources: [README.md](/README.md#L445-L450), [pyproject.toml](/pyproject.toml#L38-L47)

## The Big Idea: One Input, One Flag, Nineteen Models

Every model in this fork consumes the **same input JSON** and is selected with one flag, `--model`. That flag decides which forward branches execute, which config shapes (channel widths, attention head counts) are used, which diffusion-sampler constants apply, and which converted weight file loads. The mapping from name to settings lives in the **model registry**, `src/alphafold3/model/model_registry.py`, which carries everything a model needs beyond the shared graph itself.

Sources: [README.md](/README.md#L34-L50), [model_registry.py](/src/alphafold3/model/model_registry.py#L11-L21)

Under the hood there are **two engines**. Seventeen of the models ride the shared AlphaFold 3 graph — a *pair+single trunk* (attention layers that reason about how every token pair relates) feeding a *diffusion sampler* (a denoising loop that turns random noise into coordinates). BioEmu2 is the partial exception: it has its own trunk and denoiser but shares the sampler and output path. AlphaFold 2 shares neither end — it uses MSA row/column attention and an IPA structure head — so it runs as a sibling network under `alphafold3.af2`, reached through the same CLI and the same output writer. Code should check `model_registry.get(name).engine` (which returns `af3` or `af2`) rather than testing names.

> [!TIP]
> BioEmu2 has no confidence head, so its output confidence fields are written as NaN — a missing pLDDT there is expected behaviour, not a bug.

Sources: [README.md](/README.md#L34-L50), [README.md](/README.md#L130-L145)

## Architecture at a Glance

The diagram below shows the full path of a prediction. Read it left to right: a fold input JSON is featurised by a CPU-only data pipeline (genetic and template search), the registry decides which engine runs, weights are loaded (dequantised if stored compressed), and the sampler's output is written as structures and confidence data.

```mermaid
flowchart TD
    A["Input JSON<br/>(one format for all models)"] --> B["Data pipeline (CPU only)<br/>MSA search · template search<br/>src/alphafold3/data"]
    B --> C["Featurisation<br/>src/alphafold3/model/features"]
    C --> D{"model registry<br/>--model decides"}
    D -->|"engine = af3"| E["AF3 shared graph<br/>pair+single trunk → diffusion sampler"]
    D -->|"engine = af2"| F["AF2 sibling network<br/>alphafold3.af2"]
    D -->|"bioemu2"| G["BioEmu2 trunk + dual-stream denoiser<br/>(own network, shared sampler)"]
    W["Converted weights<br/>auto-downloaded, cached<br/>int8 / fp16 / fp32 storage"] --> E
    W --> F
    W --> G
    E --> H["Output<br/>mmCIF structures · pLDDT / PAE · physicality report (BioEmu2)"]
    F --> H
    G --> H
```

Two things in this diagram deserve beginner-level unpacking. The **MSA (multiple sequence alignment)** is a set of evolutionarily related sequences; most models treat it as evidence about which residue positions are structurally constrained. The **diffusion sampler** runs the trunk's outputs through dozens of denoising steps whose schedule constants (noise scale, step scale, sigma grid) are *per model family* — the registry stores each family's verified values so a port never silently anneals on the wrong schedule.

Sources: [README.md](/README.md#L488-L497), [model_registry.py](/src/alphafold3/model/model_registry.py#L451-L508)

## The Model Families

The nineteen models group into six families, each with a distinct relationship to the shared graph:

| Family | `--model` values | Engine | Weights licence |
|---|---|---|---|
| AlphaFold 3 lineage | `alphafold3`, `openfold3`, `openbind0`, `intellifold2` | af3 | DeepMind terms / Apache 2.0 |
| Protenix family | `protenix2`, `protenix1`, `mol1` | af3 | Apache 2.0 |
| Other AF3-architecture | `boltz2`, `opendde`, `rosettafold3`, `chai1`, `helixfold3` | af3 | MIT / Apache 2.0 / BSD / non-commercial (HelixFold3) |
| ESMFold2 family | `esmfold2`, `esmfold2_fast`, `esmfold2_1`, `esmfold2_1_fast`, `esmfold2_lm600m`, `esmfold2_lm300m` | af3 | MIT |
| BioEmu2 | `bioemu2` | own trunk + denoiser | MIT |
| AlphaFold 2 | `af2_ptm`, `af2_multimer` | af2 | CC BY 4.0 |

Sources: [README.md](/README.md#L52-L146), [README.md](/README.md#L177-L182)

Three family-specific facts matter to a newcomer. First, the **ESMFold2 variants fold from a protein language model (ESM-C) instead of an MSA** — the language-model tower is converted and run in JAX inside this repo, and each variant is trained against a *specific* tower snapshot, so pairing the wrong tower with a variant is silently wrong; the correct pairing is read from the registry, not chosen on the command line. Second, **BioEmu2 is more than a structure predictor**: it supports equilibrium ensemble sampling, trajectory propagation, and steering modes selected with dedicated `--bioemu2_*` flags. Third, **AlphaFold 2 is protein-only** — an input carrying a ligand, nucleotide, or inter-chain bond raises an error rather than silently folding a subset.

Sources: [README.md](/README.md#L99-L128), [README.md](/README.md#L147-L176), [README.md](/README.md#L177-L206)

## How a Prediction Flows

The single entry point is `run_alphafold.py`. A minimal run needs three arguments — which model, which input JSON, where to write output:

```bash
python run_alphafold.py \
  --model=openfold3 \
  --json_path=fold_input.json \
  --output_dir=./output/
```

Internally the script splits into two independently runnable stages, controlled by two fundamental flags: `--run_data_pipeline` (CPU-only, time-consuming genetic and template search — can run on a separate machine) and `--run_inference` (the GPU-required forward pass). Everything else — seeds, sample counts, recycling, precision, model-specific modes — is flag-driven and discoverable via `python run_alphafold.py --help`.

| Flag | What it does |
|---|---|
| `--model` | Selects the model; decides branches, config shapes, sampler constants |
| `--json_path` | Path to the fold-input JSON (same format for every model) |
| `--output_dir` | Where structures and confidence files are written |
| `--model_dir` | Local weights directory; skips the automatic download |
| `--weights_precision` | Which stored form to fetch — `int8` (default), `fp16`, or `fp32` |
| `--run_data_pipeline` / `--run_inference` | Run each stage independently (both default true) |
| `--cyclic=A,B` | Wraps relative-position encoding so chosen chains have no terminus |
| `--use_esm_embeddings` / `--nouse_esm_embeddings` | Language-model conditioning for chai-1 and ESMFold2 only |

Sources: [README.md](/README.md#L445-L497), [README.md](/README.md#L389-L396), [README.md](/README.md#L363-L384)

Input files are plain JSON; the repository ships a dozen ready-to-run examples — protein dimers, protein–DNA, protein–ligand with SMILES strings, modified residues, glycosylated and methylated cases — under `examples/`. Formats, special inputs like crosslinks, and output/confidence fields each get dedicated pages in this documentation set.

Sources: [README.md](/README.md#L398-L435), [README.md](/README.md#L452-L470)

## The Weight System

Weight handling is the fork's central engineering contribution, and it is split cleanly by lifecycle. **At runtime**, the first use of a model downloads its already-converted weights from the `sokrypton/af3-any-model` Hugging Face repository and caches them under `~/.cache/alphafold3/weights/<model>/` (or `$AF3_WEIGHTS_DIR`); every later run is offline. The one exception is `--model alphafold3`, whose weights DeepMind does not allow redistribution of, so you must point `--model_dir` at your own copy.

> [!TIP]
> The default download precision is **int8** — a *storage* format, not a compute one. Tensors are expanded back to float at load time, so inference behaviour is unchanged; the accuracy cost was measured, not assumed, and is documented per model in the parity notes.

Sources: [README.md](/README.md#L237-L265)

**Offline**, the `converters/` package turns each vendor's published PyTorch checkpoint into a compressed Haiku parameter blob (`<model>.bin.zst`). Conversion is a deliberate outsider: it lives at the repo root, outside `src/alphafold3`, imports PyTorch, and never runs during a prediction — a served model never touches torch or downloads a 2 GB checkpoint. A companion tool, `converters/quantise.py`, rewrites an existing blob as fp16, bf16, or int8 (per-channel, per-row-block scales for large float matrices); storage sizes drop roughly four-fold, e.g. chai-1 goes 1.20 GB → 0.31 GB at int8.

| Storage scheme | Description |
|---|---|
| `fp32` | Exact bytes the converters wrote |
| `fp16` | Half precision; out-of-range arrays stay float32 |
| `bf16` | Bfloat16 stored as uint16 bit patterns |
| `int8` (default) | Per-channel, per-row-block scales for large float matrices; float16 elsewhere |

Sources: [converters/README.md](/converters/README.md#L1-L29), [converters/README.md](/converters/README.md#L114-L137), [README.md](/README.md#L272-L292)

## Why the Outputs Can Be Trusted: Parity

Each ported model is checked against **its own vendor's stock code** — both sides run their shipped entry points on the same input with the same random draws — across up to 23 input types. Final-coordinate agreement is tight throughout: boltz2 0.025 Å, chai1 0.001 Å, esmfold2 exact, bioemu2 0.000 Å, openfold3 0.000 Å. The method, per-model results, and the input types each vendor cannot take are catalogued in the parity documentation.

| `--model` | Stock reference | Input types passed | Final coordinates vs vendor |
|---|---|---|---|
| `boltz2` | boltz 2.2.1 | 23/23 + cyclic | 0.025 Å |
| `chai1` | chai_lab 0.6.1 | 20/20 | 0.001 Å |
| `esmfold2` | esm 3.4.1 | 23/23 | exact |
| `openfold3` | OpenFold3 0.4.5 | 21/21 | 0.000 Å |
| `bioemu2` | BioEmu2 (7846769) | 20/20 | 0.000 Å |

Sources: [README.md](/README.md#L208-L235)

## Where Everything Lives

The tree below is the mental map to keep. Note the deliberate boundary: everything importable at runtime sits under `src/alphafold3`, while `converters/` and `dev/` are offline tooling.

```text
colabfold-jax/
├── run_alphafold.py          ← the CLI: pipeline + inference + output
├── converters/               ← offline: checkpoint → weight blob (+ quantise)
├── dev/                      ← offline: benchmarks, audits, publishing
├── docker/                   ← containerised runs
├── examples/                 ← ready-to-run input JSONs
├── docs/                     ← installation, input/output formats, benchmarks
└── src/alphafold3/
    ├── common/               ← folding_input, crosslinks, shared config
    ├── constants/            ← chemical tables (CCD, residues, atoms)
    ├── data/                 ← CPU pipeline: MSA search, templates, featurisation
    ├── model/                ← the network: registry, config, network/, params
    ├── structure/            ← mmCIF parsing/writing, bonds, assemblies
    └── af2/                  ← the AlphaFold 2 sibling network
```

Sources: [converters/README.md](/converters/README.md#L1-L11), [model_registry.py](/src/alphafold3/model/model_registry.py#L11-L21)

Within `src/alphafold3/model/`, three modules do most of the coordination: `model_registry.py` (per-model settings: config widening, sampler constants, template policies, ESM tower pairings), `params.py` (weight loading and dequantisation), and `network/` (the layer implementations, including BioEmu2's own trunk). The `data/` package mirrors DeepMind's original pipeline — MSA search against public databases, template search, and featurisation into the model's token layout.

Sources: [model_registry.py](/src/alphafold3/model/model_registry.py#L11-L21), [model_registry.py](/src/alphafold3/model/model_registry.py#L419-L448)

## Your Reading Path

This overview gave you the map; the catalog takes you down each road in dependency order. A recommended progression for a new developer:

1. **[Quick Start](2-quick-start)** — install the package and run your first prediction end to end.
2. **[Model Selection & Weights](3-model-selection-and-weights)** — how `--model` maps to weights, precisions, and licences.
3. **[Input JSON Format](4-input-json-format)** — writing fold inputs: chains, ligands, seeds, modifications.
4. **[Output & Confidence Scores](5-output-and-confidence-scores)** — reading mmCIF outputs, pLDDT, PAE, and ranking scores.
5. **[Architecture Overview](6-architecture-overview)** — the shared AF3 graph in depth.
6. Then specialised deep dives as needed: the **[AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network)**, **[ESM Language Model Towers in JAX](18-esm-language-model-towers-in-jax)**, **[BioEmu2 Trunk & Steering Modes](19-bioemu2-trunk-and-steering-modes)**, the converter pipeline (**[Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping)**, **[Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage)**), and **[Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code)**.

If you plan to contribute a new model port, the path branches after step 5 toward the porting and converter pages; if you are integrating predictions into a workflow, steps 2–4 are sufficient on their own.
