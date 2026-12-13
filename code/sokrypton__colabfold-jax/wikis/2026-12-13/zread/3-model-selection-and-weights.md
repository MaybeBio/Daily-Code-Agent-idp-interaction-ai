
![colabfold-jax header](https://github.com/sokrypton/colabfold-jax/blob/main/docs/header.jpg?raw=true)

# Model Selection & Weights

This page answers the two questions every new user of `alphafold3-colabfold` faces before their first run: **which model do I pick**, and **where do its weights come from**? The fork ships 19 runnable models — 17 ported onto AlphaFold 3's shared network graph plus two genuine AlphaFold 2 models — and a single `--model` flag on `run_alphafold.py` selects between them. We will walk through the flag, the full model catalog with its licensing picture, the mechanics of how weights land on your disk (mostly automatically), and the precision formats you can fetch them in. Deep internals are deferred to dedicated pages; this page stays at the "get a run going" level.

Sources: [README.md](/README.md#L34-L50), [run_alphafold.py](/run_alphafold.py#L541-L559)

## One Flag, Nineteen Models

Every run starts with `--model`. The flag is defined as an `enum` built from two registries — `model_registry.MODEL_SPECS` (the AF3-graph models) and `model_registry.AF2_SPECS` (the AlphaFold 2 sibling network) — and it defaults to `alphafold3`. The name you pass does not just swap weights: it simultaneously selects the **forward branches**, the **config shapes** (channel widths, head counts, block depths), the **diffusion sampler constants**, and the **input featurisation conventions**. That is the fork's central design idea: the same input JSON drives all 19 models, and the model name resolves everything the shared graph needs to know.

Sources: [run_alphafold.py](/run_alphafold.py#L541-L559), [README.md](/README.md#L34-L50)

Under the hood, each name maps to a spec object with an `engine` attribute — `'af3'` for everything riding the AlphaFold 3 graph (a pair+single trunk feeding a diffusion sampler), `'af2'` for AlphaFold 2, which shares neither end of that graph and runs as a vendored sibling network under `alphafold3.af2`. The registry's own advice is explicit: check `model_registry.get(name).engine` rather than testing the name string, because a name test is what silently admits a new model to the wrong graph. The code even enforces this — a `ModelSpec` refuses to be constructed for a name absent from `model_config.MODELS`, and an `AF2Spec` likewise validates against `AF2_MODELS`.

```mermaid
flowchart LR
    A["--model NAME<br/>(run_alphafold.py)"] --> B{"model_registry.get(name)"}
    B -->|alias resolved| C["ALIASES<br/>(e.g. af3 → alphafold3)"]
    C --> D["MODEL_SPECS / AF2_SPECS"]
    D --> E{"spec.engine"}
    E -->|af3| F["AF3 shared graph<br/>forward branches + config shape<br/>+ sampler constants + featurisation"]
    E -->|af2| G["AF2 sibling network<br/>alphafold3.af2"]
    F --> H["weights_file + weights_prefix<br/>→ .bin.zst blob"]
    G --> I["params_model_*.npz<br/>read from --model_dir"]
    H --> J["run inference"]
    I --> J
```

Sources: [model_registry.py](/src/alphafold3/model/model_registry.py#L1139-L1176), [model_registry.py](/src/alphafold3/model/model_registry.py#L1298-L1335), [model_registry.py](/src/alphafold3/model/model_registry.py#L1482-L1489)

A friendly touch for beginners: **aliases**. Historical and abbreviated spellings like `af3`, `of3`, `if2`, `protenix`, `chai`, `bioemu`, and `rf3` all resolve to their canonical registry names, so a typo of habit will not stop your run.

Sources: [model_registry.py](/src/alphafold3/model/model_registry.py#L1437-L1456)

## The Model Catalog

The catalog is organized by **family**, because most families share a converter, a weights folder, and near-identical architecture. Here is the complete picture with each model's weights licence — worth reading carefully, because the licence of the *weights* (not of this code) governs what you may do with your predictions.

Sources: [README.md](/README.md#L52-L145), [model_registry.py](/src/alphafold3/model/model_registry.py#L1372-L1434)

**AlphaFold 3 lineage** — the closest relatives of the original:

| `--model` | Model | Weights licence |
|---|---|---|
| `alphafold3` | AlphaFold 3 (Google DeepMind) | must be **requested from DeepMind** |
| `openfold3` | OpenFold3 preview-2 (AlQuraishi Lab) | Apache 2.0 |
| `openbind0` | OpenBind, OpenFold3 v0.5.0 | Apache 2.0 |
| `intellifold2` | IntelliFold-v2 (IntelligenAI) | Apache 2.0 |

Sources: [README.md](/README.md#L52-L60)

**Protenix family** — ByteDance's AF3-lineage ports plus a fork:

| `--model` | Model | Weights licence |
|---|---|---|
| `protenix2` | Protenix-v2 (ByteDance) | Apache 2.0 |
| `protenix1` | Protenix-v1 (ByteDance) | Apache 2.0 |
| `mol1` | Mol-1 (Molence Bio), a Protenix-v2 fork | Apache 2.0 |

Sources: [README.md](/README.md#L61-L82)

**Other AF3-architecture models**:

| `--model` | Model | Weights licence |
|---|---|---|
| `boltz2` | Boltz-2 | MIT |
| `opendde` | OpenDDE (Aureka Research) | Apache 2.0 |
| `rosettafold3` | RoseTTAFold3 (RosettaCommons) | BSD 3-Clause |
| `chai1` | chai-1 (Chai Discovery) | Apache 2.0 |
| `helixfold3` | HelixFold3 (Baidu PaddleHelix) | **non-commercial** (NC-SA) |

Sources: [README.md](/README.md#L84-L97)

**ESMFold2 family** — six variants that fold from a protein language model (ESM-C) instead of an MSA. Four condition on ESM-C 6B; the two `_lm` variants use 600M/300M towers and cost a fraction of the memory (0.5 GB and 0.3 GB against 5.5 GB). Note the strict variant-to-tower pairing: passing one variant another's tower reads correlation 0.026 against native, so the pairing is looked up from the registry, never guessed.

| `--model` | Difference | Weights licence |
|---|---|---|
| `esmfold2` | the flagship | MIT |
| `esmfold2_fast` | half the trunk | MIT |
| `esmfold2_1` | retrained confidence head (2026-12-03) | MIT |
| `esmfold2_1_fast` | fast + retrained head | MIT |
| `esmfold2_lm600m` | ESM-C 600M tower | MIT |
| `esmfold2_lm300m` | ESM-C 300M tower | MIT |

Sources: [README.md](/README.md#L99-L128)

**BioEmu2** — a Microsoft Research model with its own trunk and dual-stream denoiser, sharing only the sampler and output writer with everything else. It has no confidence head (confidence fields are written as NaN) and exposes its own steering flags (`--bioemu2_mode`, `--bioemu2_sampler`, and friends).

| `--model` | Model | Weights licence |
|---|---|---|
| `bioemu2` | BioEmu2 preview (Microsoft Research) | MIT |

Sources: [README.md](/README.md#L130-L145)

**AlphaFold 2** — DeepMind's own parameters, on a genuinely different network:

| `--model` | Model | Weights licence |
|---|---|---|
| `af2_ptm` | AlphaFold 2 monomer pTM | CC BY 4.0 |
| `af2_multimer` | AlphaFold 2 multimer v3 | CC BY 4.0 |

Sources: [README.md](/README.md#L177-L200), [model_registry.py](/src/alphafold3/model/model_registry.py#L1361-L1370)

> [!TIP]
> Beginners often reach for `af2_multimer` expecting AF3-quality complexes. AlphaFold 2 here is **protein-only** — an input carrying a ligand, a nucleotide or an inter-chain bond raises an error rather than silently folding the protein subset. For anything with ligands or nucleic acids, stay on an AF3-graph model.

Sources: [README.md](/README.md#L177-L194)

## How Weights Reach Your Machine

The weight story differs sharply between the one model you must fetch yourself and the eighteen the tooling fetches for you. AlphaFold 3's parameters are the exception everywhere: you download `af3.bin.zst` from Google's storage bucket yourself, place it in `--model_dir` (defaulting to `$HOME/models`), and the flag `--download_weights` explicitly *never* applies to it — the terms require you to receive the parameters directly from Google.

Sources: [README.md](/README.md#L27-L32), [run_alphafold.py](/run_alphafold.py#L119-L132), [converters/README.md](/converters/README.md#L72-L73)

Every ported model, by contrast, is fetched **on first use**. When `--model_dir` does not contain the weights (or is left at its default, a per-model cache directory), the runner pulls the published conversion from the Hugging Face repository `sokrypton/af3-any-model` and expands it. This works because conversion is deliberately *offline*: the `converters/` package at the repo root is the only place that imports PyTorch, downloads original checkpoints, and writes the compressed Haiku parameter blobs (`<model>.bin.zst`) that get published. A normal inference run never needs torch, never sees a 2 GB vendor checkpoint, and never converts anything.

Sources: [converters/README.md](/converters/README.md#L1-L29), [model_registry.py](/src/alphafold3/model/model_registry.py#L1094-L1098)

The published repository is organised into **one folder per family** (the `WEIGHTS_FOLDERS` mapping: `protenix`, `esmfold2`, `openfold3`, `mol1`, and `lm` for the language-model towers), so the repo does not degenerate into a flat pile of blobs. AlphaFold 2's `params_model_*.npz` files follow yet another path: they are read directly from `--model_dir` (directly or under a `params/` subdirectory), and if the directory holds none, they are downloaded there from DeepMind's own release — nothing is converted or republished.

```mermaid
flowchart TD
    S["run starts with --model NAME"] --> Q{"--model_dir contains<br/>the weights?"}
    Q -->|yes| L["load local blob"]
    Q -->|no| R{"--download_weights?<br/>(default: true)"}
    R -->|"model = alphafold3"| X["ERROR path:<br/>AF3 must be requested from DeepMind<br/>and placed in --model_dir yourself"]
    R -->|"any ported model"| F["fetch from HF:<br/>sokrypton/af3-any-model<br/>&lt;family folder&gt;/&lt;model&gt;.bin.zst"]
    R -->|"af2_ptm / af2_multimer"| A["download params_model_*.npz<br/>from DeepMind's release into --model_dir"]
    F --> L
    A --> L
    L --> M["dequantise on load<br/>(--weights_precision)"]
    M --> N["run inference"]
```

Sources: [run_alphafold.py](/run_alphafold.py#L119-L132), [model_registry.py](/src/alphafold3/model/model_registry.py#L1094-L1114), [README.md](/README.md#L177-L189)

Two companion artifacts follow the same first-use pattern. For `chai1` and the ESMFold2 family, the protein **language model tower** (ESM2 3B or ESM-C 6B) is required — the flag `--use_esm_embeddings` is on by default for these two, because without its tower chai-1 folds a natural protein to 5.70 Å where it reaches 0.642 Å with it. The tower runs in-process and downloads on first use (2.5 GB for ESM2, 5.5 GB for ESM-C 6B); which tower a variant needs is read from the model itself, not chosen by you. BioEmu2's steering modes similarly fetch bond-geometry tables and Boltz-1 CCD molecules on first use.

Sources: [run_alphafold.py](/run_alphafold.py#L561-L575), [README.md](/README.md#L99-L119), [README.md](/README.md#L156-L162)

> [!TIP]
> ESMFold2 variants are step-matched to their ESM-C snapshots. If you switch variants between runs, do not carry a cached tower assumption across them — the registry pairing (`ESMFOLD2_VARIANTS[name]['esmc']`) is the source of truth, and mismatching reads essentially random structure correlation.

Sources: [README.md](/README.md#L116-L120)

## Weight Precision: fp32, fp16, int8

Converted blobs are published in three precisions, selected with `--weights_precision`. The default is **int8** — the same weights stored roughly five times smaller (12.4 GB of models becomes 2.6 GB) and expanded back on load, which is what makes the catalog practical on a metered or slow connection such as Colab. The cost is measured rather than assumed: on rosettafold3, int8 lands within sampling noise on protein, ligand and RNA targets, and every published int8 blob is gated by a roundtrip check before release. Precision is ignored when `--model_dir` already points at weights you have.

| Precision | Published filename | What it is |
|---|---|---|
| `fp32` (default filename) | `<model>.bin.zst` | the exact bytes the converters wrote |
| `fp16` | `<model>.fp16.bin.zst` | float16 storage; out-of-range arrays stay float32 |
| `int8` **(fetch default)** | `<model>.int8.bin.zst` | int8 with per-channel scales for large float matrices |

Sources: [run_alphafold.py](/run_alphafold.py#L642-L652), [model_registry.py](/src/alphafold3/model/model_registry.py#L1184-L1206), [converters/README.md](/converters/README.md#L114-L137)

For reference, the `ModelSpec` exposes `PRECISIONS = ('fp32', 'fp16', 'int8')` and computes the published path as `<family-folder>/<model>.<precision>.bin.zst`, so what you pass to `--weights_precision` maps deterministically onto a file in the Hugging Face repo. The quantisation math and its measured costs are covered in depth on [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage).

Sources: [model_registry.py](/src/alphafold3/model/model_registry.py#L1184-L1206)

## Licensing: What the Weights Allow

Each model's spec carries a `weights_licence` and a `weights_source`, and this is not decoration: every completed run writes an **OUTPUT_TERMS_OF_USE** file beside its predictions, stating which licence governs the outputs. For ported models the text is explicit that the AlphaFold 3 Output Terms *do not apply* — what applies is the weights' own licence. Three cases deserve beginner attention:

- **`alphafold3`**: parameters may only be used if received directly from Google, under DeepMind's terms of use. The registry deliberately keeps `weights_repo=None` for it — it is not redistributed here.
- **`helixfold3`**: the only non-commercial entry. Code and weights carry Attribution-NonCommercial-ShareAlike terms that also forbid incorporation into unauthorised automated screening or design workflows.
- **Unestablished licences**: if a spec's licence field is unset, the generated terms file says so honestly and points at the source rather than guessing — an assurance the authors cannot give is not given.

Sources: [model_registry.py](/src/alphafold3/model/model_registry.py#L1177-L1182), [model_registry.py](/src/alphafold3/model/model_registry.py#L1208-L1237), [README.md](/README.md#L27-L32), [README.md](/README.md#L92-L97)

## Choosing a Model: A Quick Decision Guide

| You want… | Start with | Why |
|---|---|---|
| The reference AF3 behaviour | `alphafold3` | the original, but weights need a DeepMind request |
| An open-licence AF3 substitute, zero setup | `protenix2` or `boltz2` | Apache 2.0 / MIT, fetched automatically in int8 |
| Complexes with ligands, nucleic acids, modifications | any AF3-graph model (e.g. `openfold3`, `protenix2`) | shared graph handles the full input JSON |
| Folding with no MSA at all | `esmfold2` | conditions on an ESM-C language model instead |
| Cheapest GPU footprint | `esmfold2_lm600m` / `esmfold2_lm300m` | 0.5 GB / 0.3 GB tower vs 5.5 GB |
| Ensemble / dynamics sampling | `bioemu2` | equilibrium ensemble mode + steered samplers |
| Classic AF2 monomer or multimer | `af2_ptm` / `af2_multimer` | DeepMind's own params, CC BY 4.0, protein-only |

Sources: [README.md](/README.md#L52-L145), [README.md](/README.md#L177-L200)

Recycles default sensibly per model too: the registry records each family's own trunk pass count (Protenix recycles 10, Mol-1 recycles 20, chai-1 recycles 3, stock AF3 stays at 11 passes), so you rarely need to tune `--num_recycles` to match a vendor CLI.

Sources: [model_registry.py](/src/alphafold3/model/model_registry.py#L1117-L1136), [run_alphafold.py](/run_alphafold.py#L471-L476)

## Where to Go Next

- Before running anything, skim [Quick Start](2-quick-start) for the environment setup, then learn what feeds the model in [Input JSON Format](4-input-json-format).
- To understand what a run produces and how to read pLDDT/PAE, continue to [Output & Confidence Scores](5-output-and-confidence-scores).
- When you are ready for the machinery behind this page: [Architecture Overview](6-architecture-overview) explains the shared graph, [Model Registry & Per-Model Config](7-model-registry-and-per-model-config) dissects the registry internals summarised here, [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) covers how vendor checkpoints become the blobs you just downloaded, and [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage) details the precision formats.
- Model-specific deep dives live at [ESM Language Model Towers in JAX](18-esm-language-model-towers-in-jax) and [BioEmu2 Trunk & Steering Modes](19-bioemu2-trunk-and-steering-modes); the MSA side of the input pipeline is at [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server).
