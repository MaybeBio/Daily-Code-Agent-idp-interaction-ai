
![colabfold-jax header](https://github.com/sokrypton/colabfold-jax/blob/main/docs/header.jpg?raw=true)

# Architecture Overview

This page maps the system-level architecture of `colabfold-jax`: how one JAX/haiku inference engine came to host 19 published models, how the codebase separates the runtime you call from the offline tooling that ported each checkpoint, and where every major subsystem lives. It is the structural frame for the Deep Dive section — the pages that follow descend into specific layers of exactly this picture. We assume you have read [Overview](1-overview) and run [Quick Start](2-quick-start).

The central design fact: this is a fork of DeepMind's AlphaFold 3 that runs **19 models** — 17 on AlphaFold 3's shared graph (`model_config.MODELS`) plus two AlphaFold 2 models. A single `--model` flag decides which forward branches, config shapes, sampler constants, and input conventions are used, and the same input JSON drives all of them. Adding a model is therefore not "writing a network" — it is a weight remap plus a branch inside an existing graph.

Sources: [README.md](README.md#L34-L50), [model_config.py](src/alphafold3/model/model_config.py#L31-L46)

## The System at a Glance

The repository has two strictly separated lanes. The **runtime lane** (`run_alphafold.py` + `src/alphafold3/`) takes an input JSON, builds features, runs the network, and writes outputs — it never imports torch and never sees a vendor checkpoint. The **offline lane** (`converters/`) reads vendor checkpoints once per release, remaps them into haiku parameter blobs (`<model>.bin.zst`), and publishes those blobs; the runtime then just downloads the finished artifact. This firewall is the codebase's most important invariant, and it is enforced structurally rather than by convention.

```mermaid
flowchart LR
    subgraph OFFLINE["Offline lane: converters/ (once per release)"]
        CKPT["Vendor checkpoint<br/>PyTorch / PaddlePaddle"] --> CONV["converters.convert CLI<br/>per-model mapper"] --> BLOB["haiku param blob<br/>model.bin.zst"] --> HF["Published on<br/>Hugging Face"]
    end

    subgraph RUNTIME["Runtime lane: run_alphafold.py"]
        JSON["Input JSON"] --> DP["data pipeline<br/>MSA + template search"] --> FEAT["Featurisation<br/>model/pipeline"] --> MODEL["model.Model<br/>staged forward pass"] --> OUT["post-processing<br/>+ output writer"]
        HF -->|"first run download"| LOAD["weights.py fetch<br/>params.py blob reader"] --> MODEL
    end
```

Read the diagram left to right within each box: the offline lane's product (a blob) becomes the runtime lane's input, and the only coupling between the two lanes is the blob filename convention. Everything else — config shaping, forward branches, sampler constants — is expressed inside the runtime registry, which we cover below.

Sources: [convert.py](converters/convert.py#L1-L13), [weights.py](src/alphafold3/model/weights.py#L6-L16), [model_registry.py](src/alphafold3/model/model_registry.py#L19-L21)

## Two Engines, One Entry Point

The fork's README is explicit about the engine split: everything except AlphaFold 2 rides the **shared AlphaFold 3 graph** — a pair+single trunk feeding a diffusion sampler — so adding a model is a weight remap plus a branch. BioEmu2 is the partial exception, sharing only the sampler and the output path while carrying its own PairMixer trunk and dual-stream denoiser. AlphaFold 2 shares neither end (its MSA row/column attention trunk and IPA-over-backbone-frames head) and runs as a **sibling network** under `alphafold3.af2`, reached through the same CLI and the same output writer.

The dispatch rule is one attribute lookup: check `model_registry.get(name).engine` (`'af3'` or `'af2'`) rather than testing the model name in string conditionals. This is the recommended contract for any code that needs to special-case behavior, and it keeps the two engines symmetric from the caller's perspective — both accept the same input JSON and both produce the same output artifacts.

| Dimension | `af3` engine (17 models) | `af2` engine (2 models) |
|---|---|---|
| Code location | `src/alphafold3/model/` | `src/alphafold3/af2/` (runner, model, features, output) |
| Trunk | Pair + single representation, Pairformer/Evoformer stack | MSA row/column attention Evoformer |
| Output head | Diffusion sampler (EDM) | IPA over backbone frames |
| Shared with siblings | Sampler + output path (BioEmu2 partial) | Neither end shared |
| Input / output contract | Same input JSON, same output writer | Same input JSON, same output writer |

Sources: [README.md](README.md#L42-L49), [model.py](src/alphafold3/model/model.py#L41-L51), [staged.py](src/alphafold3/model/staged.py#L18-L20)

## The Model Registry Pattern

`src/alphafold3/model/model_registry.py` is the per-model settings table — the module that carries "everything else that name implies": the config-shape divergences (each family widened its own channels, head counts, and bin counts), the trained Fourier noise embedding, the EDM sampler constants, and where the converted weights live. Its docstring states the hygiene rule outright: *runtime only — conversion is offline tooling in `converters/`; nothing here imports torch or knows what a checkpoint looks like*.

Config shaping itself is a small, principled pattern. IntelliFold-v2's "full fat" preset is four `(scope, attribute)` channel pairs resolved against the stock AF3 config, plus a uniform head-count widening implemented by *walking the config tree and patching the two attention config types* (`GridSelfAttention`, `MSAAttention`) — so there is no per-path list to drift out of sync. OpenDDE, whose head counts are non-uniform, instead sets explicit dotted config paths. Both variants raise loudly if a config path goes missing, so a config-layout drift is caught rather than silently loading zeros.

```mermaid
flowchart TD
    N["model name e.g. intellifold2"] --> R["model_registry.get name"]
    R --> C["Config shaping<br/>channels, heads, bins"]
    R --> S["Sampler constants<br/>noise embedding, EDM schedule"]
    R --> W["Weights location<br/>published blob path"]
    R --> E["engine: af3 or af2"]
    C --> M["model.Model config"]
    S --> M
    W --> L["params.py loader"]
    E --> M
```

| Divergence type | Mechanism | Example |
|---|---|---|
| Channel widths | `(dotted path, value)` tuples patched into the config | IntelliFold-v2 `pair_channel 512`, `msa_channel 256` |
| Attention head counts | Config-tree walk over `GridSelfAttention` / `MSAAttention` types | `FULL_FAT_NUM_HEAD = 8` |
| Non-uniform heads/bins | Explicit dotted config paths | OpenDDE trunk tri-att 12, distogram bins 96 |
| Trunk topology | Forward branch keyed on `global_config.model` | ESMFold2 pair-only trunk; Mol-1 split 8+40 blocks |

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L11-L21), [model_registry.py](src/alphafold3/model/model_registry.py#L34-L59), [model_registry.py](src/alphafold3/model/model_registry.py#L96-L116)

## The Forward Pass as Stages

The `Model.forward` in `src/alphafold3/model/model.py` is parameterized by a `stage` string, which is the key to understanding both the fused prediction path and the interactive/design path. The stages are `'embed'` (input embedder, seeds the recycle carry), `'trunk'` (ONE recycle pass: the pairformer stack plus the distogram head, returning embeddings and contact probabilities), `'diff_cond'` (diffusion conditioning), `'denoise'` (one sampler step applied to caller-supplied coordinates), and `'heads'`/`'score'` (confidence heads over sampled coordinates). Each stage is its own traced function; the recycle carry is a device pytree that never round-trips to host.

The fused path drives these stages together: embeddings are initialized with zeros plus per-model extras (chai-1 seeds `pair_init` and an iteration flag into the carry; ESMFold2 adds a `pair_pre_coda` entry for its recurrence; Protenix ports add a per-pass RNG counter), then `hk.fori_loop` runs the recycle count. Two measured engineering decisions matter here: the recycle trip count can be passed in as a traced argument so one executable serves every recycle setting (a static count bakes into HLO and fragments the compile cache — 10/5/3/1 cached, with the 4-recycle run alone paying 31 s), and the design path can set `recycle_last_only` to `stop_gradient` all but the final pass, because AF3's recycle loop has no stop-gradient and backprop through every pass would poison the sequence gradient.

```mermaid
flowchart TD
    B["feat_batch.Batch"] --> E["stage embed<br/>seed the recycle carry"]
    E --> T["stage trunk<br/>ONE pass: pairformer + distogram"]
    T -->|"fori_loop, num_recycles"| T
    T --> DC["stage diff_cond<br/>diffusion conditioning"]
    DC --> DN["stage denoise<br/>EDM step on caller state"]
    DN --> H["stage heads / score<br/>confidence head + distogram"]
    H --> R["ModelResult then InferenceResult"]
```

`model/staged.py` packages this as `staged_fold`, driven from Python with callbacks. Three things it buys that the fused graph cannot: **frames** (every recycle's contact map and every denoise step's coordinates as they are produced, rather than a post-hoc replay), **steering** (an `on_step` callback whose returned positions are denoised by the next step — a restraint or symmetry average in a few lines, no recompile), and **pieces** (run the trunk alone for design objectives, or differentiate a single pass, which a `fori_loop` with a dynamic bound cannot do). The cost is ~+4% warm on a T4.

> [!TIP]
> The staged path is *not* bit-identical to the fused path: each stage is its own `apply`, so haiku's RNG stream restarts per call instead of advancing through one stream. Fused-vs-staged across the same seed reads pTM 0.62–0.68 and 0.47–1.35 Å pairwise — the same distribution, a different draw. Parity gates must therefore compare within a mode, never across modes.

Sources: [model.py](src/alphafold3/model/model.py#L1163-L1211), [model.py](src/alphafold3/model/model.py#L1213-L1284), [staged.py](src/alphafold3/model/staged.py#L1-L31), [staged.py](src/alphafold3/model/staged.py#L56-L78)

## The Per-Model Branch Points

Divergences that cannot be expressed as config numbers become forward branches keyed on `self.global_config.model`, and the code keeps them surgical — usually a few lines inside an otherwise-stock method. The patterns worth knowing at architecture level:

| Branch point | Model | What the branch does |
|---|---|---|
| Recycle carry seed | `chai1` | Conditions diffusion on `z_init`; seeds carry with initial reprs, flagged for the first pass |
| Trunk shape | `esmfold2` | Pair-only trunk with an SSM-style recurrence (`pair_pre_coda` carry) |
| Trunk split | `mol1` | 8 PairMixer blocks (no triangle attention) at width 448, then 40 pairformer blocks at 320 between bias-free adapters |
| RNG discipline | Protenix ports | Per-pass counter (`px_pass`) in the carry replays the vendor's RNG draw inside a `fori_loop` |
| Structural tokens | `opendde` | Expands residue trunk embeddings to a structural-token set for diffusion + confidence, then maps back |
| Confidence head | several | Boltz-2 rebuilds `z` inside the head (needs bond matrices); chai gathers pLDDT logits by ATOM37 slot (recovered via atom names); HelixFold3 re-encodes atoms |

The confidence-head dispatch illustrates the pattern's discipline. Models with no confidence head in the checkpoint (BioEmu2) run no head in the graph — the output keys are simply absent, "which is honest and is what keeps the converter's coverage exact." Small-input runs under `FP32_CONFIDENCE_HEAD` upgrade the head to float32 by copying the global config with `bfloat16='none'`. The head call itself threads per-model extras as optional arguments that most models leave unused, rather than forking the head.

> [!TIP]
> Haiku scopes parameters by the *method* that creates them. The structure heads in `Model.forward` are deliberately inlined rather than extracted to a method, because renaming to `Model.structure_heads` re-scoped every weight to `diffuser/~structure_heads/...` and stopped matching the checkpoint. Any refactor of this file must preserve haiku scope names exactly — that is why some code here looks stylistically dense.

Sources: [model.py](src/alphafold3/model/model.py#L1286-L1302), [model.py](src/alphafold3/model/model.py#L1334-L1348), [model.py](src/alphafold3/model/model.py#L1417-L1459), [model_config.py](src/alphafold3/model/model_config.py#L46-L56)

## The Data Pipeline Layer

Between the input JSON and the model sits a two-layer pipeline. The outer layer, `src/alphafold3/data/pipeline.py`, runs the MSA and template tools: it resolves each protein chain's MSA (from the ColabFold server or local databases) and performs template search against a PDB structure store, with `functools.cache` on per-sequence lookups so homomer copies do not re-run the tools. The inner layer, `src/alphafold3/model/pipeline/`, turns those raw results into model tensors: `model_features.py` for the AF3 graph, `bioemu2_features.py` for BioEmu2's own feature set (built from the same input JSON), plus `structural_features.py`, `chiral_features.py`, `inter_chain_bonds.py`, and `template_policy.py` for the special-input handling.

The seam between the two layers is `common/folding_input.py` — the input JSON schema — which is why one input file drives all 19 models. Both engines consume the same schema; only the inner featurisation differs, and only per engine, not per model family. The MSA machinery (`msa.py`, `msa_config.py`, `msa_server.py`) and the template machinery (`templates.py`, `template_realign.py`) live under `data/` and are covered in depth on the pipeline pages linked below.

Sources: [pipeline.py](src/alphafold3/data/pipeline.py#L20-L80), [README.md](README.md#L140-L145)

## The Weight Engineering Layer

The offline lane has three components. `converters/__init__.py` is a **lazily-imported registry**: `_ENTRY_POINTS` maps each model name to a `(module, function)` pair, and a dict subclass imports the converter module on first access — deliberately, because importing a converter pulls in alphafold3 and numpy, and the registry's name table should stay readable without the whole model importable. Where one function serves several names (the six ESMFold2 variants share `convert_esmfold2_weights`; `openbind0` shares `openfold3`'s module), the registry inspects the signature and binds `model_name` via `functools.partial`, so converting any variant pins the right variant's graph.

`converters/convert.py` is the CLI: with no `--checkpoint` it fetches the original download first, using `SOURCES` from `converters/sources.py` (Hugging Face repository snapshots, multi-file archives, or single URLs). The product of every converter is one or more `*.bin.zst` blobs. The blob format itself, implemented in `src/alphafold3/model/params.py`, is a flat record stream — a `<5i` header, then scope string, param name, dtype string, shape, and raw array bytes — zstandard-compressed at the file level. `model/weights.py` closes the loop at runtime: it pulls published blobs by exact name over plain HTTPS (explicitly *not* `huggingface_hub` — "a run should not need another dependency to get them"), with six retries at doubling backoff for Hugging Face rate limits, and keeps per-precision directories (`x.bin.zst` beside `x.int8.bin.zst` would be two candidates for one loader slot). AlphaFold 3's own parameters are deliberately not fetchable — DeepMind requires a direct request.

Sources: [__init__.py](converters/__init__.py#L1-L9), [__init__.py](converters/__init__.py#L11-L85), [convert.py](converters/convert.py#L44-L111), [params.py](src/alphafold3/model/params.py#L41-L60), [weights.py](src/alphafold3/model/weights.py#L32-L51)

## Repository Map

The directory layout mirrors the architecture almost exactly — each architectural concern above owns one top-level location, which makes this map the fastest way to navigate unfamiliar code:

| Path | Architectural role | Documented in |
|---|---|---|
| `run_alphafold.py` | CLI orchestrator: flags, backend selection (`JaxBackend`: auto/cpu/gpu/tpu), per-model loop, output writing | [Quick Start](2-quick-start) |
| `src/alphafold3/common/` | Input JSON schema (`folding_input`), resource discovery, crosslink tables | [Input JSON Format](4-input-json-format) |
| `src/alphafold3/data/` | MSA search + server, templates, parsers, structure stores | [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server), [Templates & Featurisation](21-templates-and-featurisation) |
| `src/alphafold3/model/` | `Model` forward pass, `MODELS` catalog, per-model registry, staged execution, blob loader, weight fetcher | this page |
| `src/alphafold3/model/network/` | The graph itself: pairformer modules, evoformer, diffusion head, confidence head, BioEmu2's own trunk, torch-Philox RNG port | pages 8–10, 19 |
| `src/alphafold3/model/pipeline/` | Inner featurisation: model features, BioEmu2 features, template policy, structural/chiral features | [Templates & Featurisation](21-templates-and-featurisation) |
| `src/alphafold3/af2/` | The AlphaFold 2 sibling engine (runner, model, features, output, converter) | [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network) |
| `src/alphafold3/esm.py` + `src/alphafold3/model/esm.py` | ESM-C/ESM-2 language model towers feeding ESMFold2 | [ESM Language Model Towers in JAX](18-esm-language-model-towers-in-jax) |
| `src/alphafold3/structure/`, `constants/` | mmCIF structure representation; chemical tables and per-model conformer data | [Output & Confidence Scores](5-output-and-confidence-scores) |
| `converters/` | Offline checkpoint → blob conversion: registry, per-model mappers, quantisation, download sources | [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) |
| `dev/`, `scripts/`, `PARITY.md` | Oracles, coverage audits, published-parity notes | [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code) |
| `examples/` | Fourteen ready-to-run input JSONs covering ligands, modifications, nucleic acids | [Input JSON Format](4-input-json-format) |

Sources: [run_alphafold.py](run_alphafold.py#L56-L101), [model_config.py](src/alphafold3/model/model_config.py#L31-L80)

## Design Principles

Four principles, all verifiable in the code, explain why this architecture looks the way it does. **First, the runtime/conversion firewall**: the served model path never imports torch and never parses a checkpoint — `model_registry.py` says "nothing here imports torch or knows what a checkpoint looks like," and `converters/` reciprocates with "nothing in the served model path imports this package." A normal run downloads a finished blob and touches neither vendor code nor a 2 GB archive. **Second, one graph, many models**: model identity is expressed as config deltas plus narrow forward branches, which is what makes 17 ports maintainable and what [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms) formalizes.

**Third, staged execution as a first-class path**: `staged.py` exists as a library module — not in the CLI script — precisely because design code must import it, and it pays ~4% warm overhead for frames, steering, and differentiability. **Fourth, exactness as an engineering culture**: per-model quirks (Mol-1's float32 trunk under bf16, chai's trunk-projection into the confidence head, Protenix RNG replay) are documented inline with measured numbers, `dev/audit_coverage.py` guards the converter mapping against unmapped tensors, and `PARITY.md`/`docs/parity_log.md` record published deviation evidence per model. When you read this codebase, treat every surprising branch as carrying a measured reason — the comments almost always cite one.

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L19-L21), [convert.py](converters/convert.py#L5-L9), [staged.py](src/alphafold3/model/staged.py#L18-L31), [model.py](src/alphafold3/model/model.py#L1314-L1330), [README.md](README.md#L36-L40)

## Where to Go Next

The natural descent follows the runtime lane's execution order. Continue with [Model Registry & Per-Model Config](7-model-registry-and-per-model-config) for the full per-model settings tables summarized above, then go inside the graph with [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer), [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding), and [Confidence Heads & pLDDT/PAE](10-confidence-heads-and-plddt-pae). For the offline lane, [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) expands the converter subsystem introduced here, with [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage) and [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors) as its companions. The engines' exceptions each have a dedicated page: [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network) and [BioEmu2 Trunk & Steering Modes](19-bioemu2-trunk-and-steering-modes), and the data pipeline is detailed in [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server) and [Templates & Featurisation](21-templates-and-featurisation). If your goal is contributing a 20th model, [Adding a New Model Guide](16-adding-a-new-model-guide) assembles everything this overview has laid out into a checklist.