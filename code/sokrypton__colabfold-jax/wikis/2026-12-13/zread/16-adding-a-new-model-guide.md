

This guide walks through the complete lifecycle of onboarding a new AF3-family checkpoint — say a vendor release like Boltz-2 or Protenix-v2 — into this repository so that `run_alphafold.py --model <name>` runs it end to end. It is written for advanced developers comfortable with JAX/Haiku parameter trees and PyTorch state dicts, and it deliberately focuses on the *sequence of registration points* you must touch, deferring the deep mechanics to their dedicated pages.

The repository makes one architectural commitment that shapes everything below: **conversion is offline, inference never sees torch**. The `converters/` package at the repo root reads a vendor PyTorch checkpoint once, remaps it into a Haiku parameter blob (`<model>.bin.zst`), and is "deliberately outside `src/alphafold3`" so that the served model path "never imports torch, never downloads a 2 GB checkpoint, and never runs a converter" [README](converters/README.md#L1-L14). Every step in this guide either populates that offline pipeline or wires its product into the runtime registry.

Sources: [README](converters/README.md#L1-L14), [convert.py](converters/convert.py#L1-L14)

## The Two-Sided Model: Converter vs Registry

A new model exists in two independent registries that must agree on one string — the model name:

| Side | File | What you register | Verified at |
|---|---|---|---|
| Offline conversion | `converters/__init__.py` | `_ENTRY_POINTS`: name → (`module`, `convert_<name>_weights` entry point) | `python -m converters.convert --model <name>` |
| Runtime inference | `src/alphafold3/model/model_config.py` + `model_registry.py` | Name membership in `MODELS`, a `ModelSpec` in `MODEL_SPECS`, config-widening table, featurisation conventions, trunk pass count | `ModelSpec.__init__` raises on unknown names; `configure()` applies shapes |

The runtime side is strict by design: `ModelSpec.__init__` rejects any name not in `model_config.MODELS` ("unknown model ... known: [...]", [model_registry.py](src/alphafold3/model/model_registry.py#L1152-L1159)), and every config-widening helper raises `AttributeError` if a dotted config path has drifted rather than silently loading zeros ([model_registry.py](src/alphafold3/model/model_registry.py#L220-L228)). The converter side is equally strict about identity: a converter shared across variants "refuses a checkpoint that does not match the name asked for" (OpenFold3/OpenBind0, Protenix-1/2, [__init__.py](converters/__init__.py#L11-L44)). Your job is to satisfy both halves under a single canonical name.

> [!TIP]
> Pick the model name once and never spell it a second way. The name keys *five* things simultaneously: the converter entry point, the `global_config.model` forward-branch gate, the widening table, the published blob filename (`<name>.bin.zst`), and the `__meta__/__identifier__` record stamped into every output structure for weights provenance ([common.py](converters/common.py#L55-L75)). A rename after conversion invalidates all of them.

## End-to-End Pipeline

The full path from a vendor release to a published, runnable model:

```mermaid
flowchart TD
    A[Vendor checkpoint<br/>PyTorch .pt / .safetensors] -->|SOURCES entry| B[converters/sources.py<br/>records provenance]
    B -->|fetch_checkpoint| C[Converters convert CLI<br/>--model name --out dir]
    C --> D[New converter module<br/>Dialect + weight map]
    D -->|write_params_blob| E[<name>.bin.zst<br/>Haiku parameter blob]
    E --> F[dev/audit_coverage.py<br/>unmapped-tensor triage]
    F -->|verdicts: duplicate / inert /<br/>sliced / real| G{Clean?}
    G -->|real rows| H[Fix converter mapping<br/>re-convert]
    H --> F
    G -->|yes| I[Parity testing vs vendor code<br/>dev/oracles, dev/live]
    I --> J[Registry edits<br/>MODELS + ModelSpec + widening<br/>+ featurise + trunk passes]
    J --> K[Quantise rewrite<br/>converters/quantise.py]
    K --> L[dev/publish.py<br/>HuggingFace upload]
    L --> M[run_alphafold.py<br/>--model name --model_dir dir]
```

Note the loop between coverage auditing and converter fixes: the audit is not a formality. Every "real" verdict in the audit log represents a trained tensor that the graph silently ignores — and the tool's own documentation stresses that "every hit still needs triage — the tool proves a tensor does not appear verbatim, not that it matters" [README](converters/README.md#L131-L142).

Sources: [README](converters/README.md#L127-L142), [convert.py](converters/convert.py#L79-L116)

## Step 1 — Register the Checkpoint Source

Open `converters/sources.py` and add your model's provenance: where the original checkpoint lives and why that artefact was chosen. The `fetch_checkpoint` function in `convert.py` reads this table and supports four shapes: a Hugging Face repository (`repo=`, fetched via `snapshot_download` with optional `revision` and `allow` patterns), a multi-file set (`files=` as `(url, relative-path)` pairs), a single URL (`url=`/`file=`), and a `local=` entry for weights that ship inside another vendor's assets and are "not downloadable alone" [convert.py](converters/convert.py#L46-L77).

Registration here is what makes `--model <name>` self-sufficient; without it the CLI exits with a `SystemExit` telling the user to pass `--checkpoint` explicitly [convert.py](converters/convert.py#L79-L116). The published table in `converters/README.md` is generated from this convention — every registry row pairs the `--model` name with "the checkpoint `converters.convert` fetches when `--checkpoint` is omitted" [README](converters/README.md#L25-L42).

## Step 2 — Write the Converter Module

Create `converters/<name>.py` exposing a `convert_<name>_weights(checkpoint_path, out_dir)` function. You almost never write reshape/transpose math from scratch: `converters/common.py` holds "the primitives every family shares — the transpose/reshape math is the same everywhere, only the torch leaf names and the fusion mode differ, so each family is a `Dialect` plus a map" [common.py](converters/common.py#L1-L20). Your module supplies the torch leaf names and whether gated a/b projections arrive pre-fused; the primitives handle Linear transposition, attention head reshapes, SwiGLU fusion, and `layer_stack` aggregation (the canonical enumeration is in the first port's notes, [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L69-L95)).

Then wire the entry point into `_ENTRY_POINTS` in `converters/__init__.py`. One entry per model *name*, even when modules are shared:

```python
# before: registry without your model
_ENTRY_POINTS = {
    'openfold3': ('openfold3', 'convert_openfold3_weights'),
    ...
}

# after: add your row — same pattern as protenix1 reusing protenix2's converter
_ENTRY_POINTS = {
    ...
    '<name>': ('<name>', 'convert_<name>_weights'),
}
```

Two registry behaviours matter for shared converters. First, import is lazy: `_Converters.__missing__` imports the module on first use because "importing a converter pulls in alphafold3 (for the blob format) and numpy" and the bare registry is "just a name table" [__init__.py](converters/__init__.py#L46-L86). Second, if your entry point accepts a `model_name` parameter, the registry binds the requested variant automatically via `inspect.signature`, so one function can serve several names without building the wrong graph [__init__.py](converters/__init__.py#L62-L75).

Inside the converter, always emit the blob through `write_params_blob`. It handles three things you should not re-implement: records are scope/name-sorted for a stable byte layout; the 64-byte `__meta__/__identifier__` provenance record is filled with the model name; and the `__meta__/__convention__` record is stamped with `BLOB_CONVENTION` (currently 4) so that "a blob and a library that disagree fail loudly instead of predicting quietly" when a fix changes what weights *mean* rather than their values [common.py](converters/common.py#L30-L88).

> [!TIP]
> Never zero-fill a Haiku `_1` sibling to "satisfy loading". Haiku appends `_1` when a transform creates a module name twice, and `write_params_blob` runs `_check_no_dead_sibling` at write time to refuse any `X`/`X_1` pair where exactly one side is all-zero — because a past incident let a forward change silently route a diffusion encoder onto zeroed base parameters, costing 0.464 Å/atom with no gate firing ([common.py](converters/common.py#L90-L140)). Write the real weights to both names and let the forward pick.

Sources: [common.py](converters/common.py#L1-L20), [__init__.py](converters/__init__.py#L11-L86), [common.py](converters/common.py#L30-L88), [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L69-L95)

## Step 3 — Declare the Model in the Runtime Registry

This is the densest step. Five coordinated edits in `src/alphafold3/model/`, all keyed on the same name:

**3a. Name membership.** Add the name to the `MODELS` table in `model_config.py` (alongside family groupings like `OPENFOLD3_LINEAGE`, `PROTENIX_FAMILY`, `ESMFOLD2_FAMILY` that later flags consult). `ModelSpec.__init__` validates against it at construction time [model_registry.py](src/alphafold3/model/model_registry.py#L1152-L1167).

**3b. Config-shape divergence.** If the vendor widened channels, heads, or bin counts relative to stock AF3, add a settings table of `(dotted-path, value)` pairs and a `_widen_<name>(cfg)` function in `model_registry.py`. The codebase accumulates one table per family — `OPENDDE_SETTINGS`, `BOLTZ2_SETTINGS`, `PROTENIX1/2_SETTINGS`, `HELIXFOLD3_SETTINGS`, `MOL1_SETTINGS`, `ROSETTAFOLD3_SETTINGS`, `CHAI1_SETTINGS` — each applied with a loud `AttributeError` on a missing path so config-layout drift "is caught loudly rather than silently mis-shaping" [model_registry.py](src/alphafold3/model/model_registry.py#L220-L228). Two patterns exist:

| Pattern | When to use | Example |
|---|---|---|
| Uniform widening (`FULL_FAT_CHANNELS` + head-count tree walk) | All divergences derive from one channel widening; every pair/template/MSA attention raised to the same head count | IntelliFold-v2: `c_z=512, c_m=256, c_t=256`, all GridSelfAttention/MSAAttention to 8 heads [model_registry.py](src/alphafold3/model/model_registry.py#L18-L75) |
| Explicit `(dotted-path, value)` table | Non-uniform divergences (per-stack head counts, bin counts, layer counts, EDM constants) | Mol-1: split trunk with `pairmixer.num_layer=8`, `pairformer.num_layer=40`, per-stack heads of 10 vs 14 [model_registry.py](src/alphafold3/model/model_registry.py#L279-L306) |

For a minimal-divergence port, the table may hold only two or three rows — Protenix-v1 needs just the 128-wide template triangle multiplication and a `qkv_dim`, because "its counts are identical to protenix2's ... so almost nothing needs setting" [model_registry.py](src/alphafold3/model/model_registry.py#L231-L254). Every value should be *read off the checkpoint*, not guessed: `converters/protenix2.derive_dims` and `converters/helixfold3.py` both "read the same numbers off the artefact rather than trusting this table" and refuse a mismatch [model_registry.py](src/alphafold3/model/model_registry.py#L204-L217).

**3c. The `ModelSpec` row.** Add your model to `MODEL_SPECS` with its weights licence and source. The spec is "everything `global_config.model = name` implies, in one place": it resolves the trained-Fourier default (true for `OPENFOLD3_LINEAGE` members and chai-1, named explicitly otherwise), pulls featurisation conventions from `_FEATURISE`, sets the default recycle count from `_TRUNK_PASSES`, and derives the published blob path (`weights_repo` defaults to `sokrypton/af3-any-model`, one folder per family via `WEIGHTS_FOLDERS`) [model_registry.py](src/alphafold3/model/model_registry.py#L1139-L1188).

```python
# before
MODEL_SPECS = {
    'openfold3': ModelSpec('openfold3', weights_licence='the Apache License, Version 2.0',
                           weights_source='https://github.com/aqlaboratory/openfold'),
    ...
}

# after
MODEL_SPECS = {
    ...
    '<name>': ModelSpec('<name>',
                        trained_fourier=True,           # only if not in OPENFOLD3_LINEAGE / chai1
                        weights_licence='<the weights licence>',
                        weights_source='<upstream URL>'),
}
```

The licence fields are load-bearing, not decorative: `output_terms()` writes them into every prediction's terms-of-use header, and a `None` licence deliberately produces "we have not established it" text rather than a guess, "because guessing here would be an assurance we cannot give" [model_registry.py](src/alphafold3/model/model_registry.py#L1208-L1237).

**3d. Featurisation conventions and trunk passes.** Register which template policy the model uses and whether padded atom slots are masked (currently every ported model gets `mask_padded_atoms`, applied unless `AF3_NO_MASK_PADDED_ATOMS` is set) [model_registry.py](src/alphafold3/model/model_registry.py#L1084-L1091). Then record the trunk pass count the vendor's own inference path uses in `_TRUNK_PASSES` — the table cites each vendor CLI as evidence, e.g. `boltz main.py --recycling_steps 3` → 4 passes, `mol pred --cycle 20` → 20 passes — and unlisted models fall back to AF3's 11 [model_registry.py](src/alphafold3/model/model_registry.py#L1117-L1136). The spec converts passes to `default_num_recycles` using the AF convention (N recycles = N + 1 passes) [model_registry.py](src/alphafold3/model/model_registry.py#L1169-L1170).

**3e. Sampler constants.** If the vendor's EDM schedule differs (chai-1's `sigma_max` of 80 vs AF3's 160 lives in its widening table for exactly this reason — "starting at twice the noise the denoiser was trained for is not a small error"), add it via `_SAMPLER_CONSTANTS`; `ModelSpec.configure` applies it to `config.heads.diffusion.eval` [model_registry.py](src/alphafold3/model/model_registry.py#L1278-L1294).

At runtime, `make_model_config(model_name=...)` is the single seam: it builds `Model.Config()`, calls `model_registry.get(model_name).configure(config)`, and then — in that order, deliberately — applies user overrides. The ordering trap is documented in place: sampler constants set by `configure()` would be silently overwritten by an earlier assignment, "and a sweep at 5/15/60 steps then returns three identical structures, which is how this was caught" [config_factory.py](src/alphafold3/model/config_factory.py#L52-L77).

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L1139-L1294), [model_registry.py](src/alphafold3/model/model_registry.py#L1372-L1434), [config_factory.py](src/alphafold3/model/config_factory.py#L52-L77)

## Step 4 — Forward Branches Where the Architecture Differs

Most AF3-family vendors share the stock graph; their genuine differences are *forward* branches, gated on `global_config.model` — typically through membership tables in `model_config.py` or spec flags like `trained_fourier`, a generalisation of the original `global_config.of3_weights` boolean that was removed so "every other divergence in this file is named by model, so a boolean here would be the one thing you had to remember" [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L9-L24), [model_registry.py](src/alphafold3/model/model_registry.py#L1372-L1384). Typical branch classes, all documented in the first port: element one-hot indexing shifts, padded-key masking in atom cross-attention, bond-matrix symmetrisation, per-block pair LayerNorm in the diffusion transformer, and trained Fourier noise weights loaded as Haiku params instead of hardcoded constants [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L36-L67).

The systematic method for deciding *what must be a branch versus what a transform can absorb* — including the notorious i/j trap where AF3's `left`/`right` naming means different things in the trunk and the confidence head — is the subject of [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms). Resist adding a branch until you have proven no remapping suffices.

## Step 5 — Convert, Then Audit Coverage

Run the conversion:

```bash
PYTHONPATH=src python -m converters.convert --model <name> --out ~/ported/<name>
# or with a local checkpoint:
PYTHONPATH=src python -m converters.convert --model <name> \
    --checkpoint ./vendor-release.pt --out ~/ported/<name>
```

The CLI fetches per Step 1, dispatches through `CONVERTERS`, and fails if "conversion produced no `*.bin.zst`" — it treats an empty output directory as an error, not a warning [convert.py](converters/convert.py#L79-L116).

Then run the coverage audit. Loading already guards the direction "a parameter the graph wants that the blob lacks" (it fails at load), which is blind to the opposite leak — **a trained tensor in the checkpoint that the graph has no slot for** — because stock AF3 creates norms without offsets and Linears without bias, so a converter never even asks for those keys [README](converters/README.md#L127-L133). The audit wraps the state dict, records every key addressed by name, resolves the rest *by value* against the converted tree (two converters scan with `sd.items()` and cannot be attributed key-by-key), and knows all three fusions this codebase uses so a source tensor hidden inside a fused leaf is not reported missing [README](converters/README.md#L134-L146). Triage each hit against the four recurring verdicts:

| Verdict | Meaning | Action |
|---|---|---|
| `duplicate` | Checkpoint carries the module twice, bit-identical (e.g. OpenFold3's `diffusion_module.*` vs `sample_diffusion.diffusion_module.*`) | None; converter reads one copy |
| `inert` | A softmax-shift-invariant bias, or untrained bin edges matching AF3 defaults | Document it; "leave them, and say so, or someone re-derives it" |
| `sliced` | A fused source projection cut by column — the tool's known false positive | Check the converter before believing it |
| `real` | Trained capacity silently unused (e.g. four distogram-head biases across ports) | **Fix the mapping and re-convert** |

The full triage table from the last audit run, including which verdicts were `real` and are now fixed, is maintained in `converters/README.md` [README](converters/README.md#L148-L200). The mechanics of the value index and its fusion awareness belong to [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors).

Sources: [convert.py](converters/convert.py#L79-L116), [README](converters/README.md#L127-L200)

## Step 6 — Verify Parity Against the Vendor Code

Conversion correctness is proven, not assumed. The original port was "audited three ways": weight-coverage instrumentation (4,172 of 4,936 checkpoint tensors read; the remaining 764 all bit-identical duplicates plus a version tensor, so "no tensor is silently dropped and no key is probed without being used"), a structural name-and-shape comparison of every converted array against the native `af3.bin.zst` tree — which also rules out head-dimension swaps because `num_head != head_dim` in all attention configs — and numerical parity on folding outputs [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L140-L170). The repo carries standing infrastructure for this: `dev/oracles/`, `dev/live/`, `dev/module_trace/`, `dev/bench/`, and `scripts/of3_verification/`, with the parity ledger in `docs/parity_log.md`.

Methodology, tolerance conventions, and the oracle design belong to [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code); run its harness against your port before publishing. Note that the silent-failure catalog from the first port is your checklist of what parity must be sensitive *to*: a wrong alphabet permutation or a crossed i/j projection produces plausible structures with degraded confidence, which is why PAE — the only asymmetric confidence output — is the canonical canary [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L96-L140).

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L96-L170)

## Step 7 — Quantise and Publish

A converted blob is float32 while the model runs in bfloat16. Rewrite it into the smaller storage schemes with `converters/quantise.py` (`fp16`, `bf16`, `int8` with per-channel scales for matrices ≥ 65,536 elements; integer arrays are never touched), naming the output `<model>.<precision>.bin.zst` — "that is the file `dev/publish.py --precision` looks for" [README](converters/README.md#L200-L226). The cost of int8 is measured, not assumed, in `docs/ported_models.md`; scheme details and loader-side dequantisation belong to [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage).

Publishing goes through `dev/publish.py` into the `sokrypton/af3-any-model` weights repo, one folder per family via `WEIGHTS_FOLDERS` (families with an existing membership table are read from it rather than restated; a new family defaults to its own name as folder) [model_registry.py](src/alphafold3/model/model_registry.py#L1094-L1114). After publishing, a user runs your model with no torch installed, pulling the blob from Hugging Face or pointing `--model_dir` at a local copy [README](converters/README.md#L1-L14).

## Troubleshooting: Failure Modes You Will Hit

Each failure below was a real incident in this codebase, documented where it was fixed:

| Symptom | Root cause | Guard that fires |
|---|---|---|
| `unknown model '<name>'` at spec construction | Name missing from `MODELS` membership | `ModelSpec.__init__` raises [model_registry.py](src/alphafold3/model/model_registry.py#L1152-L1159) |
| `config path '...' not found` during configure | AF3 config layout drift vs your dotted-path table | `_apply_settings`/`_widen_*` raise `AttributeError` [model_registry.py](src/alphafold3/model/model_registry.py#L220-L228) |
| Converter builds the wrong variant's graph | One converter serving several names, `model_name` unbound | Registry binds it by `inspect.signature` [__init__.py](converters/__init__.py#L62-L75) |
| `N parameter(s) are all-zero while their haiku sibling is not` at blob write | Converter zero-filled one of an `X`/`X_1` pair, asserting a forward property | `_check_no_dead_sibling` refuses the write [common.py](converters/common.py#L90-L140) |
| Structures fold but confidence degrades on nucleic/gap inputs | Residue-alphabet permutation missed on one matrix whose shapes still matched | Only parity catches it — the shapes are equal by construction; see the port notes' silent-failure catalog [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L96-L140) |
| Step sweep returns identical structures | Sampler overrides applied before `configure()` | Documented ordering rule in `make_model_config` [config_factory.py](src/alphafold3/model/config_factory.py#L52-L77) |
| Older library misreads your blob after an interpretation-changing fix | Missing convention stamp | `write_params_blob` embeds `BLOB_CONVENTION`; bump it when weights' *meaning* changes [common.py](converters/common.py#L30-L54) |

## Checklist and Next Steps

The compressed sequence: register the source in `sources.py` → write `converters/<name>.py` on the shared `Dialect` primitives → add the `_ENTRY_POINTS` row → add name to `MODELS` → add the widening table + `_widen_<name>` → add the `ModelSpec` with licence provenance → register featurisation conventions and `_TRUNK_PASSES` → convert → audit and triage coverage → parity-verify → quantise → publish.

For the background that makes each step comprehensible, read in this order: [Architecture Overview](6-architecture-overview), then [Model Registry & Per-Model Config](7-model-registry-and-per-model-config) for the runtime registry this guide edits, [Converter Registry & Weight Remapping](11-converter-registry-and-weight-revmapping) for the mapping primitives, [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors) for the audit tool's value-index internals, [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code) for the verification harness, and [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms) for the decision framework separating graph changes from pure weight math. Models that depart further from the AF3 graph — the AlphaFold 2 sibling network or the ESM language-model towers, which are "not ModelSpecs — separate graphs with their own loader" [model_registry.py](src/alphafold3/model/model_registry.py#L1112-L1114) — are covered in [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network) and [ESM Language Model Towers in JAX](18-esm-language-model-towers-in-jax).
