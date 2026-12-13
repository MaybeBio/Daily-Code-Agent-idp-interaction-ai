

This page documents the machinery that turns a single model name — `--model boltz2`, `--model esmfold2_fast`, `--model chai1` — into everything a forward pass needs beyond the shared graph: the config shapes each family was trained at, the EDM sampler constants each family was trained with, the featurisation conventions each family's weights assume, and the weight blob that `run_alphafold.py` loads. The design principle is stated in the registry's own docstring: `global_config.model` names which family's forward branches run, and this module carries everything else that name implies. Runtime registry code never imports torch or knows what a checkpoint looks like — conversion is offline tooling under `converters/` at the repo root.

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L11-L17), [convert.py](converters/convert.py#L1-L14)

## One Name, Two Registries

The repository maintains two registries keyed by the same names, deliberately split along the runtime/offline seam:

- **Runtime registry** — `src/alphafold3/model/model_registry.py`. `get(name)` returns a `ModelSpec` that carries the family's config-shape widener, its EDM sampler constants, and its featurisation requirements. Every caller guards featurisation on `if spec.featurise:`, which is also what makes the spec the single lookup point.
- **Offline registry** — `converters/__init__.py`. `CONVERTERS[name]` resolves lazily to a `convert_<model>_weights` function that reads a vendor PyTorch checkpoint and writes one `<model>.bin.zst` blob — the only artifact a served run ever touches.

```mermaid
flowchart TD
    subgraph names["Name tables — model_config.py"]
        MODELS["MODELS — 19 AF3-graph families"] --> AF2["AF2_MODELS — sibling graph"]
        MODELS --> ALL["ALL_MODELS = MODELS + AF2_MODELS"]
    end
    subgraph runtime["Runtime — model_registry.py"]
        GET["get(name) → ModelSpec"] --> W["_WIDENERS → SETTINGS tuples"]
        GET --> S["_SAMPLER_CONSTANTS — EDM schedule"]
        GET --> F["_FEATURISE — pipeline knobs"]
    end
    subgraph offline["Offline — converters/"]
        CONV["CONVERTERS[name]"] --> EP["_ENTRY_POINTS → convert_&lt;model&gt;_weights"]
        EP --> BLOB["&lt;model&gt;.bin.zst"]
    end
    MODELS -. "name keys both sides" .-> GET
    MODELS -. "name keys both sides" .-> CONV
    BLOB -. "loaded at run time via --model_dir" .-> GET
```

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L11-L17), [convert.py](converters/convert.py#L4-L9)

## The Name Tables: `MODELS`, `AF2_MODELS`, `ALL_MODELS`

`model_config.MODELS` enumerates every family this fork can run on the shared AF3 graph, by full name plus version: `alphafold3`, `openfold3`, `openbind0`, `protenix1`, `intellifold2`, `opendde`, `boltz2`, `protenix2`, `mol1`, `rosettafold3`, `chai1`, six `esmfold2` variants, `bioemu2`, and `helixfold3`. Each entry carries an inline justification — for example, `openbind0` exists under its own name because it diverges from `openfold3` in a *forward convention*, not just in weights, and `bioemu2` is noted as running its own network on its own features because its trunk and denoiser are neither of AF3's.

Sources: [model_config.py](src/alphafold3/model/model_config.py#L25-L89)

AlphaFold 2 is deliberately **not** in `MODELS` and must not be: every name there is a set of weights for *this* graph, selected by `global_config.model`, and AF2 does not ride this graph at all. AF2's trunk is MSA row/column attention where AF3 uses pair-weighted averaging, and its head is IPA over backbone frames where AF3 diffuses coordinates — there is no weight transform between those. AF2 therefore lives in its own tuple (`af2_ptm`, `af2_multimer`) under `alphafold3.af2`, and `ALL_MODELS = MODELS + AF2_MODELS` exists as the user-facing superset.

Sources: [model_config.py](src/alphafold3/model/model_config.py#L91-L112)

Family tuples name membership once so variants cannot drift apart. `ESMFOLD2_FAMILY` lists its six members because their members differ only in *counts* — and the comment records the cost of not doing this: `esmfold2` alone once appeared in thirteen places in the file and eight more in the graph, and a variant added to twelve of them would fail as a shape error that names nothing. `ESMFOLD2_SSM_RECYCLE` then splits the family on its one real architectural divide (parcae SSM recycling vs. stock `pair_loop_proj` recycling).

Sources: [model_config.py](src/alphafold3/model/model_config.py#L111-L137)

| Family tuple | Members | Purpose |
|---|---|---|
| `MODELS` | 19 AF3-graph families | Indexes the shared graph via `global_config.model` |
| `AF2_MODELS` | `af2_ptm`, `af2_multimer` | Sibling network under `alphafold3.af2` |
| `ALL_MODELS` | `MODELS + AF2_MODELS` | User-facing list of everything runnable |
| `ESMFOLD2_FAMILY` | 6 releases | One membership list for count-only variants |
| `ESMFOLD2_SSM_RECYCLE` | 4 released models | Selects parcae SSM recycling branch |
| `ESMFOLD2_EXPERIMENTAL` | derived complement | Selects stock recycling, structure-only line |

Sources: [model_config.py](src/alphafold3/model/model_config.py#L25-L137)

## ModelSpec: What `get(name)` Returns

`make_model_config()` in `config_factory.py` is the canonical construction path: it builds a stock `model.Model.Config()`, applies caller overrides (flash-attention backend, sample counts, recycles, precision), then hands the config to `model_registry.get(model_name).configure(config)`. The docstring states the contract plainly: `model_name` lands in `global_config.model`, which every ported-family forward branch keys on, and brings that family's config shapes and sampler constants with it.

Sources: [config_factory.py](src/alphafold3/model/config_factory.py#L72-L91)

The spec aggregates four data tables defined in `model_registry.py`: the **widener** (one `_widen_*` function per family that has config-shape divergences, dispatched through `_WIDENERS`), the **sampler constants** (`_SAMPLER_CONSTANTS`), the **featurisation requirements** (`_FEATURISE`, which also carries each family's entry from `TEMPLATE_POLICIES`), and the runtime flags that `model_config.py` publishes as exception tuples. A family absent from any table simply keeps AF3's stock behavior — the registry's comment calls this "the honest state for one nobody has checked."

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L612-L622), [model_registry.py](src/alphafold3/model/model_registry.py#L451-L462)

```mermaid
sequenceDiagram
    participant CLI as run_alphafold.py --model boltz2
    participant CF as make_model_config()
    participant MR as model_registry.get("boltz2")
    participant CFG as Model.Config (stock AF3)
    CLI->>CF: model_name="boltz2", overrides
    CF->>CFG: construct + base overrides (recycles, bfloat16, …)
    CF->>MR: spec.configure(config)
    MR->>CFG: _widen_boltz2 — BOLTZ2_SETTINGS dotted paths
    MR->>CFG: _SAMPLER_CONSTANTS["boltz2"] — EDM schedule
    CF->>CFG: caller's num_sampling_steps (AFTER configure)
    CF->>CFG: num_msa clamp (≥1, ≤ 16384 buffer)
    CF-->>CLI: configured Model.Config
```

Sources: [config_factory.py](src/alphafold3/model/config_factory.py#L47-L99)

## Config-Shape Divergences: The `*_SETTINGS` Tables

Each family that widened channels, head counts, or bin counts gets a tuple of `(dotted-path, value)` pairs, applied in place by a shared `_apply_settings` helper. The pattern is fail-loud by construction: if a config path is missing — meaning the AF3 config layout drifted — the widener raises `AttributeError` naming the path, rather than silently loading zeros into a mis-shaped parameter. The IntelliFold-v2 `full_fat` preset even walks the whole config tree to raise every `GridSelfAttention`/`MSAAttention` to 8 heads, precisely matching its converter's `V2_HEADS` with "no path list to drift."

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L20-L77), [model_registry.py](src/alphafold3/model/model_registry.py#L220-L228)

| Family | Pair (c_z) | MSA (c_m) | Signature deltas |
|---|---|---|---|
| `alphafold3` | 128 | 128 | Stock AF3 — no entry |
| `intellifold2` | 512 | 256 | Template 256, diffusion-cond pair 512, 8 heads on pair/template/msa attention (`FULL_FAT`) |
| `opendde` | 384 | 128 | Non-uniform heads (12 trunk/template-MSA, 2 template stack), distogram 96 bins, `num_msa` 1280 (env `AF3_DDE_NUM_MSA`) |
| `boltz2` | 128 | 128 | Pairformer 64 layers (vs 48), confidence pairformer 8, diffusion seq 768, MSA `value_dim` 32, `num_msa` 16384 |
| `protenix2` | 256 | 128 | `hidden_scale_up`: 8 tri-attention heads, diffusion-cond pair 256; counts stock |
| `protenix1` | 128 | 128 | Stock widths; template tri-mul hidden 128 and template `qkv_dim` 32 on the 64-ch pair |
| `mol1` | 448 | 192 | Trunk split: 8 PairMixer blocks at 448 + 40 pairformer at 320; heads 14/10 by stack |
| `rosettafold3` | 128 | 128 | Distogram 65 bins, single weight-tied MSA block replicated ×4, template `qkv_dim` 64 |
| `chai1` | 256 | 64 | 2× transitions (trunk + confidence), grouped OPM width 8, 16 diffusion blocks, `sigma_max` 80 |
| `helixfold3` | 128 | 128 | MSA `value_dim` 32, `num_msa` 4096, template tri-mul 128 + 4× transition, `max_error_bin` 32 |
| `esmfold2` family | 256 | 128 | Pair-only trunk, template 0, diffusion 12 blocks in (3,4) supers at 16 heads, seq 768; depth per variant |

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L57-L120), [model_registry.py](src/alphafold3/model/model_registry.py#L139-L201), [model_registry.py](src/alphafold3/model/model_registry.py#L231-L306), [model_registry.py](src/alphafold3/model/model_registry.py#L321-L403), [model_registry.py](src/alphafold3/model/model_registry.py#L574-L589)

The ESMFold2 family demonstrates the *per-variant* refinement of this pattern: because all six releases share every setting except counts, `ESMFOLD2_VARIANTS` holds one row per release — trunk depth, MSA-encoder blocks, coda layers, lm-encoder layers, MSA head width, distogram bins, confidence-reembed bins, and *which ESM-C tower* the release trained against. That last field is not cosmetic: pairing a variant with the wrong tower's shim is silent, reading correlation 0.026 instead of parity. Every row is asserted against the checkpoint by `convert_esmfold2_weights`, "because this table was wrong twice before it did."

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L515-L611)

## EDM Sampler Constants: The Silent-Mismatch Table

`_SAMPLER_CONSTANTS` exists because AF3's annealing values are *not* universal — each family trained its own, and running one family's network under another's constants "was a silent mismatch (nothing errors; the sampler just anneals on the wrong schedule)." The table only admits entries verified against the native implementation; an absent model keeps AF3's defaults. The `schedule_tail` field encodes how each family's native schedule ends: `append` (boltz-style zero appended), `replace` (protenix/OpenDDE overwrite the last sigma with 0), or `extend` (IntelliFold appends a 0 to AF3's 201 points).

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L451-L508)

| Family | γ₀ | γ_min | noise_scale | step_scale | σ_min | σ_max | steps | Tail |
|---|---|---|---|---|---|---|---|---|
| `alphafold3` (default) | 1.5 | 1.5 | 1.0 | 1.0 | 0.0064 | 160 | 200 | — |
| `boltz2` | 0.8 | 1.0 | 1.003 | 1.5 | 1e-4 | 160 | (AF3) | `append` |
| `bioemu2` | 0.8 | 1.0 | 1.0 | 1.5 | 4e-4 | 160 | 200 | `append` |
| `protenix1/2`, `mol1`, `opendde` | AF3 | AF3 | AF3 | AF3 | AF3 | AF3 | AF3 | `replace` |
| `intellifold2` | AF3 | AF3 | AF3 | AF3 | AF3 | AF3 | 201 pts | `extend` |
| `rosettafold3` | AF3 | AF3 | AF3 | AF3 | AF3 | AF3 | 49 | — |
| `esmfold2`, `esmfold2_fast` | AF3 | AF3 | AF3 | AF3 | AF3 | 256 cap | 14 | `append` |
| `esmfold2_1`, `esmfold2_1_fast` | AF3 | AF3 | AF3 | AF3 | AF3 | 256 cap | 68 | `append` |
| `esmfold2_lm600m/lm300m` | 0.605 | 1.107 | 0.901 | 1.638 | 4e-4 | 256 cap | 15 | `append` |

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L462-L508)

The ESMFold2 rows carry a cautionary tale in their comments: its checkpoints clip the schedule at sigma 256 and prepend it, so AF3's constants would start the trajectory with ten times the noise the model was trained to undo. The 600M tier turned out to use Boltz-1's schedule constant-for-constant — a fact found by `check_release_config` *refusing the conversion*, which is exactly the failure that guard exists for, because the wrong schedule "just anneals differently and returns a plausible structure."

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L483-L507)

## Featurisation Requirements: `_FEATURISE`

The largest table in the registry holds the conventions each family's weights were trained under — the comment is explicit that these are "not preferences — getting one wrong is silent, and shows up as a fold that is merely mediocre." Entries are per *family*, not per model, because one native implementation serves every release: the Protenix family shares `padded_keys` (clamp-and-mask the atom key window where AF3 slides it), `dedupe_self_msa` (native emits a depth-1 self-MSA where AF3 hands the query twice), `empty_template_gap` (a live template term even with no template), and leaving-atom/declared-bond conventions.

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L625-L628), [model_registry.py](src/alphafold3/model/model_registry.py#L795-L843)

| Knob | Meaning | Families |
|---|---|---|
| `padded_keys` | Atom key window clamped + masked, not slid | protenix1/2, mol1, opendde, helixfold3, rosettafold3, esmfold2 (subset), boltz2 |
| `circular_keys` | Atom window taken modulo atom count | chai1 |
| `dedupe_self_msa` | Self-MSA is the query once (AF3 emits it twice) | all ported families |
| `modified_as_one_token` | A modified residue is one token holding all its atoms | boltz2 |
| `drop_atoms=('OXT','OP3',…)` | Terminal atoms native never saw | boltz2, chai1, intellifold2, rosettafold3, esmfold2 |
| `atomized_unknown_restype` | An atomised modified residue reads UNKNOWN, not its parent | chai1 (`'chai'`), esmfold2 (`'esm'`), rosettafold3 (`'nucleic'`) |
| `templates=TEMPLATE_POLICIES[m]` | Per-model template reading policy | boltz2, protenix line, chai1, if2, rf3, of3 |
| `native_rng` | Replays native MC dropout / MSA subsets from the seed | protenix1/2, mol1 |

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L655-L691), [model_registry.py](src/alphafold3/model/model_registry.py#L724-L751)

Nearly every knob is env-overridable for A/B testing on a target — the comment argues that "a convention that changes a fold by 9 Å deserves a switch that can be flipped without an edit." The comments also record how errors were caught: OpenDDE's `empty_template_gap_slots` was first read from `make_dummy_feature` and got the right question with the wrong answer; the feature dump is what settled it, "which is the argument for dev/oracles/featurisation_diff.py existing."

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L763-L794)

## Template Policies

`TEMPLATE_POLICIES` defines how each model reads its templates along five axes — altloc handling, modified residues, alignment, prefiltering, and the letter a modified residue maps to. A model absent from the dict reads templates as AF3 does. Every value was read off the vendor's code and checked against its featuriser on 5K9P under the parity harness.

| Family | Policy highlights |
|---|---|
| `boltz2` | First altloc; modified residue atomised as `unk_n`; align query to whole chain |
| `protenix1/2`, `mol1`, `opendde` | Prefilter; `kalign` to whole SEQRES; modified → UNK (`hit_letter='X'`) |
| `openfold3`, `openbind0` | Whole-chain kalign; modified → parent restype; rank by seq_id × q_cov |
| `helixfold3`, `intellifold2` | AF2-style prefilter; keep hit's alignment; modified → parent letter |
| `chai1` | Drop any hit carrying a non-standard residue |
| `rosettafold3` | First altloc via atomworks |

Sources: [model_registry.py](src/alphafold3/model/model_registry.py#L419-L448)

## Per-Model Exception Tuples (Confidence Heads & Bond Conventions)

`model_config.py` publishes the forward-branch guards as named tuples, each earned by a checkpoint rather than inherited from a name. `NO_PDE_HEAD` and `NO_RESOLVED_HEAD` exist because building a head a model lacks leaves its parameters at random init and "emits a prediction that looks like a prediction and is noise — which is what happened to chai1's experimentally-resolved." `PER_ATOM_HEADS_BY_RANK` records whose per-atom confidence heads index by atom *rank* within the token (RF3, IntelliFold, OF3/OpenBind, all ESMFold2), and `NO_HEAD_NORM` keys missing LayerNorms by head rather than by model.

Sources: [model_config.py](src/alphafold3/model/model_config.py#L135-L171)

| Tuple | Members | Guards |
|---|---|---|
| `NO_PDE_HEAD` | `esmfold2_lm600m`, `esmfold2_lm300m` | Synthyra lm-tier heads have `pae_head` but no PDE |
| `NO_RESOLVED_HEAD` | `chai1` + the lm-tier pair | No experimentally-resolved tensors |
| `PER_ATOM_HEADS_BY_RANK` | RF3, IF2, OF3, OpenBind + ESMFold2 family | pLDDT indexed by atom rank within token |
| `SYMMETRIC_UNLINKED_TOKEN_BONDS` | `intellifold2`, `helixfold3` | Symmetric token-bond matrix, no polymer links added |
| `NO_HEAD_NORM` | `boltz2` (`'*'`), lm-tier (`'pae_logits_ln'`) | LayerNorms the checkpoint lacks, keyed per head |
| `LEARNED_CONFIDENCE_BINS` | ESMFold2 family | Confidence re-embed bins trained, not boltz2's constant |
| `NO_CONFIDENCE_HEAD` | empty since 2026-09-25 | Branch kept for the next head-less port |

Sources: [model_config.py](src/alphafold3/model/model_config.py#L155-L197)

## The Offline Converter Registry

`CONVERTERS` maps the same names to `convert_<model>_weights` entry points via a `_ENTRY_POINTS` table. The mapping is deliberately shared where the architecture allows: `openbind0` reuses `openfold3`'s module (the converter "refuses a checkpoint that does not match the name asked for"), all six ESMFold2 releases share `convert_esmfold2_weights` (they differ only in trunk depth, which `derive_dims` reads), and `protenix1` reuses `protenix2`'s mapping with the entry point existing "to pin the NAME." Two names — `esmc` and `esm2` — are protein language models with separate graphs and their own loader, converted the same way but never part of `MODELS`.

Sources: [converters/__init__.py](converters/__init__.py#L11-L52)

Two engineering details make this registry safe to use from anywhere. First, `_Converters` is a dict subclass that imports lazily on first key access, because importing a converter pulls in `alphafold3` and numpy, and "reading the registry should not require the whole model to be importable." Second, when one function serves several names, `__missing__` inspects the signature and binds `model_name=<key>` with `functools.partial` — without this, converting any ESMFold2 variant would build the *base* model's graph and die in `check_variant_table` comparing the wrong row.

Sources: [converters/__init__.py](converters/__init__.py#L55-L91)

The CLI wrapper `converters/convert.py` completes the loop: `--model` is validated against `sorted(CONVERTERS)`, the checkpoint is fetched per `converters/sources.py` when omitted, and the converter writes exactly one `<model>.bin.zst` per model into `--out` — which is what `run_alphafold.py --model <name> --model_dir <dir>` loads, and what gets published to Hugging Face "so that a normal run never touches torch or a 2 GB checkpoint."

Sources: [convert.py](converters/convert.py#L1-L14), [convert.py](converters/convert.py#L58-L90)

> [!TIP]
> **Ordering trap in `make_model_config`**: the caller's `num_sampling_steps` must be assigned *after* `spec.configure(config)`, because the model spec sets its own sampler constants (ESMFold2's 14/15/68 steps, AF3's 200). An assignment made before is silently overwritten — and "a sweep at 5/15/60 steps then returns three IDENTICAL structures, which is how this was caught."

> [!TIP]
> **The `num_msa` clamp is a correctness guard, not a courtesy**: a JAX gather *clamps* out-of-range indices rather than raising, so `--num_msa=20000` against the 16384-row featurisation buffer would hand the trunk 3616 duplicates of the last padded row "and fold on quietly." The factory clamps to the buffer and prints why.

Sources: [config_factory.py](src/alphafold3/model/config_factory.py#L92-L125)

## Resolution Flow, End to End

Putting it together, one name resolves through four independent but name-keyed layers, and each layer fails differently: a missing config path raises loudly in the widener; a wrong sampler schedule fails *silently* and is guarded only by converter-side release checks; a wrong featurisation convention degrades quality invisibly; and a mismatched weight blob is refused by name/shape checks in the shared converters. This is why the registry comments repeatedly prefer verification ("read off each release's config.json, not guessed") and why parity tooling gets its own catalog pages.

```mermaid
flowchart LR
    N["--model chai1"] --> G["global_config.model = 'chai1'"]
    G --> B["forward branches: chai1 flags gate the graph"]
    N --> C["spec.configure: CHAI1_SETTINGS + sigma_max 80"]
    N --> FE["spec.featurise: circular_keys, chai_msa, std_conformers…"]
    N --> W["model_dir/chai1.bin.zst via CONVERTERS offline"]
    B --> RUN["model.apply(params, feat_batch)"]
    C --> RUN
    FE --> RUN
    W --> RUN
    RUN --> OUT["prediction + confidence heads per NO_* tuples"]
```

Sources: [config_factory.py](src/alphafold3/model/config_factory.py#L72-L91), [model_registry.py](src/alphafold3/model/model_registry.py#L11-L17)

## Where to Go Next

The registry is the junction of several deeper topics. For how these names map to downloadable weights and license gates, see [Model Selection & Weights](3-model-selection-and-weights). For the graph the forward flags gate, see [Architecture Overview](6-architecture-overview), then [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer) and [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding) for the trunk and sampler these constants feed. For the offline side — how `CONVERTERS` remap vendor tensors and audit coverage — continue to [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping), [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage), and [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors). To extend the tables documented here, follow [Adding a New Model Guide](16-adding-a-new-model-guide), and for how featurisation conventions were verified against vendors, see [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code) and [Templates & Featurisation](21-templates-and-featurisation).