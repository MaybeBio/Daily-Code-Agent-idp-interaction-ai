

Every ported model in this repository starts as a foreign PyTorch checkpoint and ends as a Haiku parameter blob. Between those two states sits a question that no training run, fold gate, or confidence score can answer on its own: **did every trained tensor actually make it into the graph?** This page explains the two audit tools that answer it — `dev/audit_coverage.py` (checkpoint → converter, the "L0" gate) and `dev/audit_published.py` (blob → graph, the publish gate) — the value-matching machinery that makes the checkpoint audit exact despite fused tensors, and the triage discipline that turns a list of unmapped keys into real fixes. It sits in the Weight Engineering track, after [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage) and before [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code).

Sources: [audit_coverage.py](dev/audit_coverage.py#L11-L37), [audit_published.py](dev/audit_published.py#L1-L27), [README.md](converters/README.md#L139-L156)

## The Two Directions of Weight Coverage

Coverage has two directions, and they fail in opposite ways. The direction Haiku already guards is *a parameter the graph wants that the blob lacks* — that raises at `apply()` time, so it needs no dedicated tool. The direction that historically leaked silently is the one this page's audit checks: *a trained tensor in the checkpoint that the graph has no slot for*. Stock AF3 creates its norms with `create_offset=False` and its Linears with `use_bias=False`, so wherever a ported family added an offset or a bias, the converter simply never asks for the key and nothing anywhere fires. The canonical casualty was protenix2's `distogram_head.linear.bias`: `hm.Linear` defaulted to `use_bias=False`, the converter never requested the key, and no gate could see it — because the distogram feeds no structure.

Sources: [audit_coverage.py](dev/audit_coverage.py#L11-L24), [README.md](converters/README.md#L139-L146)

A third direction was retired on purpose: a shape manifest once recorded, beside each blob, the parameters the graph *should* ask for, so a graph param missing from the blob could be audited too. It was removed because it never once fired across twenty converted models — Haiku fails on a missing parameter anyway, just less legibly — and its removal temporarily broke `audit_published.py`, a story told later on this page.

```mermaid
flowchart LR
    subgraph CKPT["Native checkpoint (torch)"]
        T1["trained tensors"]
    end
    subgraph CONV["Converter mapper"]
        M["name map + fusions"]
    end
    subgraph BLOB["Published blob (.bin.zst)"]
        B["scope/name records"]
    end
    subgraph GRAPH["AF3 haiku graph"]
        G["init-traced params"]
    end
    T1 -->|audited here:<br/>never read?| M
    M --> B
    B -->|guarded by haiku:<br/>raises at apply| G
    G -.->|ex-manifest,<br/>removed: never fired| B
```

| Direction | Failure mode | Detected by | Status |
|---|---|---|---|
| Blob lacks a graph parameter | crash at `apply()` | Haiku itself | guarded, no tool needed |
| Checkpoint tensor has no graph slot | **silent weight loss** | `dev/audit_coverage.py` (L0) | the audited direction |
| Graph param shape vs blob shape | silent wrong-width run | `dev/audit_published.py --apply` | publish gate (see below) |

Sources: [audit_coverage.py](dev/audit_coverage.py#L15-L37), [README.md](converters/README.md#L139-L146), [audit_published.py](dev/audit_published.py#L5-L11)

The discipline is borrowed, not invented: an independent Protenix port (`chlee19990109-cloud/ColabFold`, branch `colabfold2-protenix-proof` by ChoongHwanLee) asserts every one of its 4174 source tensors is consumed exactly once. That is the bar these audits formalize, and the README instructs running both directions on every new converter.

Sources: [audit_coverage.py](dev/audit_coverage.py#L26-L28), [README.md](converters/README.md#L228-L231)

## How the Checkpoint Audit Works

The core problem is attribution: for each of thousands of checkpoint keys, determine whether the converter ever read it. The solution is a two-pass design. First, the state dict is wrapped in a `_Watched` dict whose `__getitem__` and `__contains__` record every key addressed *by name* while the converter runs against it. Keys recorded this way are accounted for. Everything else becomes a candidate for the value pass. The wrapper also flags `items()`/`keys()` calls as scans, because two converters — `protenix2._p_atom_transformer` and `opendde` at its atom encoder — enumerate the whole dict instead of indexing, and a scan cannot be attributed key-by-key.

Sources: [audit_coverage.py](dev/audit_coverage.py#L30-L36), [audit_coverage.py](dev/audit_coverage.py#L51-L73)

For scanned (or merely unread) keys, the second pass resolves by **value**: every converted leaf is indexed by element count into `{n_elements: [sorted-value arrays]}`, and a checkpoint tensor whose sorted elements appear in some converted array counts as consumed. This is exact rather than an over-count, and it is what lets the report distinguish `never read` from `read`. The index is keyed by size so each comparison is a handful of candidates, not a scan of the whole tree.

Sources: [audit_coverage.py](dev/audit_coverage.py#L33-L36), [audit_coverage.py](dev/audit_coverage.py#L76-L101), [audit_coverage.py](dev/audit_coverage.py#L138-L152)

The hard part is that "appears verbatim" is the wrong question, because three fusion idioms in this codebase hide a source tensor inside a bigger converted array:

```mermaid
flowchart TD
    V["Checkpoint tensor (sorted values)"] --> IDX{"Value index lookup<br/>by element count"}
    IDX -->|"exact leaf match"| HIT["consumed"]
    IDX -->|"leaf slice: layer_stack axis ≤ 64<br/>(per-block weights)"| HIT
    IDX -->|"half: concat_ab [a&#124;b] along last axis<br/>(SwiGLU transitions)"| HIT
    IDX -->|"stride: interleave_ab even/odd columns<br/>(triangle multiplication a/b)"| HIT
    IDX -->|"nested: stack_super (n_super, per_super, ...)<br/>walked two levels deep"| HIT
    IDX -->|"no match anywhere"| MISS["candidate unmapped"]
```

A whole-leaf comparison misses all three fusions, so `add_all` indexes both `concat_ab` halves (a and b concatenated along the last axis), both `interleave_ab` strides (even/odd output columns), and every slice of a `layer_stack` whose leading axis is at most 64. The recursive `walk` descends two leading-axis levels, not one, because openfold3/opendde stack their diffusion transformer as `(n_super, per_super, ...)` via `stack_super` — a one-level scan reports every one of those block weights as missing.

Sources: [audit_coverage.py](dev/audit_coverage.py#L91-L121), [README.md](converters/README.md#L157-L162), [common.py](converters/common.py#L246-L254)

Two structural special cases complete the picture. **chai1** ships five TorchScript archives rather than one state dict, so its loader returns `{component: state_dict}`; the audit detects this shape generically (every value is itself a dict of arrays), watches each component separately, and reports keys as `component.key` — without it, chai1 would have had no L0 gate at all. And **esmfold2** writes two artifacts: the main blob from `map_esmfold2_to_af3_graph` *and* a separate `<model>.lm.npz` from `language_model_shim` (the ESM-C pair shim runs as its own graph, 40 MB against the blob's 800). Auditing the blob mapper alone called those 10 tensors unaccounted for, so a converter declares extra artifacts by name in `AUDIT_EXTRA` and the audit merges them into the converted tree.

Sources: [audit_coverage.py](dev/audit_coverage.py#L155-L156), [audit_coverage.py](dev/audit_coverage.py#L282-L321)

> [!TIP]
> The value pass is exact, not fuzzy: `np.array_equal` on sorted ravelled arrays, bucketed by size. This is why a *sliced* fused projection (an arbitrary column range) still reports as missing — the tool proves a tensor does not appear verbatim, not that it matters. Every hit needs human triage.

## Running the Audit

The audit runs from the repository root on CPU against a local checkpoint; no GPU and no CI. Exit code 1 means at least one unexplained unmapped tensor.

```bash
PYTHONPATH=src:. ~/venv/bin/python dev/audit_coverage.py protenix2 [--checkpoint PATH] [--verbose]
```

Sources: [README.md](converters/README.md#L148-L155), [README.md](dev/README.md#L26-L36)

Coverage is driven by two module-level registries. `_LOADERS` maps each model to `(module, loader, default checkpoint)`; `_MAPPERS` names the converter function to run. The protenix family shares one loader/converter with per-model checkpoints; the esmfold2 family shares one loader and mapper across four variants; `intellifold2`, `boltz2`, and `opendde` load plain state dicts via `_plain_load` (torch → numpy, unwrapping `model`/`state_dict`/`ema_state_dict` and stripping the DDP `module.` prefix).

| Model | Loader module | Mapper (`_MAPPERS`) |
|---|---|---|
| `protenix2`, `protenix1` | `protenix2.load_protenix_checkpoint` | `map_protenix2_to_af3` |
| `mol1` | `mol1.load_protenix_checkpoint` | `map_mol1_to_af3` |
| `openfold3`, `openbind0` | `openfold3.load_of3_checkpoint` | `map_openfold3_to_af3` |
| `rosettafold3` | `rosettafold3.load_rf3_checkpoint` | `map_rosettafold3_to_af3` |
| `intellifold2` | plain `torch.load` | `map_intellifold2_to_af3` |
| `boltz2` | plain `torch.load` | `map_boltz2_to_af3` |
| `opendde` | plain `torch.load` | `convert_opendde` |
| `chai1` | `chai1.load_chai1` (directory of 5 archives) | `map_chai1_to_af3` |
| `esmfold2`, `esmfold2_fast`, `esmfold2_lm600m`, `esmfold2_lm300m` | `esmfold2.load_esmfold2_checkpoint` | `map_esmfold2_to_af3_graph` |

Sources: [audit_coverage.py](dev/audit_coverage.py#L155-L215), [audit_coverage.py](dev/audit_coverage.py#L218-L236)

Three registration lessons are encoded directly in the tool's comments. Listing a model in `_LOADERS` is mandatory: five of six protenix models and `esmfold2_lm300m` were once absent, and the audit silently skipped them — "list every model, or the audit silently skips it." A model absent from `_LOADERS` gets a `SystemExit` explaining that there is nothing to audit at L0 (alphafold3 and the af2 pair are n/a by construction; alphafold3's parameters ship in AF3's own format) rather than a bare `KeyError` traceback. And the esmfold2 hub-cache fallback path is pinned through `esmfold2_dumps.checkpoint_dir` rather than `sorted(snapshots)[-1]`, because a different published model line once sorted last and killed L0 with `KeyError 'z_init_1.weight'`.

Sources: [audit_coverage.py](dev/audit_coverage.py#L159-L168), [audit_coverage.py](dev/audit_coverage.py#L191-L199), [audit_coverage.py](dev/audit_coverage.py#L248-L278)

`bioemu2`, `helixfold3`, and the ESM language-model towers are not registered in the audit; the towers are covered by their own layout test instead.

Sources: [README.md](converters/README.md#L152-L155), [README.md](converters/README.md#L87)

## Triage: The Four Recurring Outcomes

An audit run never ends with a clean bill — it ends with a list that needs *triage*. The tool proves a checkpoint tensor does not appear verbatim in any converted array; only the native forward pass can say whether that tensor mattered. Four outcomes recur:

| Verdict | Meaning | Recurring example |
|---|---|---|
| `duplicate` | The checkpoint carries the same weights twice; the converter reads one | openfold3's whole diffusion module twice — `diffusion_module.*` and `sample_diffusion.diffusion_module.*`, bit-identical; plus 8 tensors under `sample_diffusion.*` and `version_tensor` |
| `inert` | The unmapped value provably cannot change outputs | rosettafold3's 30 `ln_0.bias` and boltz2's 30 `*_proj_z.N.0.bias`: an offset on a LayerNorm feeding only an attention-logit projection adds one constant per key per head, and softmax is shift-invariant |
| `sliced` | A fused source projection cut into pieces by column — the tool's known false positive | opendde's `linear_no_bias_f` (128, 385) becomes ref_mask(1) + ref_element(128) + atom-name-chars(256); an arbitrary column range is not enumerable by the value index, so both instances report missing. Check the converter before believing a fused-projection hit |
| `real` | A trained tensor with no graph slot — must be fixed | the distogram biases and conditioner biases (table below) |

Sources: [README.md](converters/README.md#L164-L181)

A converter may also declare tensors it deliberately does not map via a module-level `DEAD_TENSORS` list — `(regex_pattern, reason)` pairs. The main loop matches each missing key against those patterns and splits the report into `explained` (deliberately unmapped, with reasons printed under `--verbose`) and `unexplained` (the count nobody has thought about — the number worth reporting, and the only one that fails the run). Verified non-gaps also land here in spirit: protenix2's `confidence_head.{lower,upper}_bins` turned out to be untrained bin edges matching AF3's 39 defaults, and boltz2's `bfactor_module.*` is out of scope (no B-factor head).

Sources: [audit_coverage.py](dev/audit_coverage.py#L324-L343), [README.md](converters/README.md#L196-L197)

## What the Audit Found

The 2026-09-04 sweep produced the table below — every `real` row is now fixed. The headline finding was structural: all four families lose a trained distogram bias through one shared cause. `half_logits` is built by `distogram_head.py`'s stock path with no bias, so protenix2, rosettafold3, boltz2, and opendde each dropped one. It is not small: protenix2's bias spans −2.05..+1.82, and since native adds `b + bᵀ`, `softmax(2b)` alone spreads 0.50 to 2e-4 across bins.

| Model | Tensor | Verdict |
|---|---|---|
| protenix2 | `distogram_head.linear.bias` (64) | **real** |
| rosettafold3 | `distogram_head.predictor.bias` (65) | **real** |
| boltz2 | `distogram_module.distogram.bias` (64) | **real** |
| opendde | `distogram_head.linear.bias` (96) | **real** |
| rosettafold3 | `atom_attention_encoder.process_s_trunk.0.bias` (384) | **real** |
| rosettafold3 | `atom_attention_encoder.process_z.0.bias` (128) | **real** |
| boltz2 | `single_conditioner.single_embed.bias` (768) | **real** |
| rosettafold3 | `to_r_update.0.bias` (128) | cosmetic: a constant added to every atom's position update is a rigid translation |
| rosettafold3 / boltz2 | 30 × `ln_0.bias` / `*_proj_z.N.0.bias` | inert (softmax shift) |
| protenix2 | `confidence_head.{lower,upper}_bins` | not trained (bin edges match AF3's 39 defaults) |
| boltz2 | `bfactor_module.*` | out of scope: no B-factor head |
| openfold3 | 8 under `sample_diffusion.*` + `version_tensor` | duplicate |
| opendde | 2 × `linear_no_bias_f` (128, 385) | sliced (known false positive) |
| intellifold2 | — | **0 unmapped** |

Sources: [README.md](converters/README.md#L182-L201)

> [!TIP]
> Blast radius explains why parity gates never caught any of this: the distogram bias affects only distogram outputs and `contact_probs` — diffusion never reads these logits. Coverage auditing is not redundant with numerical parity; it covers the weight pathways parity cannot reach.

Re-running after the fixes shows the residues are exactly the benign ones: protenix2 3 → 2, rosettafold3 37 → 33, boltz2 37 → 35, opendde 5 → 4. Two of the fixes also required reading the **native forward pass**, not just tensor names. The AF3 graph symmetrises *after* the distogram linear, passing the bias through twice; protenix2 and opendde symmetrise after the linear too, so their bias maps straight across — but rosettafold3 and boltz2 symmetrise the pair features *first*, so their bias enters once and the converter must halve it. Name-matching alone would have gotten two of the four wrong by a factor of two.

Sources: [README.md](converters/README.md#L202-L226)

A deployment lesson accompanies the fixes: the `converters/` package builds published blobs, but at the time the ColabDesign2 oracles converted in-process through `colabdesign2/af3/converters/`. Patching only this directory left every gate running the old conversion and reporting a pass — the isolation that finally caught it read `distogram bias absmax 0.000`. Patch each copy separately; do not copy one over the other.

Sources: [README.md](converters/README.md#L212-L219)

## The Publish Gate: `audit_published.py`

The checkpoint audit closes one loop; the other closes blob-to-graph. `dev/audit_published.py` runs over every converted blob in `~/ported` before upload — its docstring says **RUN THIS BEFORE EVERY PUBLISH** — and performs two checks. `records/sorted` verifies the blob's records are scope/name-sorted: `write_params_blob` sorts, so an unsorted blob was not written by it. The decisive check is `applies`: does the blob supply *exactly* what the graph asks for, scope by scope and name by name?

Sources: [audit_published.py](dev/audit_published.py#L1-L11), [audit_published.py](dev/audit_published.py#L42-L68), [common.py](converters/common.py#L50-L86)

The `applies` check is deliberately *not* a full `hk.transform(...).apply` on a real batch — a bare apply raises `TracerArrayConversionError` for every model here (the batch carries non-array fields that `AF3Runner.predict` handles), so that check would report a property of the harness, not of the blob. Instead it builds the same canonical batch `fold_check` uses (`parse_ca` of `~/6MRR.pdb`), runs `jax.eval_shape` on the model's init trace to get the parameter tree the graph *wants*, and set-compares it against the blob's `scope/name` keys. A graph param absent from the blob returns `FAILS: N wanted but absent`; blob keys the graph never asks for return `extra: N in blob the graph never asks for`. Anything failing — including exceptions, which are caught and reported rather than raised — makes the verdict **NOT SAFE TO PUBLISH** and exits 1.

Sources: [audit_published.py](dev/audit_published.py#L71-L115), [audit_published.py](dev/audit_published.py#L137-L149)

This gate has a war story that justifies its existence. When the shape manifests were removed (for never firing, as described above), `audit_published.py` imported the deleted `converters.shapes` and raised `ImportError` before doing anything — and nobody noticed because nothing invoked it. **That cost five models**: on 2026-09-16 a user reported "the opendde weights are broken," and opendde, boltz2, chai1, esmfold2, and esmfold2_fast all had published blobs predating a graph change (opendde's single-cond LayerNorm widened 831 → 833, boltz2 gained cyclic conditioning, chai1 gained a structure single projection, esmfold2's confidence re-embed widened 447 → 451). Every one would have been caught by `--apply`, which is the check that survived. Earlier, chai1 and protenix2 shipped a diffusion conditioning projection at the wrong width for two commits because the verdict only looked at the manifest — a converter-vs-blob check that cannot see what the *graph* asks for.

Sources: [audit_published.py](dev/audit_published.py#L12-L27), [audit_published.py](dev/audit_published.py#L137-L144)

One category exception is explicit: ESM-C blobs are weights artifacts but not AF3 models — the tower ESMFold2 conditions on, with its own loader, blob layout, no `ModelSpec`, and no canonical batch. The audit reports them with a `not an AF3 model` stamp and leaves them out of the verdict rather than producing a table of category errors.

Sources: [audit_published.py](dev/audit_published.py#L52-L61)

```mermaid
flowchart LR
    subgraph WRITE["At conversion time"]
        CW["converters.<model>.py"] --> WP["write_params_blob<br/>(sorts records, stamps __meta__)"]
        WP --> ZS["Refuses X / X_1 zero-sibling pairs<br/>_check_no_dead_sibling"]
        ZS --> BLOB["&lt;model&gt;.bin.zst"]
    end
    subgraph L0["At audit time (audit_coverage.py)"]
        CK["native .pt"] --> W["_Watched wrap"]
        W --> MAP["_MAPPERS fn"]
        MAP --> P["params tree (+ AUDIT_EXTRA)"]
        P --> VI["_value_index"]
        VI --> REP["unexplained count → exit code"]
    end
    subgraph PUB["Before publish (audit_published.py --apply)"]
        BLOB --> RB["read_blob"]
        RB --> CMP{"set compare vs<br/>eval_shape(init) tree"}
        CMP -->|exact| OK["safe to publish"]
        CMP -->|diff| BAD["NOT SAFE TO PUBLISH"]
    end
```

## Known Limits and the Road Ahead

The audit has documented blind spots rather than hidden ones. Scanned converters are resolved by value, which is exact for whole tensors but cannot enumerate arbitrary column slices — the `sliced` false positive class. The value index caps its fusion walks at two nesting levels and a leading axis of 64, tuned to the stackers this codebase actually uses. And the strongest available check is still absent: round-tripping the state dict through the *native* model (`load_state_dict` → 0 missing / 0 unexpected), which would distinguish a tensor this port drops from one the vendor's own code ignores — without it, a dead tensor left by an older training run reads as a gap.

Sources: [audit_coverage.py](dev/audit_coverage.py#L30-L37), [README.md](converters/README.md#L164-L181), [README.md](converters/README.md#L232-L237)

A complementary guard lives at write time rather than audit time: `_check_no_dead_sibling` in `common.py` refuses a blob where one member of a Haiku `X` / `X_1` pair is all zeros and the other is not. That belief — which sibling the forward reads — is a property of the graph, not the checkpoint, and it changed under opendde once: the discarded atom-pair call stopped creating `_1`, the diffusion encoder silently moved onto zero-filled base params, and four of five atom-pair terms stopped contributing (0.464 Å/atom on a 0.0054 Å/atom step) with "0 unmapped" reported, because both names were present and the loader was satisfied.

Sources: [common.py](converters/common.py#L89-L137)

## Where to Go Next

- To see where these gates sit among the numerical harnesses, read [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code) — coverage auditing is L0; the parity matrix starts where numbers do.
- To follow a tensor from checkpoint to graph slot, read [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) (the `_MAPPERS` implementations) and [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage) (the storage rewrite the publish gate runs after).
- To register a new model in `_LOADERS`/`_MAPPERS` so L0 never silently skips it, follow [Adding a New Model Guide](16-adding-a-new-model-guide).
