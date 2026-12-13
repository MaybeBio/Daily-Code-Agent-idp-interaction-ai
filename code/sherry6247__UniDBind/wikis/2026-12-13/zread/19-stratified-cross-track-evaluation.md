

This page explains how UniDBind evaluates a trained `MultiViewMoEModel` **per annotation track** rather than as one undifferentiated pool. The hybridDBRpred2024 benchmark mixes proteins whose DNA-binding annotations come from two different evidence systems — structure-annotated proteins (BioLip/UniProt) and disorder-annotated proteins (DisProt) — and these two populations differ systematically in biology and label noise. Reporting a single overall score would hide whether the model generalizes to one track at the expense of the other. The evaluation entry point is `mv_dbrpred/evaluate_hybrid.py`, which states its purpose in the module docstring: "Evaluate MultiViewMoEModel on hybridDBRpred2024 test split, stratified by structure vs disorder track."

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L1-L5), [readme.txt](datasets/readme.txt#L1-L12)

## Why Two Tracks Demand Separate Scoring

The two tracks are not just differently-sourced data — they use different label vocabularies that the loader unifies. The dataset README defines the encoding: in the **disorder track** (DisProt IDs), `0` = non-disordered, `1` = disordered DNA-binding, `2` = disordered but binding a non-DNA ligand; in the **structure track** (UniProt IDs), `0` = non-binding, `1` = DNA-binding, `2` = binding a non-DNA ligand. The code comments additionally mention digits `3/4` as disordered non-DNA-binding negatives in the disorder track.

Sources: [readme.txt](datasets/readme.txt#L1-L12), [data.py](mv_dbrpred/data.py#L164-L172)

| Dimension | Structure track | Disorder track |
|---|---|---|
| Protein ID source | UniProt (BioLip evidence) | DisProt |
| Positive class | digit `1` (DNA-binding) | digit `1` (disordered DNA-binding) |
| Negatives | `0`, and `2` (non-DNA ligand binding) | `0`, and `2/3/4` (non-DNA-binding disordered) |
| Extra annotation produced | SS/SASA privileged features (optional) | `disorder` vector (digits ≠ 0), training-only |

The unification rule that makes cross-track comparison valid lives in `_parse_labels`: **only digit `1` is positive for both tracks** — `y_res = (y_digits == 1)` — and a protein is positive at the protein level iff it has at least one positive residue. Every other digit collapses to negative. This means both tracks feed identical binary semantics into the same metric functions, so any score difference between tracks reflects genuine track difficulty, not encoding artifacts. On the disorder track, `_parse_labels` additionally derives a `disorder` vector (digits ≠ 0), but that is a privileged signal consumed during training (see [Privileged Information Distillation](14-privileged-information-distillation)), not during evaluation.

Sources: [data.py](mv_dbrpred/data.py#L164-L183)

## Track Provenance: How the Subset Tag Travels

Stratification is only possible because every protein carries a `subset` tag from the moment it is loaded. `HybridDBRpred2024._load_examples` iterates over the fixed list `["structure", "disorder"]` and looks for each track's annotation file — first a conventional `data_root/{subset}/{ds_split}/` layout, then falling back to the Kurgan hybridDBRpred2024 layout with the literal directory names `"Structure_annotated proteins"` and `"Disorder_annotatred proteins"` (including the original typos `sturcture_annotated_` / `annotatred`). Whatever path succeeds, `_parse_fasta` stamps each parsed example dict with `"subset": subset`.

Sources: [data.py](mv_dbrpred/data.py#L219-L258), [data.py](mv_dbrpred/data.py#L266-L291)

From there, the tag propagates mechanically through the batching pipeline. `__getitem__` includes `subset` in its returned dict; `collate_batch` collects per-sample tags into the `subsets` and `pids` lists; and the `Batch` dataclass carries both as metadata (`subset: Optional[list[str]]`, `pids: Optional[list[str]]`) that `.to(device)` passes through untouched, since they are plain Python lists, not tensors. A fallback default exists in the evaluator (`["structure"] * B` when a batch lacks tags), but with `HybridDBRpred2024` the tags are always present. The loader mechanics themselves are covered in depth in [Dataset Loader Internals](20-dataset-loader-internals).

Sources: [data.py](mv_dbrpred/data.py#L324-L388), [data.py](mv_dbrpred/data.py#L421-L443), [utils.py](mv_dbrpred/utils.py#L18-L54)

```mermaid
flowchart LR
    subgraph Provenance["Track provenance (data.py)"]
        S["Structure-annotated file<br/>UniProt / BioLip"] -- "subset='structure'" --> EX["examples list<br/>(pid, seq, labels, subset)"]
        D["Disorder-annotated file<br/>DisProt"] -- "subset='disorder'" --> EX
    end
    EX --> COL["collate_batch<br/>Batch.subset + Batch.pids"]
    COL --> CP["_collect_predictions<br/>sigmoid probs, mask applied"]
    CP --> ACC["Accumulator<br/>global arrays + subsets"]
    CP --> PS["per-sample residue arrays<br/>(pid, subset, masked)"]
    ACC --> EV["_evaluate_from_collected<br/>partition by subset"]
    PS --> EV
    EV --> O["overall_protein<br/>overall_residue"]
    EV --> ST["structure_protein / structure_residue<br/>disorder_protein / disorder_residue"]
```

## The Stratification Core: Partition, Then Score

The evaluation's central function, `_evaluate_from_collected`, implements stratification as a **partition-then-score** pattern. It receives a `col` dict produced by `_collect_predictions` containing pooled arrays (`prot_true`, `prot_prob`, `res_true`, `res_prob`), the parallel `subsets` list, and the per-sample residue arrays. It first computes `overall_protein` and `overall_residue` over everything pooled, then — for each of `["structure", "disorder"]` — selects the indices where `subsets[i] == subset` and computes four independent cells: `structure_protein`, `structure_residue`, `disorder_protein`, `disorder_residue`. Residue-level cells concatenate the per-sample masked arrays for the selected indices before scoring, so padded positions never contaminate the statistics.

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L36-L90), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L183-L210)

Each cell is scored by the same `_bin_metrics` function used everywhere else in the codebase, producing AUROC, AUPRC, accuracy, balanced accuracy, MCC, precision, F1, sensitivity (Sn), and specificity (Sp). Two defensive wrappers make the framework robust to degenerate strata: `_safe_auroc` and `_safe_auprc` return `None` (surfacing as `N/A` in the report) when a stratum happens to contain a single class — for example, if all proteins in a small split happen to be binding-positive. The identical partition logic also exists as `Accumulator.stratified_metrics` inside `metrics.py`, kept in sync as a reusable variant for other callers. The metric formulas themselves are the domain of [Residue And Protein Metrics](18-residue-and-protein-metrics).

Sources: [metrics.py](mv_dbrpred/metrics.py#L16-L33), [metrics.py](mv_dbrpred/metrics.py#L35-L103), [metrics.py](mv_dbrpred/metrics.py#L105-L138)

```mermaid
classDiagram
    class HybridDBRpred2024 {
        +examples: list[dict with subset]
        +__getitem__(idx) dict
    }
    class collate_batch {
        +subsets: list~str~
        +pids: list~str~
    }
    class Batch {
        +subset: Optional[list~str~]
        +pids: Optional[list~str~]
    }
    class Accumulator {
        +subsets: list~str~
        +add_protein(y_true, y_prob, subsets)
        +add_residue(y_true, y_prob, mask)
        +stratified_metrics(threshold)
    }
    class bin_metrics {
        +auroc, auprc, bacc, mcc
        +acc, precision, f1, sn, sp
    }
    HybridDBRpred2024 ..> collate_batch : feeds samples
    collate_batch --> Batch : builds
    Batch --> Accumulator : subset tags per batch
    Accumulator ..> bin_metrics : per stratum
```

## Threshold Calibration and Its Scope

Binarizing probabilities for ACC/MCC/F1/Sn/Sp requires a decision threshold, and the evaluator offers two modes. By default both levels use `0.5` (`--thr_prot`, `--thr_res`). With `--auto_thr_on_val`, the script runs a second inference pass over the validation split, and `_best_threshold` sweeps 99 candidate thresholds evenly spaced in `[0.01, 0.99]`, re-scoring with `_bin_metrics` at each point and keeping the threshold that maximizes MCC, independently for the protein level and the residue level. This guards against the well-known calibration drift where probability-optimal ranking (AUROC) and hard-decision quality (MCC) peak at different operating points.

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L168-L180), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L222-L232), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L278-L296)

> [!TIP]
> The auto-tuned thresholds are calibrated **globally, not per track**: one `thr_prot` and one `thr_res` are chosen on the pooled validation set and then applied unchanged to both the `structure` and `disorder` strata. If you need track-specific operating points, the exported per-track CSVs (described below) let you re-threshold offline without re-running inference.

## Reading the Output: Report Table and Artifacts

After inference, `main()` prints a single Markdown table with 11 columns — `Subset | Level | AUROC | AUPRC | BACC | MCC | ACC | Precision | F1 | Sn | Sp` — containing two `Overall` rows (Protein, Residue) followed by one row per stratified cell. The same content is serialized to `metrics_{split}.json` with a three-key structure: `thresholds` (the protein/residue thresholds actually used), `overall_protein` / `overall_residue`, and `stratified` (the four per-track cells). This JSON is the machine-readable source of truth for papers and result tracking.

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L298-L316), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L205-L210)

Beyond aggregate scores, `_save_predictions_by_subset` writes raw probabilities organized **by track**, enabling downstream cross-prediction analysis (e.g., how structure-track models behave on disordered regions — the benchmark README explicitly notes that label `2` residues are "used to assess cross-predictions"). Before writing, the function validates that `pids`, `subsets`, per-sample arrays, and protein arrays all have equal lengths, aborting with an explanatory reason in the manifest if not. The output layout is:

```
out_dir/
├── metrics_{split}.json
├── predictions_{split}_export.json
└── predictions/
    ├── structure/{split}/
    │   ├── {pid}_residue_prob.npy      # 1D float32, masked positions
    │   ├── {pid}_residue_true.npy      # 1D int64
    │   ├── protein_probs.csv           # pid,true,prob
    │   └── residue_probs.csv           # pid,res_index,true,prob
    └── disorder/{split}/               # same four artifacts
```

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L92-L165), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L318-L327), [readme.txt](datasets/readme.txt#L10-L12)

## Running the Evaluation

The CLI mirrors training-time configuration so the checkpoint reconstructs faithfully: `hidden_dim` is restored from the checkpoint's stored `args`, the BiLSTM refinement head is detected from state-dict key names via `infer_use_bilstm_refine`, and the ESM-2 embedding dimension is auto-inferred from a sample `.npy` via `resolve_esm2_dim`. The provided launcher script wires this together from the repo root.

| Parameter | Default | Role in stratified evaluation |
|---|---|---|
| `--checkpoint` | required | Model checkpoint; `args` restore `hidden_dim` |
| `--data_root` | required | Root containing both track annotation files |
| `--pssm_root` | `data_root` | PSSM location; **must match training-time path** |
| `--split` | `test` | Target split; `val` maps to `validation` files |
| `--out_dir` | `eval_results` | Destination for JSON metrics + per-track predictions |
| `--thr_prot` / `--thr_res` | `0.5` | Fixed decision thresholds per level |
| `--auto_thr_on_val` | off | MCC-maximizing threshold search on validation |
| `--num_experts` | `4` | MoE width; the repo script passes `14` to match the checkpoint |
| `--max_len` | `5500` | Sequence truncation ceiling |

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L212-L276), [utils.py](mv_dbrpred/utils.py#L80-L94), [run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L16-L20)

## Operational Pitfalls

Three failure modes are worth internalizing before trusting a results table. The script's own header comment documents the most dangerous one: if `--pssm_root` does not match the training-time PSSM location, `_find_pssm` silently returns nothing, PSSM features degrade to all-zero tensors, and metrics come out **plausibly wrong rather than loudly broken** — no exception, just degraded scores.

Sources: [run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L14-L15), [data.py](mv_dbrpred/data.py#L138-L160)

| Symptom | Root cause | Mitigation |
|---|---|---|
| Metrics plausible but low; no error raised | `pssm_root` mismatch → zero PSSM features | Match the path recorded in the checkpoint / `train_summary.json` |
| Stratified table missing one track | Track folder/file not found → `_load_examples` skips silently | Verify both `structure`/`disorder` annotation files exist |
| `N/A` in AUROC/AUPRC columns | Stratum has a single class | Expected behavior of the safe wrappers; check split composition |
| All stratified cells empty (`strat` = `{}`) | `subsets` list empty in collected results | Confirms batch tags were dropped; use `HybridDBRpred2024` + `collate_batch` |
| Wrong architecture / load warnings | `--num_experts` or dims differ from training | Align CLI flags with checkpoint args |

Sources: [data.py](mv_dbrpred/data.py#L228-L251), [metrics.py](mv_dbrpred/metrics.py#L16-L33), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L192-L193)

## Where This Fits

Stratified cross-track evaluation is the verification step that closes the loop on everything upstream: the fused multi-view features from [Architecture Overview](5-architecture-overview), the routing behavior described in [Mixture-of-Experts Routing](11-mixture-of-experts-routing), and the label semantics from [Dataset Format And Annotation Tracks](4-dataset-format-and-annotation-tracks). To continue: study the underlying metric definitions in [Residue And Protein Metrics](18-residue-and-protein-metrics), trace how the `subset` tag originates in [Dataset Loader Internals](20-dataset-loader-internals), or review full CLI/scripts usage in [Configuration And Scripts Reference](21-configuration-and-scripts-reference).
