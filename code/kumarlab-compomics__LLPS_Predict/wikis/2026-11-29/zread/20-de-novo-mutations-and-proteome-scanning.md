

This page documents LLPS_Predict's batch-scale applied analyses: scanning de novo mutation cohorts from the denovo-db database and scanning proteome-scale protein collections with the ensemble LLPS models. Both workflows share one scoring engine — the `EnsembleClassifier` fused sequence/structure model — and two scoring modes: a **delta-LLPS mutation score** (mutant propensity minus wild-type propensity) and a **raw LLPS score**. After working through the ClinVar analysis in [ClinVar Variant Impact Analysis](19-clinvar-variant-impact-analysis), this page shows how the same machinery generalizes to arbitrary variant tables and full-proteome screens. All experiment orchestration lives under `src/experiments/denovo_db/`, and the reusable scoring logic lives in `src/scripts/predict_delta_llps.py` and `src/utils/window.py`.

Sources: [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L1-L10), [README.md](/README.md#L57-L69)

## Scope: Two Cohorts, Two Scoring Modes

The `denovo_db` experiment directory implements a 2×2 analysis matrix. The two cohorts are derived from de novo DB: the **ssc** variant set (sample rows carry `ClinicalSignificance = Benign`, `PhenotypeList = control`, and `Label = 0.0`) and the parallel **not_ssc** cohort (`denovo_db_not_ssc`), each in its own CSV under `data/denovo_db/`. For each cohort, two scoring passes are available: `delta_llps` runs `predict_delta_llps.py` to compute mutant-vs-wild-type score differences, while `score` runs `test_ensemble.py` to compute raw LLPS propensity scores over the reference sequences. This gives you four shell launchers and four YAML configs — eight files total — covering the full experimental grid.

Sources: [denovo_db_ssc_mutations.csv](/data/denovo_db/denovo_db_ssc_mutations.csv#L1-L2), [denovo-db_1.8_ssc2_delta_llps.sh](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps.sh#L30-L35), [denovo-db_1.8_ssc2_score.sh](/src/experiments/denovo_db/denovo-db_1.8_ssc2_score.sh#L30-L35)

| Cohort launcher prefix | Dataset file | Delta-LLPS pass | Raw score pass |
|---|---|---|---|
| `denovo-db_1.8_ssc2` | `data/denovo_db/denovo_db_ssc_mutations_full.csv` | `*_ssc2_delta_llps.sh` → `predict_delta_llps.py` | `*_ssc2_score.sh` → `test_ensemble.py` |
| `denovo-db_1.8_not_ssc2` | `data/denovo_db/denovo_db_not_ssc_mutations_full.csv` | `*_not_ssc2_delta_llps.sh` → `predict_delta_llps.py` | `*_not_ssc2_score.sh` → `test_ensemble.py` |

Sources: [denovo-db_1.8_ssc2_delta_llps.sh](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps.sh#L31-L35), [denovo-db_1.8_ssc2_score.sh](/src/experiments/denovo_db/denovo-db_1.8_ssc2_score.sh#L31-L35), [denovo-db_1.8_ssc2_delta_llps_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps_config.yml#L7)

## End-to-End Pipeline Architecture

Both experiment families follow an identical orchestration pattern: a self-locating bash launcher resolves the repository root, creates `output/` and `logging/` directories, then invokes a Python scoring module with a YAML config plus CLI overrides. The launcher computes the project root by walking four directory levels up from its own path (`src/experiments/<name>/script.sh` → repo root), so the scripts can be run from anywhere. Every launcher redirects stdout/stderr into a per-experiment log file, making long batch runs auditable. The flowchart below shows how one launcher invocation fans out into model construction, scoring-mode branching, and CSV output; it assumes familiarity with the ensemble model from [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion).

```mermaid
flowchart TD
    A["Bash launcher<br/>denovo-db_1.8_*.sh"] --> B["Resolve repo root<br/>(4× dirname walk)"]
    B --> C["mkdir output/ + logging/"]
    C --> D{"Experiment variant"}
    D -->|delta_llps| E["python -m src.scripts.predict_delta_llps"]
    D -->|score| F["python -m src.scripts.test_ensemble"]
    E --> G["Read CSV columns:<br/>RefSequence / RefSaProtSeq<br/>AltSequence / AltSaProtSeq<br/>Protein_position"]
    F --> H["Read CSV columns:<br/>RefSequence / RefSaProtSeq"]
    G --> I["EnsembleClassifier<br/>esm2_650m + saprot_650m<br/>dim 1280, 1 layer, 4 heads"]
    H --> I
    I --> J{"mode: protein_level<br/>or region_level"}
    J -->|protein_level| K["compute_llps<br/>full-sequence forward pass"]
    J -->|region_level| L["compute_llps_window<br/>21-residue local scan"]
    K --> M["MutationScore =<br/>AltScore − RefScore"]
    L --> M
    M --> N["output/*.csv:<br/>MutationScore, RefScore, AltScore"]
    F --> O["output/*.csv:<br/>raw LLPS scores"]
    N --> P["logging/*.log"]
    O --> P
```

Sources: [denovo-db_1.8_ssc2_delta_llps.sh](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps.sh#L4-L35)

## The Delta-LLPS Mutation Score

The central quantity in this analysis is `MutationScore = AltScore − RefScore`, computed in `predict_delta_llps.py` for every row of the input table. For each mutation, the script loads the wild-type amino-acid sequence and its SaProt structure-aware sequence (columns `RefSequence`/`RefSaProtSeq`), the mutant equivalents (`AltSequence`/`AltSaProtSeq`), and the mutation position (`Protein_position`). It then runs the ensemble classifier on both sequence pairs and records the signed difference: a **positive** score means the mutation increases predicted LLPS propensity, a **negative** score means it decreases it. All three values (`MutationScore`, `RefScore`, `AltScore`) are written to the output CSV so downstream analyses can re-derive or filter on any of them.

Sources: [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L87-L107)

> [!TIP]
> The checkpoint is loaded with `strict=False` (`classifier.load_state_dict(checkpoint['model'], strict=False)`), so key mismatches between the checkpoint and the freshly constructed model are silently tolerated. If scores look wrong, first verify the `checkpoint_path` in your YAML matches the model you intend to use — the delta-LLPS configs use `ensemble_critical_region_h4_l1.pth`, while the raw-score configs use `ensemble_baseline_h4_l1.pth`.

Sources: [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L83-L85), [denovo-db_1.8_ssc2_delta_llps_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps_config.yml#L50), [denovo-db_1.8_ssc2_score_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_score_config.yml#L47)

### Scoring Modes: protein_level vs region_level

The `mode` config key selects between two granularities. In `protein_level` mode, `compute_llps()` embeds and scores each **entire** sequence — two forward passes per mutation (one WT, one Alt). In any other mode (the configs document `region_level` as the alternative), the script calls `compute_llps_window()`, which restricts attention to a **21-residue window** centered on the mutation site: it collects 21 shifted windows spanning positions `pos_aa − 10` through `pos_aa + 10`, scores each window with the ensemble model, and sums the sigmoid outputs. The position column is converted with `pos_aa − 1`, since `Protein_position` is 1-based but Python indexing is 0-based. Region-level scoring is dramatically more expensive per mutation but isolates the *local* sequence/structure context — the biologically relevant regime for phase-separation driving regions.

| Aspect | `protein_level` | `region_level` |
|---|---|---|
| Scoring call | `compute_llps(model, seq, saprot_seq)` | `compute_llps_window(model, seq, saprot_seq, pos_aa−1)` |
| Sequence scope | Full protein length | 21 windows of ≤21 residues around the site |
| Forward passes per sequence | 1 | 21 (summed via sigmoid) |
| Position column usage | Read but unused | `Protein_position − 1` as window center |
| Interpretation | Global propensity shift | Local context perturbation |
| Best suited for | Short proteins, whole-protein screens | Mutations near IDRs / critical regions |

Sources: [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L93-L101), [window.py](/src/utils/window.py#L129-L160), [window.py](/src/utils/window.py#L163-L182), [denovo-db_1.8_ssc2_delta_llps_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps_config.yml#L44-L45)

The window helpers in `src/utils/window.py` handle the two-sequence-format subtlety. Plain amino-acid windows are extracted as `sequence[pos−10 : pos+11]`, whereas **SaProt sequences interleave a structure token before every residue** (e.g., `MdEpDp...`), so the SaProt extractor doubles all offsets (`2*(pos−10) : 2*(pos+11)`) over a sequence of twice the length. Both extractors clamp at sequence boundaries, so mutations near the N- or C-termini simply produce shorter windows rather than crashing. This is the same window machinery that powers residue-level profiling in [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling) and the saturation scan in [Mutagenesis Delta-LLPS Scoring](14-mutagenesis-delta-llps-scoring).

Sources: [window.py](/src/utils/window.py#L6-L10), [window.py](/src/utils/window.py#L13-L46), [window.py](/src/utils/window.py#L49-L78)

> [!TIP]
> Note the aggregation asymmetry: `compute_llps_window()` **sums** the 21 sigmoid outputs rather than averaging them, while `compute_llps_mean()` provides the mean. If you compare region-level delta scores across proteins of different local context lengths, consider normalizing with `compute_llps_mean()`, whose docstring explicitly states it "can be used to normalize delta LLPS scores."

Sources: [window.py](/src/utils/window.py#L146-L160), [window.py](/src/utils/window.py#L185-L208)

## Configuration Anatomy

Each experiment pairs its shell launcher with a YAML config that serves as the single source of truth for data columns, encoder selection, architecture hyperparameters, and output paths. The CLI contract makes every scalar overridable at invocation time: any `--data_path`, `--score_path`, or `--dropout` argument supplied on the command line replaces the YAML value through a dictionary merge, while `--config` itself is excluded from the merge. The model stanza selects the two frozen backbone encoders by short name (`esm2_650m`, `saprot_650m`) with an inline comment table documenting all nine supported encoders and their embedding shapes.

Sources: [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L26-L49), [denovo-db_1.8_ssc2_delta_llps_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps_config.yml#L17-L36)

| Config key (delta-LLPS) | Value in `denovo-db_1.8_ssc2_delta_llps_config.yml` | Purpose |
|---|---|---|
| `data_path` | `data/denovo_db/denovo_db_ssc_mutations_full.csv` | Input variant table (overridable via CLI) |
| `ref_column1` / `ref_column2` | `RefSequence` / `RefSaProtSeq` | WT amino-acid and structure-aware sequences |
| `alt_column1` / `alt_column2` | `AltSequence` / `AltSaProtSeq` | Mutant sequences |
| `position_column` | `Protein_position` | 1-based mutation site |
| `sqn_embed_model1` / `model2` | `esm2_650m` / `saprot_650m` | Frozen sequence + structure encoders |
| `sqn_embed_dim` | `1280` | Shared embedding width for fusion |
| `n_layer` / `n_head` / `feedforward_dim` | `1` / `4` / `1280` | Downstream transformer head |
| `sqn_embed_load_local` | `True` | Load HF checkpoints from local cache |
| `dropout` | `0.6` | Attention-layer dropout config |
| `mode` | `protein_level` | Scoring granularity (`protein_level` or `region_level`) |
| `checkpoint_path` | `checkpoints/trained_models/ensemble_critical_region_h4_l1.pth` | Trained weights |
| `score_path` | `src/experiments/denovo_db/output/..._delta_llps.csv` | Result CSV |

Sources: [denovo-db_1.8_ssc2_delta_llps_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps_config.yml#L7-L51)

The raw-score variant differs in two structural ways: its config maps only `sqn_column1`/`sqn_column2` to the reference sequence columns plus a `label_column`, and it pins `batch_size: 1` for the `test_ensemble.py` loop — consistent with the per-row iteration the delta script implements. Foundation-model weights are fetched once via `checkpoints/download_ckpts.sh` and cached, which is why `sqn_embed_load_local: True` is safe on subsequent runs.

Sources: [denovo-db_1.8_ssc2_score_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_score_config.yml#L7-L48), [README.md](/README.md#L19-L32)

## Dataset Schema and Output Contract

The repository ships trimmed sample CSVs (`denovo_db_ssc_mutations.csv`, 1,658 data rows; `denovo_db_not_ssc_mutations.csv`) that reveal the *final assembled* schema — the shell launchers point at the `*_full.csv` versions from the [full dataset download](https://drive.google.com/drive/folders/15QyVr6sMXyDO3L4jhZ0dn56vjVkGgS5S?usp=drive_link). The sample header shows how variant metadata (source cohort, gene identifiers, VCF alleles, protein position, amino-acid change, label) is joined with computed scores: `DeltaLLPS`, `Ref_Ensemble`, `CriticalRegion`, and `Alt_Ensemble`, plus `Ref_Ensemble_PS_Self` and `Ref_Ensemble_PS_Part`, which align with the second-step driver/partner checkpoints described in the README — evidence that the delta-LLPS output columns are merged back into the variant table to build the publication-ready dataset.

Sources: [denovo_db_ssc_mutations.csv](/data/denovo_db/denovo_db_ssc_mutations.csv#L1-L3), [README.md](/README.md#L57-L69), [README.md](/README.md#L26-L32)

| Column group | Columns | Producer |
|---|---|---|
| Variant metadata | `Source`, `GeneID`, `GeneSymbol`, `ClinicalSignificance`, `PhenotypeList`, `ReferenceAlleleVCF`, `AlternateAlleleVCF`, `Length`, `Protein_position`, `Ref`, `Alt`, `Label` | Upstream denovo-db preprocessing |
| Model inputs | `RefSequence`, `RefSaProtSeq`, `AltSequence`, `AltSaProtSeq` | Sequence/SaProt expansion step |
| Delta-LLPS output | `MutationScore`, `RefScore`, `AltScore` (standalone CSV); `DeltaLLPS` when merged | `predict_delta_llps.py` |
| Protein-level scores | `Ref_Ensemble`, `Ref_Ensemble_PS_Self`, `Ref_Ensemble_PS_Part` | `test_ensemble.py` + driver/partner checkpoints |
| Residue-level profile | `CriticalRegion` | Critical-region window profiling |

Sources: [denovo_db_ssc_mutations.csv](/data/denovo_db/denovo_db_ssc_mutations.csv#L1-L2), [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L106-L107), [README.md](/README.md#L26-L32)

## Running the de novo DB Experiments

The operational sequence is deliberately thin: prepare data, download checkpoints, execute launchers. The launchers are idempotent — they recreate output/logging directories if absent and overwrite result CSVs on each run. Because the model and both frozen encoders run per-row on GPU (device auto-selected via `cuda if torch.cuda.is_available()`), batch throughput is bounded by one sequence per iteration, so expect the `_full` tables (thousands of rows) to take appreciable time; the `tqdm` progress bar and per-experiment log file give live visibility.

```mermaid
flowchart LR
    S1["1. Download full datasets<br/>(Google Drive) → data/denovo_db/*_full.csv"] --> S2["2. Run ./checkpoints/download_ckpts.sh<br/>→ trained_models/*.pth"]
    S2 --> S3["3. Execute launcher, e.g.<br/>src/experiments/denovo_db/<br/>denovo-db_1.8_ssc2_delta_llps.sh"]
    S3 --> S4["4. Inspect output/*.csv<br/>MutationScore / RefScore / AltScore"]
    S4 --> S5["5. Repeat for score + not_ssc2 variants<br/>to complete the 2×2 matrix"]
```

Sources: [denovo-db_1.8_ssc2_delta_llps.sh](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps.sh#L18-L35), [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L62), [README.md](/README.md#L19-L32)

When reproducing the runs manually rather than via launchers, watch for these verified pitfalls:

| Symptom | Root cause (verified in code) | Fix |
|---|---|---|
| `KeyError` on sequence columns | Input CSV lacks `RefSaProtSeq`-style columns | Use the `*_full.csv` download; rename or remap via `*_column*` config keys |
| Scores don't match expectations | Wrong checkpoint for the mode | `delta_llps` configs expect `ensemble_critical_region_h4_l1.pth`; `score` configs expect `ensemble_baseline_h4_l1.pth` |
| HuggingFace fetch failure offline | `sqn_embed_load_local: True` without a populated cache | Run once with `True → False` to populate the cache, then restore (tutorial documents this pattern) |
| Module-not-found when copying commands | The `predict_delta_llps.py` docstring says `predict_mutation`, but the real module is `src.scripts.predict_delta_llps` | Always copy the invocation from the `.sh` launchers |

Sources: [denovo-db_1.8_ssc2_delta_llps_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps_config.yml#L7-L12), [denovo-db_1.8_ssc2_delta_llps_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps_config.yml#L50), [denovo-db_1.8_ssc2_score_config.yml](/src/experiments/denovo_db/denovo-db_1.8_ssc2_score_config.yml#L47-L48), [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L5-L8), [denovo-db_1.8_ssc2_delta_llps.sh](/src/experiments/denovo_db/denovo-db_1.8_ssc2_delta_llps.sh#L31-L35)

## Human Proteome Scanning

The proteome-scale counterpart ships as `data/human_proteome/Human_Proteome.csv` inside the full dataset download — the README explicitly reserves the `human_proteome` slot in the data directory alongside `denovo_db` and `clinvar`. Two entry points cover proteome scanning. For **batch scoring**, the scripts are deliberately dataset-agnostic: `predict_delta_llps.py` and `test_ensemble.py` accept `--data_path` on the command line, so a proteome-wide candidate-mutation table with the required `RefSequence`/`RefSaProtSeq`/`AltSequence`/`AltSaProtSeq`/`Protein_position` columns can be scanned by pointing a copy of the YAML config at the proteome CSV — no code changes required. For **interactive per-protein scoring**, the tutorial demonstrates the minimal loop: instantiate `get_llps_model('ensemble')`, then call `get_llps_score(model, sequence, saprotseq)` to obtain a whole-protein propensity (0.93 for the demo protein), with `ensemble_driver` and `ensemble_partner` variants available for the second-step homotypic-driver and partner scores.

Sources: [README.md](/README.md#L57-L69), [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L26-L40), [tutorial.ipynb](/src/notebooks/tutorial.ipynb#L429-L442), [tutorial.ipynb](/src/notebooks/tutorial.ipynb#L470-L543)

A practical proteome-scan strategy combines the three tiers of the scoring API by cost: `compute_llps()` for a single-pass screen of every protein, `compute_llps_window()`/`compute_critical_region()` to localize high-scoring segments once candidates are found, and `compute_mutagenesis()` for the full 20-amino-acid saturation heatmap on priority regions (the tutorial plots this as a `(sequence_length, 20)` heatmap with a diverging colormap). This cascade — cheap global scores first, expensive residue-level scans only on hits — mirrors how the denovo-db experiments pair protein-level `score` passes with region-level `delta_llps` passes.

Sources: [window.py](/src/utils/window.py#L163-L182), [window.py](/src/utils/window.py#L211-L242), [tutorial.ipynb](/src/notebooks/tutorial.ipynb#L1016-L1029)

## Where to Go Next

This page closes the Applied Analyses track. To understand *why* the ensemble consumes `RefSequence` + `RefSaProtSeq` pairs, read [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion) and [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences); for the window mechanics behind region-level scoring, see [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling); for how the raw-score pass is evaluated, consult [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops). To compare these findings with disease-variant results, revisit [ClinVar Variant Impact Analysis](19-clinvar-variant-impact-analysis), or return to the entry point at [Overview](1-overview).