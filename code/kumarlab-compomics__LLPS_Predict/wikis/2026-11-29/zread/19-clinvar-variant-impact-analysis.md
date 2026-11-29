

This page documents the ClinVar experiment within LLPS_Predict: a systematic evaluation of whether predicted liquid–liquid phase separation (LLPS) propensity can discriminate clinically annotated variants. The experiment ships as two complementary pipelines under `src/experiments/clinvar/` — an **absolute scoring** pipeline that measures each variant's LLPS probability, and a **delta-LLPS** pipeline that measures the *shift* in LLPS propensity caused by each mutation. Both operate on the same ClinVar mutation table and both reuse the frozen ensemble classifier machinery described in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion).

Sources: [ClinVar_Likely_Pathogenic_Benign_score.sh](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_score.sh#L31-L35), [ClinVar_Likely_Pathogenic_Benign_delta_llps.sh](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps.sh#L31-L35)

## Why Two Readouts: Absolute Scores vs Delta Scores

The experiment's guiding question — *does phase-separation propensity correlate with clinical severity?* — is answered with two orthogonal measurements. The absolute pipeline feeds each variant's sequence (labeled pathogenic/benign via `Label`) through the test loop and records the raw LLPS probability, enabling a direct distributional comparison between ClinVar classes. The delta pipeline instead pairs each variant with its wild-type reference and computes `MutationScore = LLPS(alternate) − LLPS(reference)`, isolating the *causal effect* of the single-residue substitution from the baseline phase behavior of the host protein. A protein can be intrinsically LLPS-prone regardless of mutation; the delta formulation corrects for this confound.

```mermaid
flowchart LR
    subgraph Input["ClinVar_mutations_full.csv"]
        REF["RefSequence<br/>RefSaProtSeq"]
        ALT["AltSequence<br/>AltSaProtSeq"]
        POS["Position"]
        LAB["Sequence / SaProtSeq / Label"]
    end
    subgraph P1["Pipeline 1: Absolute Scoring"]
        A1["LLPSDatasetPair"] --> A2["predict()"]
    end
    subgraph P2["Pipeline 2: Delta-LLPS Scoring"]
        B1["row-wise loop"] --> B2{"mode"}
        B2 -->|protein_level| B3["compute_llps"]
        B2 -->|region_level| B4["compute_llps_window"]
        B3 --> B5["Alt − Ref"]
        B4 --> B5
    end
    LAB --> A1
    REF --> B1
    ALT --> B1
    POS --> B4
    A2 --> O1["ClinVar_mutations_full_score.csv<br/>Sequence, Label, Prediction"]
    B5 --> O2["ClinVar_mutations_full_delta_llps.csv<br/>MutationScore, RefScore, AltScore"]
```

Sources: [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L87-L107), [test_ensemble.py](/src/scripts/test_ensemble.py#L104-L120)

## Data Contract: The ClinVar Mutation Table

Both pipelines consume the same CSV file, `data/clinvar/ClinVar_mutations_full.csv` (a compact sample ships as `data/clinvar/ClinVar_mutations.csv`; the full dataset is distributed via the Google Drive link described in the README and must be placed under `data/clinvar/`). The table is deliberately dual-purpose: it carries wild-type/alternate pairs for delta computation *and* a flattened alternate view with ground-truth labels for direct scoring. Column names are not hardcoded into the scripts — they are declared per-experiment in YAML, which makes the contract explicit and extensible to re-curation.

| Column group | Columns | Consumed by | Role |
|---|---|---|---|
| Reference pair | `RefSequence`, `RefSaProtSeq` | delta pipeline | Wild-type amino acid sequence + structure-aware 3Di sequence |
| Alternate pair | `AltSequence`, `AltSaProtSeq` | delta pipeline | Mutant amino acid sequence + 3Di sequence |
| Localization | `Position` | delta pipeline (region mode) | 1-based residue index of the substitution |
| Flattened variant | `Sequence`, `SaProtSeq` | absolute pipeline | Alternate sequence pair with `Label` ground truth |
| Clinical class | `Label` | absolute pipeline | Pathogenicity annotation (target for metrics) |

The dual-sequence design (plain + SaProt 3Di string) reflects the ensemble model's two-encoder input; the SaProt sequence format is detailed in [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences).

Sources: [ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml#L7-L12), [ClinVar_Likely_Pathogenic_Benign_score_config.yml](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_score_config.yml#L7-L10), [README.md](/README.md#L57-L69)

## Pipeline 1 — Absolute LLPS Propensity Scoring

The score pipeline reuses the standard ensemble test harness unchanged. The shell wrapper invokes `python -m src.scripts.test_ensemble` with the experiment config; the script constructs `LLPSDatasetPair` from the `Sequence` / `SaProtSeq` / `Label` columns, wraps it in a `DataLoader` (batch size 1, unshuffled to preserve row alignment), and instantiates `EnsembleClassifier` with **ESM2 650M** and **SaProt 650M** encoders, an embedding dimension of 1280, one transformer layer, four attention heads, and dropout 0.6. Weights load from `checkpoints/trained_models/ensemble_baseline_h4_l1.pth` — the first-step LLPS-vs-non-LLPS checkpoint fetched by the checkpoint download script — using `load_state_dict(..., strict=False)` so that only the classifier trunk is restored.

Inference runs through the shared `predict()` loop, which switches the model to eval mode, disables gradients, computes logits, and applies a sigmoid to yield probabilities per row. Results are persisted as a three-column CSV (`Sequence`, `Label`, `Prediction`), after which `classification_metrics` is called with a configurable threshold — so this pipeline doubles as a sanity check: ClinVar annotations serve as an *external* validation set for the frozen model.

Sources: [ClinVar_Likely_Pathogenic_Benign_score.sh](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_score.sh#L31-L35), [test_ensemble.py](/src/scripts/test_ensemble.py#L74-L97), [dataset_pair.py](/src/loaders/dataset_pair.py#L6-L45), [predictor.py](/src/utils/predictor.py#L7-L29), [download_ckpts.sh](/checkpoints/download_ckpts.sh#L36-L39)

## Pipeline 2 — Delta-LLPS Mutation Scoring

The delta pipeline is a bespoke script rather than a reused harness, because it needs *paired* forward passes per variant. `predict_delta_llps.py` iterates the CSV row-by-row with a `tqdm` progress bar, extracts the reference/alternate sequence pairs plus the variant position, scores both sequences, and writes the difference back into three output columns: `RefScore`, `AltScore`, and `MutationScore` (computed as `alt_prob − ref_prob`). It runs against the **critical-region** checkpoint `ensemble_critical_region_h4_l1.pth`, the residue-level head whose training is covered in [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling).

Scoring granularity is controlled by the `mode` key, which selects between two window-utility functions from `src/utils/window.py`:

| Mode | Function | Scope | Mechanics |
|---|---|---|---|
| `protein_level` (default) | `compute_llps` | Whole protein | Single sigmoid probability over the full sequence pair |
| `region_level` | `compute_llps_window` | 21-residue neighborhood | Sum of sigmoid probabilities over 21 overlapping 21-residue windows centered on the variant site |

The region-level mode exploits the sliding-window apparatus (`WINDOW_SIZE = 21`): `compute_llps_window` extracts windows at every offset within ±10 residues of the target, evaluates each through the model, and *sums* the sigmoid outputs. Because scores are summed rather than averaged, region-level `MutationScore` values are not confined to [0, 1] — a caveat when thresholding or comparing against protein-level scores. Note also the position convention: the script passes `pos_aa − 1`, converting the CSV's 1-based residue numbering to the utility's 0-based indexing — silent but essential for scoring the correct neighborhood.

> [!TIP]
> The two pipelines intentionally use *different* checkpoints: absolute scoring uses `ensemble_baseline_h4_l1.pth` (protein-level classifier) while delta scoring uses `ensemble_critical_region_h4_l1.pth` (residue-level head). Substituting one for the other will still execute — thanks to `strict=False` weight loading — but will silently score with mismatched heads.

Sources: [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L87-L104), [ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml#L41-L51), [window.py](/src/utils/window.py#L6-L10), [window.py](/src/utils/window.py#L129-L182)

## Configuration Reference

Both experiment configs follow the repository-wide pattern of YAML defaults with optional CLI overrides: every script parses `argparse` arguments and merges any non-`None` values into the loaded config dict before execution. The full option matrix relevant to ClinVar runs:

| Key | Score pipeline value | Delta pipeline value | Meaning |
|---|---|---|---|
| `sqn_embed_model1` / `sqn_embed_model2` | `esm2_650m` / `saprot_650m` | `esm2_650m` / `saprot_650m` | Sequence + structure encoder identifiers (9 options documented inline) |
| `sqn_embed_dim` | `1280` | `1280` | Shared embedding dimension per encoder |
| `n_layer` / `n_head` / `feedforward_dim` | `1` / `4` / `1280` | `1` / `4` / `1280` | Downstream transformer geometry |
| `dropout` | `0.6` | `0.6` | Attention/cross-attention dropout after encoders |
| `sqn_embed_load_local` | `True` | `True` | Load HuggingFace checkpoints offline |
| `batch_size` | `1` | n/a | Loader batch size (score pipeline only) |
| `mode` | n/a | `protein_level` | Delta granularity; switch to `region_level` for windowed scoring |
| `checkpoint_path` | `ensemble_baseline_h4_l1.pth` | `ensemble_critical_region_h4_l1.pth` | Trained weight source |
| `score_path` | `output/ClinVar_mutations_full_score.csv` | `output/ClinVar_mutations_full_delta_llps.csv` | Result destination |

Sources: [ClinVar_Likely_Pathogenic_Benign_score_config.yml](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_score_config.yml#L25-L48), [ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml#L27-L51), [test_ensemble.py](/src/scripts/test_ensemble.py#L30-L46), [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L26-L40)

## Running the Analysis

Both shell wrappers are self-locating: they resolve the script's absolute path, walk four directories up to the project root, `cd` there (so `python -m` module resolution works), create `src/experiments/clinvar/output/` and `logging/` on demand, and redirect all stdout to a timestamped-free log file. This means a run is a single invocation from anywhere on the filesystem:

```bash
# Prerequisites: ./checkpoints/download_ckpts.sh, then place
# ClinVar_mutations_full.csv under data/clinvar/

# Absolute LLPS propensity for every variant
bash src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_score.sh

# Delta-LLPS (mutation-induced shift) for every variant
bash src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps.sh
```

To override any config key without editing YAML, pass the corresponding flag directly — e.g. `--data_path`, `--score_path`, `--dropout`, or for the delta pipeline additionally the `--mode`-adjacent column selectors. Column names themselves (`ref_column1`, `alt_column2`, `position_column`, etc.) are config-only and cannot be CLI-overridden, so re-pointing the pipelines at a differently named ClinVar table requires a config edit.

```mermaid
flowchart TD
    S0["./checkpoints/download_ckpts.sh"] --> S1["Place ClinVar_mutations_full.csv<br/>in data/clinvar/"]
    S1 --> S2{Which readout?}
    S2 -->|Absolute| S3["bash ClinVar_Likely_Pathogenic_Benign_score.sh"]
    S2 -->|Delta| S4["bash ClinVar_Likely_Pathogenic_Benign_delta_llps.sh"]
    S3 --> S5["output/ClinVar_mutations_full_score.csv<br/>+ console metrics"]
    S4 --> S6["output/ClinVar_mutations_full_delta_llps.csv"]
```

Sources: [ClinVar_Likely_Pathogenic_Benign_score.sh](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_score.sh#L1-L35), [ClinVar_Likely_Pathogenic_Benign_delta_llps.sh](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps.sh#L1-L35), [checkpoints/download_ckpts.sh](/checkpoints/download_ckpts.sh#L35-L48)

## Interpreting the Outputs

Each pipeline emits a compact, row-aligned CSV. The score output maps each variant to its predicted phase-separation probability alongside its clinical `Label`, supporting class-conditional distribution analysis and threshold sweeps via the printed `classification_metrics` report. The delta output adds three coupled quantities per variant: the wild-type baseline (`RefScore`), the mutant score (`AltScore`), and their difference (`MutationScore`) — a positive delta indicates the substitution *increases* predicted LLPS propensity, a negative delta indicates suppression. Because the delta pipeline loops variants serially (no batching) and each forward pass re-encodes full sequences through two 650M-parameter foundation models, runtime scales linearly with variant count and dominates wall-clock cost; GPU acceleration is selected automatically when CUDA is available.

Sources: [test_ensemble.py](/src/scripts/test_ensemble.py#L113-L120), [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L100-L107), [predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L62-L62), [window.py](/src/utils/window.py#L177-L182)

## Next Steps

The ClinVar experiment is the clinical-grounding counterpart to the repository's other applied analyses. To extend residue-level reasoning beyond curated variants into systematic in-silico saturation, continue with [Mutagenesis Delta-LLPS Scoring](14-mutagenesis-delta-llps-scoring); for population-scale variant scanning across de novo mutation databases and the full human proteome, proceed to [de novo Mutations and Proteome Scanning](20-de-novo-mutations-and-proteome-scanning). If you need to understand how the `EnsembleClassifier` fuses the two encoder streams before modifying these pipelines, revisit [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion) and the training strategy in [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy).