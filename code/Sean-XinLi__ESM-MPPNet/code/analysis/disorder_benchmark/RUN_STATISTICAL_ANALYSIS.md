# ESM-MPPNet paired AUC statistical analysis

This script implements: each baseline is compared on
its own protein intersection with ESM-MPPNet; ROC-AUC is calculated within
each protein; per-protein AUCs are compared with a two-sided paired t-test;
and p-values are adjusted across baseline models using Benjamini-Hochberg FDR.

The input directories are read-only. All generated files go into the output
directory.

`disorder_models.txt` contains the 78 baseline files from the supplied
79-entry comparison list. The remaining entry, `OUR_MODEL`, is ESM-MPPNet and
is loaded separately from `mlt_test/`. Eight display-name typos were normalized
to their exact `merged/*.caid` filenames; the mapping is documented at the top
of `disorder_models.txt`.

## Server setup and run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python repeated_subsampling_auc_analysis.py \
  --esm-dir ../../archive_excluded/generated/disorder_model_predictions \
  --baseline-dir ../../archive_excluded/generated/disorder_baselines_raw \
  --model-list disorder_models.txt \
  --threshold 0.5 \
  --output-dir statistical_analysis_results
```

To analyse all 111 CAID files instead of the supplied 79-model disorder list:

```bash
python repeated_subsampling_auc_analysis.py --all-models
```

If the `.pt` `pred` value contains two logits, default `--esm-score-mode auto`
applies softmax and uses positive-class probability. If it already contains
two probabilities, column 1 is used. To exactly reproduce the old `test18.py`
behaviour, add `--esm-score-mode column1`.

## Outputs

- `all_model_metrics.csv`: pooled residue-level AUC, sensitivity, specificity,
  MCC, confusion-matrix counts and protein-level missing/coverage rates for
  ESM-MPPNet plus all 78 baselines.
- `paired_auc_summary.csv`: one row per baseline, protein-level missing rate,
  paired sample size, mean AUCs and statistical-test results.
- `per_protein_paired_auc.csv`: the paired protein-level AUC observations.
- `audit_exclusions.csv`: malformed input, missing model files, sequence/length
  mismatches, invalid labels and single-class proteins excluded from AUC.
- `run_metadata.json`: paths, settings and counts needed for reproducibility.

The primary paper-level significance column is `p_fdr_bh`; use
`significant_fdr_0.05 == True` for FDR-adjusted p < 0.05.

Sensitivity, specificity and MCC require binary predictions. Scores greater
than or equal to `--threshold` are classified as disordered; the default is
0.5. These summary metrics pool all valid residues available for each model,
and the coverage columns must be reported because baseline coverage differs.
The protein missing rate is `(N reference proteins - N eligible proteins) /
N reference proteins`, where the reference is the successfully loaded ESM test
set. Missing proteins include absent baseline predictions and pairs excluded
because they cannot be evaluated validly.
