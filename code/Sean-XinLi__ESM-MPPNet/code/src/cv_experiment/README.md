# Protein-level cross-validation workflow

Run every command from the repository root with the same Python environment used
for training. The workflow never moves or copies the source `.pt` files.

## B200 performance defaults

Both `run_cv` and `run_final_multi` use the following defaults:

- `--num-workers 8`;
- pinned host memory when CUDA is available;
- persistent DataLoader workers;
- non-blocking CPU-to-GPU transfers;
- BF16 autocast when the installed GPU and PyTorch build support BF16.

The effective precision is recorded as `bf16` or `fp32` in each run's
`config.json`. BF16 and FP32 runs may differ slightly because of numerical
precision, so do not mix them in the same strict paired comparison. Keep the
hardware, precision, worker count, batch size, seed, and feature files fixed
across all folds and both model families.

The worker count can be overridden when the shared filesystem performs better
with a different setting:

```bash
python -m cv_experiment.run_cv ... --num-workers 4
```

Batch sizes retain their existing defaults (`50` for CV training and final
training, `300` for final test inference). They are not automatically increased.
Downstream DataLoaders sample residues after the protein-level fold is selected.
Each batch therefore has shape `[batch_size, embedding_dim]`; sequence padding is
not used and `batch_size` means number of residues. `protein_id` and
`residue_index` are retained so OOF predictions can be reconstructed per protein.

`torch.compile` is not enabled by default; benchmark it separately before using
it in a formal experiment.

## 1. Use the frozen formal folds

The reported experiments use `data/splits/dataset_manifest.csv`, derived from
the preserved historical `cv_5` assignment. Do not run `make-folds` when
reproducing them. Both model families must use this exact manifest. The
`make-folds` command is only for experiments on a genuinely new dataset.

## 2. Run all single-task folds

For each task in `ss rsa disorder domain` and each fold in `1 2 3 4 5`:

```bash
python -m cv_experiment.run_cv \
  --models-type single --tasks disorder \
  --data-dir /path/to/development_pt \
  --fasta-dir /path/to/checked_fasta \
  --manifest data/splits/dataset_manifest.csv \
  --fold 1 --output-dir experiment/runs \
  --epochs 30 --patience 7 --selection-task disorder
```

## 3. Run all multi-task folds

```bash
python -m cv_experiment.run_cv \
  --models-type multi --tasks ss rsa disorder domain \
  --selection-task total \
  --loss-weights '{"ss":1,"rsa":1,"disorder":0.5,"domain":10}' \
  --data-dir /path/to/development_pt \
  --fasta-dir /path/to/checked_fasta \
  --manifest data/splits/dataset_manifest.csv \
  --fold 1 --output-dir experiment/runs \
  --epochs 30 --patience 7
```

The weights are keyed by task name, so changing task order cannot silently move a
weight to another task. With `--selection-task total`, checkpoint selection and
early stopping use the same weighted sum as training:
`1*ss_loss + 1*rsa_loss + 0.5*disorder_loss + 10*domain_loss`. Every epoch also
records this value as `val_total_loss` in `history.csv`. Each fold reloads its
best validation checkpoint before writing per-protein OOF files.

## 4. Audit pairing and compute statistics

```bash
python -m cv_experiment.analyze_oof \
  --runs-dir experiment/runs \
  --output-dir experiment/analysis \
  --tasks ss rsa disorder domain
```

This diagnostic analysis outputs an exact ID/label/fold pairing audit, global
OOF metrics, per-protein CE/MAE endpoints, and pooled OOF thresholds. Manuscript
significance claims come from `analyze_global_metrics`, not from protein-level
error endpoints.

### Test the four reported global metrics

To compare SS micro-AUC, RSA Pearson r, disorder AUC, and domain AUC directly,
run the paired repeated-subsampling analysis after all OOF prediction files have
been generated:

```bash
python -m cv_experiment.analyze_global_metrics \
  --runs-dir experiment/runs \
  --output-dir experiment/analysis \
  --tasks ss rsa disorder domain \
  --n-repeats 20 \
  --sample-fraction 0.5 \
  --seed 42 \
  --normality-alpha 0.05
```

Each repeat samples `floor(N * sample_fraction)` whole proteins without
replacement and evaluates both models on the identical subset. All residues of a
selected protein are retained, and the same pooled metric implementation is used
for the full dataset and every subsample. An Anderson-Darling test is applied to
the paired differences; the script then selects a two-sided paired t-test or a
two-sided Wilcoxon signed-rank test. Significance is defined as p < 0.01 without
multiple-testing correction.

Outputs are `global_metric_statistics.csv/json`,
`repeated_subsampling_scores.csv`, `repeated_subsampling_membership.json`, and
`global_metric_pairing_audit.json` in the selected output directory.

### Disjoint-subset variant (recommended)

Overlapping subsamples are not independent, which can inflate significance.
`analyze-global-disjoint` (`cv_experiment.analyze_global_metrics_new`) adds a
`--scheme` option. With the default `disjoint` scheme, proteins are shuffled once
(using `--seed`) and split into `--n-subsets` non-overlapping subsets. Each
subset then serves as an independent test set:

```bash
esm-mppnet analyze-global-disjoint \
  --runs-dir outputs/cv \
  --output-dir outputs/analysis_disjoint \
  --tasks ss rsa disorder domain \
  --scheme disjoint --n-subsets 10 \
  --seed 42 --normality-alpha 0.05
```

`--scheme subsample` reproduces the overlapping subsampling above and uses
`--n-repeats` and `--sample-fraction`. The normality test requires at least 8
subsets or repeats. The output files and the test-selection logic are the same
as in `analyze_global_metrics`. RSA is also reported with MAE as a secondary
metric.

### Order/disorder score density plot

`plot-disorder-density` (`cv_experiment.order_disorder_density`) plots kernel
density estimates of the disorder scores for ordered and disordered residues.
It reports the density intersection as a candidate threshold and saves PNG and
PDF figures:

```bash
esm-mppnet plot-disorder-density \
  --predictions-dir outputs/cv/multi \
  --output-dir figures
```

The script can also read a CSV/TSV file with `true_label` and `score` columns
(use `--label-column` and `--score-column` to change the column names).

## 5. Freeze final epoch and threshold

```bash
python -m cv_experiment.summarize_final \
  --runs-dir experiment/runs \
  --oof-thresholds experiment/analysis/oof_thresholds.json \
  --output experiment/final_recipe.json \
  --task disorder --epoch-rule median
```

## 6. Train on all development data and test once

```bash
python -m cv_experiment.run_final_multi \
  --data-dir /path/to/development_pt \
  --test-data-dir /path/to/independent_test_pt \
  --fasta-dir /path/to/checked_fasta \
  --manifest data/splits/dataset_manifest.csv \
  --recipe experiment/final_recipe.json \
  --output-dir experiment/final_multi \
  --tasks ss rsa disorder domain \
  --loss-weights '{"ss":1,"rsa":1,"disorder":0.5,"domain":10}'
```

The command aborts if any exact protein ID appears in both development and test.
Sequence-similarity/cluster overlap should additionally be checked upstream.

## 7. Summarize resources

```bash
python -m cv_experiment.summarize_resources \
  --runs-dir experiment/runs \
  --output experiment/analysis/resource_summary.csv
```

For serial single-task execution, total time is the sum of the four task times
and peak memory is the maximum, not the sum. Keep hardware, precision, batch
size, workers, validation frequency, and feature-precomputation policy fixed.
