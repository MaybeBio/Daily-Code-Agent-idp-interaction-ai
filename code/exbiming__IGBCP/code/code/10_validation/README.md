# 10. Prediction evaluation

[Analysis guide](https://github.com/exbiming/IGBCP/blob/HEAD/code/README.md) | [Prediction](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction) | [Results](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#prediction-tables)

## Recalculate the tables

Run from the repository root with NumPy, pandas and joblib. The commands
read the saved pIFCmap predictions, so no predictor installation is required.

```bash
work=$(mktemp -d)
python3 code/10_validation/evaluate_functional_transfer.py --out "$work/function"
python3 code/10_validation/random_baseline.py \
  --scores "$work/function/cluster_function_query_level.tsv.gz" --out "$work/baseline"
python3 code/10_validation/evaluate_pifc.py --out "$work/pifc"
```

| Analysis | Input for `--predictions` | Output to compare |
| --- | --- | --- |
| [Functional transfer](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation/evaluate_functional_transfer.py) | [Ranked clusters](https://github.com/exbiming/IGBCP/blob/HEAD/results/functional_validation/pifcmap_cluster_predictions.tsv) (file) | [Concordance](https://github.com/exbiming/IGBCP/blob/HEAD/results/functional_validation/cluster_function_metrics.tsv) |
| [pIFC assignment](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation/evaluate_pifc.py) | [Summary, calls and candidates](https://github.com/exbiming/IGBCP/blob/HEAD/results/pifc_validation) (directory) | [Class metrics](https://github.com/exbiming/IGBCP/blob/HEAD/results/pifc_validation/pifc_balanced_metrics.tsv) and [confusion matrix](https://github.com/exbiming/IGBCP/blob/HEAD/results/pifc_validation/pifc_balanced_confusion_matrix_long.tsv) |

To evaluate new predictions on the same queries, use `--predictions` with
the corresponding file or directory from [Stage 09](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction).
The functional evaluation uses four workers by default; set `--jobs 1`
for serial execution.

## Interpretation

**Functional transfer.** A hit requires at least one shared GO identifier
or normalized KEGG pathway between the native cluster and the top one or
three predicted reference clusters. Each namespace uses only queries with
a native annotation in that namespace. The [uniform baseline](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation/random_baseline.py)
draws without replacement from all 477 clusters, including unannotated ones.
It differs from the species-matched probabilities in the query table.

**pIFC assignment.** A positive requires the expected class, not just any
accepted call. A negative requires no call. A candidate is not an accepted
call. The projected labels describe agreement with the reference classes,
not independent experimental measurements.

The [scoring functions](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation/methods/scoring.py) use 2,000 bootstrap replicates,
resampling protein groups for functional transfer and matched pairs for
pIFC assignment. For the published functional sample, [random generator
states](../../data/validation/functional_bootstrap.json) retain the draw
order for the pooled and species-specific intervals. They are used only
when the label table matches its recorded SHA256 checksum.

## Figures

The R scripts read the published summary tables and write SVG files and
plot data to separate new directories. They require ggplot2, grid, svglite
and systemfonts.

```bash
work=$(mktemp -d)
Rscript code/10_validation/plot_functional_transfer.R "$work/function"
Rscript code/10_validation/plot_pifc_outcomes.R "$work/pifc"
```
