# 09. Prediction with pIFCmap

[Analysis guide](https://github.com/exbiming/IGBCP/blob/HEAD/code/README.md) | [Query sequences and labels](https://github.com/exbiming/IGBCP/blob/HEAD/data/README.md#evaluation-inputs) | [Evaluation](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation)

The [pIFCmap software](https://github.com/exbiming/pifcmap) takes IDR sequences
as input. The labels come from the [native models](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#model-selection)
and are used only for evaluation. To score the saved predictions, go
directly to [Stage 10](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation).

## Reconstruct the evaluation inputs

Run from the repository root with NumPy, pandas and SciPy:

```bash
work=$(mktemp -d)
python3 code/09_prediction/project_native_clusters.py --out "$work/projections"
python3 code/09_prediction/prepare_validation_inputs.py \
  --projections "$work/projections/projection_top_calls.tsv" --out "$work/inputs"
for file in "$work/inputs/"*; do
  cmp "$file" "data/validation/$(basename "$file")"
done
```

[Projection](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction/project_native_clusters.py) compares each native cluster centroid
with the [five pIFC centroids](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/pifc_family_centroids.tsv).
A class must pass both [limits](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/pifc_family_calibration.tsv):
squared distance at most the 95th percentile and cosine similarity at least
the 5th percentile of its members. An unassigned cluster has no projected class.

[Input preparation](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction/prepare_validation_inputs.py) uses the [native IDRs and
annotations](../../results/validation_labels/) to reconstruct the labels:

- **Functional transfer:** retain the recorded query IDs, order and sequence
  hashes of the 6,000 selected IDRs. Recompute native labels rather than
  drawing a new sample.
- **pIFC assignment:** reconstruct 1,000 positive-negative pairs using the
  [sampling exclusions](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/sampling_exclusions.tsv.gz),
  [reserved queries](https://github.com/exbiming/IGBCP/blob/HEAD/data/validation/reserved_queries.tsv) and seed
  `20260907`. The [matching functions](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction/methods/matching.py) allocate positives
  by species and class and match negatives within species.

The four `cmp` checks are silent when both FASTAs and both label tables
match the study files byte for byte.

## Run the predictor

Install [pIFCmap 1.2.2](https://github.com/exbiming/pifcmap/releases/tag/v1.2.2)
and the `plant17_v2026.04.23` reference. The [launcher](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction/run_prediction.sh)
uses IDR input, global prediction, 100,000 scrambles and a pIFC acceptance
threshold of 0.85. The last argument sets the thread count (default 50).

```sh
work=$(mktemp -d)
bash code/09_prediction/run_prediction.sh data/validation/cross_species_annotated.fasta "$work/function" 50
bash code/09_prediction/run_prediction.sh data/validation/pifc_binary_balanced.fasta "$work/pifc" 50
```

Use a new output directory for each FASTA. Preserve the headers so that
`query_id` matches the [evaluation tables](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#prediction-tables).
