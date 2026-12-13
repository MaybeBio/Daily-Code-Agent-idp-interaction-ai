# Prediction example

Run the example from anywhere after installing the project:

```bash
bash examples/run_prediction.sh
```

The first run downloads the large ESM-2 3B feature-extraction model, so it
requires network access, sufficient disk space and substantial memory. The
script uses CUDA or Apple MPS when available and otherwise uses CPU. It writes
results to `outputs/example` and validates their structure automatically.

Pass a directory to write somewhere else:

```bash
bash examples/run_prediction.sh /tmp/esm-mppnet-example
```

The files under `expected_output` illustrate the output format. Their numerical
values are examples, not golden predictions: minor floating-point differences
can occur across PyTorch versions and CPU/GPU backends. The validator checks
the schema, residue alignment, labels, and value ranges instead of requiring
byte-for-byte equality.
