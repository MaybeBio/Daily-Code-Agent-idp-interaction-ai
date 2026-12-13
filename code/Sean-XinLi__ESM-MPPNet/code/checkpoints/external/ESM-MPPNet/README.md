# ESM-MPPNet best external model

This directory preserves the best legacy split checkpoint from
`archive_excluded/generated/encoder_v3_multi_task_3`.

- `model_multi_encoder_parameter.pkl`: shared MLP encoder parameters
- `model_multi_generator_parameter.pkl`: task-head parameters
- `threshold.json`: calibrated disorder threshold
- `config.json`: architecture, feature-extractor, task, and label metadata

Use the directory itself as the checkpoint:

```bash
esm-mppnet predict \
  --fasta proteins.fasta \
  --checkpoint checkpoints/external/ESM-MPPNet \
  --output predictions/
```

The archived threshold file contains a calibrated threshold only for disorder.
Other binary tasks use the predictor's documented default threshold of `0.5`.
