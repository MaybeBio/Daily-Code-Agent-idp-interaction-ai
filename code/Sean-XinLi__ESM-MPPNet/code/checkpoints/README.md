# Model checkpoints

The preserved split ESM-MPPNet inference weights under `external/ESM-MPPNet/`
are versioned with this repository so the bundled prediction example works
after cloning. Any future large release artifact should contain `model.pt`,
`config.yaml`, `thresholds.json`, `metrics.json`, `training_manifest.json`, and
`SHA256SUMS`. The weights are released under [CC BY 4.0](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/LICENSE-DATA).

`model.pt` is a self-describing inference checkpoint. In addition to
`model_state_dict`, it contains `format_version`, `tasks`, `architecture`,
`feature_extractor`, `labels`, and `thresholds`. The public `predict` command
rejects training-only checkpoints that omit this metadata instead of guessing
an architecture or label mapping.

The preserved best legacy model is available under `external/ESM-MPPNet/` as
split encoder and generator state dictionaries plus a self-describing
`config.json`. The `predict` command accepts that directory directly.

Until the official release URL is approved, users must pass `--checkpoint` or
set `ESM_MPPNET_CHECKPOINT_URL`. Downloaded checkpoints are cached below the
platform's XDG cache directory.
