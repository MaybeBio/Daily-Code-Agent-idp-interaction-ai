# Contributing

Create a focused branch and submit a pull request. New behavior should include a
test, and changes affecting reported experiments must record the seed, dataset
manifest hash, checkpoint recipe, hardware, and precision. Do not commit raw
data, model weights, ESM feature tensors, credentials, personal paths, or Slurm
logs. Run `python -m compileall -q src/esm_mppnet src/cv_experiment` and `pytest`
before requesting review.
