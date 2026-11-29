# idr-frag-tm: a thermodynamic metric for disordered protein mixtures

This repository contains the code, trained models, and example data accompanying

> Z. Liu, B. Yuan, M. Rao, G. Reddy, and W. M. Jacobs,
> **A thermodynamic metric quantitatively predicts disordered protein partitioning and multicomponent phase behavior**,
> arXiv:2603.08300 (2026). <https://arxiv.org/abs/2603.08300>

Neural-network models predict the free-energy density and osmotic pressure of
mixtures of intrinsically disordered region (IDR) fragments directly from their
amino-acid sequences and concentrations. The learned sequence representations are
transformed into a common *thermodynamic metric space*, in which distances between
sequences reflect differences in their thermodynamic behavior in mixtures. The
models are then used to construct binary and ternary phase diagrams.

## Repository layout

| Directory | Contents |
|---|---|
| `models/` | Model architectures (`fe_predictor_tf_linc_meanz`: MLP model, d = 10; `fe_predictor_tf_pw_size1`: pairwise (PW) model, d = 5) and `eval_model.py`, which provides all methods for calculations in the thermodynamic metric space |
| `training/` | Training the models from sequences, concentrations, and osmotic pressures |
| `analysis/` | Construction of the thermodynamic metric space (transformation, alignment, plotting, convergence) |
| `phase_diagram/` | Binary and ternary phase diagrams via the convex-hull construction |
| `trained_models/` | The trained MLP and PW model ensembles (5-fold cross-validation) used in the manuscript, with alignment matrices and test data |
| `sequence_data/` | The 20-residue IDR fragments (`HPseq_str.npy`) |
| `sample_training_data/` | A small example training data set (500 training and 100 validation mixtures) |

Each directory has its own `README` with detailed instructions; commands are run
from inside that directory.

## Requirements

- Python >= 3.10
- [PyTorch](https://pytorch.org) >= 2.0 (uses `torch.func`)
- NumPy, SciPy, Matplotlib

The code was tested with Python 3.12, PyTorch 2.5.1, NumPy 1.26.4, SciPy 1.14.1,
and Matplotlib 3.9.2. A GPU is optional; all scripts run on the CPU.

## Quick start

Verify the setup using the trained models in `trained_models/`:

```bash
cd models
python3 eval_model.py --module-name fe_predictor_tf_linc_meanz   # MLP model
python3 eval_model.py --module-name fe_predictor_tf_pw_size1     # PW model
```

## Citation

If you use this code, the trained models, or the data in academic work, please
cite the accompanying preprint:

```bibtex
@misc{liu2026thermodynamic,
  title         = {A thermodynamic metric quantitatively predicts disordered protein partitioning and multicomponent phase behavior},
  author        = {Liu, Zhuang and Yuan, Beijia and Rao, Mihir and Reddy, Gautam and Jacobs, William M.},
  year          = {2026},
  eprint        = {2603.08300},
  archivePrefix = {arXiv},
  primaryClass  = {cond-mat.soft},
  doi           = {10.48550/arXiv.2603.08300},
  url           = {https://arxiv.org/abs/2603.08300}
}
```

Citation metadata is also provided in [`CITATION.cff`](https://github.com/wmjac/idr-frag-tm/blob/HEAD/CITATION.cff) (see
"Cite this repository" on the GitHub page). This entry will be updated when the
article is published.

## License

Copyright (c) 2026 The Trustees of Princeton University. All rights reserved.

This software is distributed under the Academic and Noncommercial Research
Software License, which permits use for teaching and noncommercial research only.
Commercial use, and any use by a for-profit entity, requires a separate written
license from Princeton University. See [`LICENSE`](https://github.com/wmjac/idr-frag-tm/blob/HEAD/LICENSE) for the full terms.

## Contact

- William M. Jacobs (corresponding author), Princeton University — wjacobs@princeton.edu
- Beijia Yuan (questions about the code), Princeton University — by7175@princeton.edu

Bug reports and questions can also be submitted via the GitHub issue tracker.
