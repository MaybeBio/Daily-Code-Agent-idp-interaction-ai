# FAIDR_pretty

A Python reimplementation and extension of **FAIDR** (Feature Analysis of Intrinsically Disordered Regions), a method that predicts which intrinsically disordered regions (IDRs) are associated with a given function, condensate or protein set from their bulk molecular features.

![Schematic of the FAIDR statistical model.](https://github.com/sobbolik/FAIDR_pretty_public/raw/HEAD/FAIDR_scheme.jpeg)

## What this repository adds

- Python interface (via `rpy2` + R `glmnet`) usable as a script or an interactive Jupyter notebook
- Repeated 6-fold cross-validation with protein-level splits and balanced negative sampling, with ROC / AUC reporting
- Specificity-based decision threshold and per-IDR consistency across 100 final training repetitions
- Feature-importance summary with a selection-stability score across repetitions
- Ready-to-use human feature matrices and a workflow to build IDR-level labels from a UniProt accession list

## Quick start

```bash
conda env create -f environment.yml
conda activate faidr
jupyter notebook faidr_cv_notebook.ipynb
```

or from the command line:

```bash
python FAIDR_cv_notebook.py --target-file annotation_targets/GO0005730.tsv --feature-type evolutionary
```

See the notebook for a step-by-step description of inputs, parameters and outputs.

## Acknowledgements

This code is an independent Python implementation of the FAIDR method. The core model — L1-penalised logistic regression fitted with `glmnet`, combined with an expectation-maximisation step that distributes protein-level labels across the IDRs of each protein — follows the original FAIDR R implementation by Alan M. Moses and Taraneh Zarin:

- Original FAIDR code: https://github.com/taraneh-z/FAIDR

The cross-validation and thresholding scheme follows the analysis of the human disordered proteome by Pritišanac et al. (2026).

If you use this code, please cite the original publications:

- Zarin, T., Strome, B., Peng, G., Pritišanac, I., Forman-Kay, J. D., & Moses, A. M. (2021). Identifying molecular features that are associated with biological function of intrinsically disordered protein regions. *eLife*, 10, e60220. https://doi.org/10.7554/eLife.60220
- Pritišanac, I., Alderson, T. R., Kolarić, Đ., Zarin, T., Xie, S., Lu, A., Alam, A., Maqsood, A., Youn, J.-Y., Forman-Kay, J. D., & Moses, A. M. (2026). A functional map of the human intrinsically disordered proteome. *Proceedings of the National Academy of Sciences*, 123(21), e2604562123. https://doi.org/10.1073/pnas.2604562123
