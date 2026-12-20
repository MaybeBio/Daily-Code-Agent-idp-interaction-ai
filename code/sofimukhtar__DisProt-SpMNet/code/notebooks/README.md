# Notebooks

`IDR2505_clustering_and_supplementary.ipynb` builds the 30% clusters, the cluster split, the identity audit and S1–S5 (CPU only).

`run_all_colab.ipynb` runs the whole study on Google Colab. It covers embeddings, both splits, the identity audit, all models and ablations, the statistics and the p27 case study.

The original Colab notebooks used while developing the model, kept for reference (outputs cleared).
The code in `disprot_spmnet/` replaces them. Two differences:

- **SS8 head.** The package uses an 8-class head. Residues without coordinates are left out of the loss, not predicted as a ninth class.
- **Settings.** All settings come from `configs/default.yaml`.
