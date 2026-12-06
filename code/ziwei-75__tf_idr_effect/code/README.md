# TF-IDR Effect

## Overview
The `tf_idr_effect` project investigates the impact of intrinsically disordered regions (IDRs) on transcription factor (TF) binding to DNA. To analyze and evaluate these effects, this repository contains scripts and notebooks for training two types of models:
* **AffinityNet:** Trained on BET-seq measured TF-DNA binding energies across both promoter and degenerate libraries.
* **BPNet:** Trained on ChEC-seq data.

## Installation & Environment
This project utilizes the same conda environment as ReporterNet. To set up your system, follow **Option A: Training & Interpretation Environment** in the [ReporterNet installation instructions](https://github.com/kundajelab/reporterNet/blob/main/README.md).

## Usage & Repository Structure

### AffinityNet Models (BET-seq)
The Jupyter notebooks for training the AffinityNet models are located in the `notebooks/` directory:
* **Promoter Library:** [`notebooks/train_promoter_lib.ipynb`](https://github.com/ziwei-75/tf_idr_effect/blob/HEAD/notebooks/train_promoter_lib.ipynb)
* **Degenerate Library:** [`notebooks/train_degen_library.ipynb`](https://github.com/ziwei-75/tf_idr_effect/blob/HEAD/notebooks/train_degen_library.ipynb)

### BPNet Models (ChEC-seq)
The BPNet models are trained utilizing the [`bpnet-refactor`](https://github.com/kundajelab/bpnet-refactor) framework. 
* **Training Script:** Located at `chec_seq_scripts/train`

## License
This project is licensed under the MIT License. See the `LICENSE` file for details.

## Contact
For questions or feedback, please contact the project maintainer at ziwei75@stanford.edu.

## How to Cite
## Citation

Our preprint is available on bioRxiv:
> **Michael G. B. Hayes, Ziwei Chen, Albert A. Lee, Stephen Plassmeyer, Scott Longwell, Alex S. Holehouse, Anshul Kundaje, and Polly M. Fordyce.** *Intrinsically disordered regions within transcription factors impact DNA binding through both autoinhibition and independent DNA binding.* bioRxiv (2026). doi: [10.64898/2026.11.20.768217](https://doi.org/10.64898/2026.11.20.768217)

If you use AffinityNet or this codebase in your work, please cite:

```bibtex
@article{hayes2026intrinsically,
  title   = {Intrinsically disordered regions within transcription factors impact DNA binding through both autoinhibition and independent DNA binding},
  author  = {Hayes, Michael G. B. and Chen, Ziwei and Lee, Albert A. and Plassmeyer, Stephen and Longwell, Scott and Holehouse, Alex S. and Kundaje, Anshul and Fordyce, Polly M.},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.20.768217},
  url     = {[https://www.biorxiv.org/content/10.64898/2026.11.20.768217v1](https://www.biorxiv.org/content/10.64898/2026.11.20.768217v1)}
}
