# bAIes-IDP-OpenMM

<p align="center">
  <img src="https://github.com/COSBlab/bAIes-IDP-OpenMM/raw/HEAD/Visual_Abstract.png" width="1000">
</p>

OpenMM implementation of bAIes: Atomic resolution ensemble predictions of Intrinsically Disordered using AI structure predictors.

Please cite the following references when using this tool:

- V. Schnapka, T. Morozova, S. Sen, M. Bonomi. Atomic resolution ensembles of intrinsically disordered with Alphafold. Nature Communications (2026). doi: [https://doi.org/10.1038/s41467-026-69172-y](https://doi.org/10.1038/s41467-026-69172-y)

- V. Schnapka, N. Portal, M. Bonomi. Leveraging state-of-the-art AI structure predictors to generate atomic resolution ensembles of intrinsically disordered proteins. BioRxiv (2026). doi: [https://doi.org/10.64898/2026.11.10.765624 ](https://doi.org/10.64898/2026.11.10.765624 )


## Installation instructions

To run bAIes with OpenMM, you just need a python environment with OpenMM installed.

### 1. Create a new environment

for example with conda:

```bash
conda create -n baies python=3.13
conda activate baies
```

### 2. Install OpenMM and dependencies

#### OpenMM and Python libraries

```bash
conda install -c conda-forge numpy openmm=8.3 cuda-version=12.6 matplotlib lmfit scipy mdanalysis
```

The `cuda-version` pin selects the CUDA build of OpenMM. Set it to a CUDA version that is supported by both your GPU driver and your OpenMM release (check with `nvidia-smi`). On a machine without a GPU, omit it to get the CPU build.

To check that OpenMM sees your hardware:

```bash
python -m openmm.testInstallation
```

To use `cif2pdb.py`:

```bash
pip install biopython
```

An example environment can be found in `baies.yml`. Instead of running all the above, you may directly install this environment with the command below. First check that your NVIDIA driver supports the CUDA version pinned in the file (the "CUDA Version" shown by nvidia-smi must be higher or equal to the pinned one). If it doesn't, update your driver or change the CUDA pin in the file. Run in the terminal:

```bash
conda env create -f baies.yml
```

#### GROMACS

GROMACS can be downloaded and installed from [here](https://manual.gromacs.org/current/download.html)

