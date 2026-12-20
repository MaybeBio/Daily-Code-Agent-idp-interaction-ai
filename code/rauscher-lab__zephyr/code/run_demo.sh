#!/usr/bin/env bash
# Demo of Zephyr on the Nup98 12-mer (nup98_12).
#
# Usage, from the repository root, with the zephyr environment and GROMACS installed (see README.md):
#   bash run_demo.sh
#
# The demo uses the models trained on the MD dataset nup98_12 (split set 1) to generate 100 all-atom structures of the
# Nup98 12-mer, then compares them with the MD structures. It runs in three steps:
#   1. Download the processed MD dataset nup98_12 and the weights of the two models (coarse-grained model CS1 and
#      heavy-atom model HA1) from Zenodo (https://zenodo.org/records/23224748) or its Figshare copy
#      (https://doi.org/10.6084/m9.figshare.35247592). Files that already exist are not downloaded again.
#   2. Generate 100 structures end to end: coarse-grained structures with CS1, then their heavy atoms with HA1. Hydrogen
#      atoms are added with GROMACS, and structures with outlier GROMACS energies are pruned.
#   3. Compare the generated structures with the MD structures of each split of nup98_12 (train, valid, test).
#
# Outputs, run time and expected results are described in the "Demo" section of README.md.
# To run the demo again from scratch, delete the two generated datasets listed below (or pass --regen to step 2).

set -eo pipefail
cd "$(dirname "$0")"

# Activate the conda environment, unless a zephyr environment (conda or venv) is already active
if [[ "${CONDA_DEFAULT_ENV:-}" != "zephyr" && -z "${VIRTUAL_ENV:-}" ]]; then
    eval "$(conda shell.bash hook)"
    conda activate zephyr
fi

# Prints a command, then runs it and prints its run time
run() {
    echo "+ $*"
    local start=$SECONDS
    "$@"
    echo "+ done in $((SECONDS - start)) s"
}

# 1. Download (1 min at 40 MB/s from Figshare, 3 min at 2.7 MB/s from Zenodo)
# -> datasets/processed/nup98_12 (the 48,000 MD structures of nup98_12, their splits and statistics; 0.4 GB download,
#    0.5 GB on disk)
# -> weights/CS1_nup98_12_1.pth and weights/HA1_nup98_12_1.pth (22 MB)
run python -c "
import models
from data.datasets import load_dataset
load_dataset('nup98_12')
models.load_checkpoint(config_ID='CS1', dataset='nup98_12', split_set_ID='1')
models.load_checkpoint(config_ID='HA1', dataset='nup98_12', split_set_ID='1')
"

# 2. Sampling, then 3. comparison (both run by models.generate)
# Sampling takes about 8 min on an NVIDIA GPU; the comparison takes about 16 min (CPU).
# See the "Demo" section of README.md.
# -> datasets/generated/Diff_CS1_nup98_12_1_Demo (100 coarse-grained structures)
# -> datasets/generated/Diff_CS1_HA1_nup98_12_1_DemoH (100 all-atom structures, with their statistics). The structures
#    kept after pruning form the split Diff_CS1_HA1_nup98_12_1_DemoH_PR_1.
# -> plots/nup98_12_vs_Diff_CS1_HA1_nup98_12_1_DemoH_PR_1_HA/nup98_12_vs_Diff_CS1_HA1_nup98_12_1_DemoH_PR_1_HA.pdf
#    (distributions of structural properties of the kept structures and of the train, valid and test MD structures)
run python -m models.generate --dataset nup98_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py \
    --ID_coarse Demo --ID_fine H --pruning_method gmx_energy --n_samples 100 "$@"
