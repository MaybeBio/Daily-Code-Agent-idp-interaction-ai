#!/usr/bin/env bash
# Reproduces the results of Trottier, Gwozdecky and Rauscher (2026),
# "Generating Structural Ensembles of Disordered Proteins with Diffusion Models".
#
# Usage, from the repository root, with the zephyr environment installed (see README.md):
#   bash run_all.sh                 # same as: bash run_all.sh figures
#   bash run_all.sh <tier> [<tier> ...]
#
# Tiers, from the least to the most expensive. Each tier uses the outputs of the tiers listed after it. When one of
# these outputs is missing, it is downloaded from Zenodo (https://zenodo.org/records/23224748) or its Figshare copy
# (https://doi.org/10.6084/m9.figshare.35247592), so each tier can
# be run on its own:
#   figures     Figures of the main text and of the Supplementary Information.
#               Uses the generated datasets, the processed datasets and the model weights (training statistics).
#   sampling    Generated datasets. Uses the model weights and the processed datasets.
#   training    Model weights. Uses the processed datasets.
#   processing  Processed datasets. Uses the raw MD trajectories and PDB structures.
#   all         processing, training, sampling and figures, in this order.
#
# Each command is preceded by its expected run time and its output. Training and sampling times were measured on one
# NVIDIA RTX 6000 Ada GPU (48 GB) and are stored in the outputs themselves: the training time of each epoch in the
# model weights (.pth) and the sampling time in the metadata of each generated dataset. Times marked "~" are estimates.
# Download times (at 2-4 MB/s from Zenodo) are not included unless stated.
#
# Commands do not redo work whose output already exists:
#   - models.generate skips a generated dataset that already exists in datasets/generated. Pass --regen to redo it.
#   - train.py resumes training from the checkpoint in weights/ if there is one. A checkpoint downloaded from Zenodo
#     is already at its last epoch (4000), so move weights/ away (or pass --resume False) to retrain from scratch.
#   - data.process reuses a processed dataset that already exists in datasets/processed. Pass --regen to redo it.

set -eo pipefail
cd "$(dirname "$0")"

# Activate the conda environment, unless a zephyr environment (conda or venv) is already active
if [[ "${CONDA_DEFAULT_ENV:-}" != "zephyr" && -z "${VIRTUAL_ENV:-}" ]]; then
    eval "$(conda shell.bash hook)"
    conda activate zephyr
fi

# Prints a command, then runs it
run() {
    echo "+ $*"
    "$@"
}

processing() {
    # Reference structures. Downloaded from the Top2018 Zenodo record and from the PDB if missing (see
    # RichDataset.download_raw and PDBEnsDataset.download_raw in data/datasets.py).
    # ~5 h on CPU (estimated from a 100-structure test that took 97 s), plus 4.7 GB to download (~30 min). The raw
    # .pdb files take 24 GB in datasets/pdb/Richardson_top2018.
    # -> datasets/processed/Rich_2018 (9,864 structures), used to define the coarse grains (data/coarse_grains.npz)
    run python -m data.process --datasets Rich_2018
    # 10 s -> datasets/processed/PDB_2RVD (20 NMR models of CLN025), used to define the CLN025 fold state.
    # The models are patched as CHARMM-GUI patched the published ones (see PDBEnsDataset.apply_charmm_gui_patch), so
    # the dataset is identical to the published one.
    run python -m data.process --datasets PDB_2RVD

    # MD datasets. The raw trajectories are downloaded from Zenodo (MD_datasets.zip, 8.0 GB) if missing.
    # Each command builds the dataset, all its split sets and their statistics (time not recorded; CPU).
    # -> datasets/processed/nup98_12 (split sets 1 and S1)
    run python -m data.process --datasets nup98_12
    # -> datasets/processed/nup98_24 (split sets 1 and S1)
    run python -m data.process --datasets nup98_24
    # -> datasets/processed/AAQAA3 (split sets 1 and S1)
    run python -m data.process --datasets AAQAA3
    # -> datasets/processed/RS (split sets 1 and S1)
    run python -m data.process --datasets RS
    # -> datasets/processed/nup98C_12 (split set 1)
    run python -m data.process --datasets nup98C_12
    # -> datasets/processed/nup98AC_12 (split set 1)
    run python -m data.process --datasets nup98AC_12
    # -> datasets/processed/CLN025 (split sets 1, S1 and the fold-state sets FinTr*/UinTr*)
    # The CLN025 trajectories are not redistributed: request them from D. E. Shaw Research and place them in
    # datasets/MD/DESRES-Trajectory_CLN025-0-protein (see README.md).
    run python -m data.process --datasets CLN025
}

training() {
    # Main models (split set 1). Each run trains for 4000 epochs on the GPU.
    # 2.2 h -> weights/CS1_nup98_12_1.pth
    run python train.py --configs config_CS1.py --dataset nup98_12 --dataset_split_set_ID 1
    # 3.1 h -> weights/HA1_nup98_12_1.pth
    run python train.py --configs config_HA1.py --dataset nup98_12 --dataset_split_set_ID 1
    # 3.6 h -> weights/CS1_nup98_24_1.pth
    run python train.py --configs config_CS1.py --dataset nup98_24 --dataset_split_set_ID 1
    # 4.4 h -> weights/HA1_nup98_24_1.pth
    run python train.py --configs config_HA1.py --dataset nup98_24 --dataset_split_set_ID 1
    # 3.5 h -> weights/CS1_CLN025_1.pth
    run python train.py --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID 1
    # 8.3 h -> weights/HA1_CLN025_1.pth
    run python train.py --configs config_HA1.py --dataset CLN025 --dataset_split_set_ID 1
    # 3.5 h -> weights/CS1_RS_1.pth
    run python train.py --configs config_CS1.py --dataset RS --dataset_split_set_ID 1
    # 7.3 h -> weights/HA1_RS_1.pth
    run python train.py --configs config_HA1.py --dataset RS --dataset_split_set_ID 1
    # 1.8 h -> weights/CS1_AAQAA3_1.pth
    run python train.py --configs config_CS1.py --dataset AAQAA3 --dataset_split_set_ID 1
    # 2.8 h -> weights/HA1_AAQAA3_1.pth
    run python train.py --configs config_HA1.py --dataset AAQAA3 --dataset_split_set_ID 1

    # Minimal models (split set S1, one training trajectory). The epoch-2000 checkpoints (*_S1_2000.pth) are the ones
    # used to generate the minimal datasets.
    # 2.7 h -> weights/CS1_nup98_12_S1.pth and weights/CS1_nup98_12_S1_2000.pth
    run python train.py --configs config_CS1.py --dataset nup98_12 --dataset_split_set_ID S1
    # 3.4 h -> weights/HA1_nup98_12_S1.pth and weights/HA1_nup98_12_S1_2000.pth
    run python train.py --configs config_HA1.py --dataset nup98_12 --dataset_split_set_ID S1
    # 3.6 h -> weights/CS1_nup98_24_S1.pth and weights/CS1_nup98_24_S1_2000.pth
    run python train.py --configs config_CS1.py --dataset nup98_24 --dataset_split_set_ID S1
    # 4.5 h -> weights/HA1_nup98_24_S1.pth and weights/HA1_nup98_24_S1_2000.pth
    run python train.py --configs config_HA1.py --dataset nup98_24 --dataset_split_set_ID S1
    # 3.7 h -> weights/CS1_CLN025_S1.pth and weights/CS1_CLN025_S1_2000.pth
    run python train.py --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID S1
    # 8.2 h -> weights/HA1_CLN025_S1.pth and weights/HA1_CLN025_S1_2000.pth
    run python train.py --configs config_HA1.py --dataset CLN025 --dataset_split_set_ID S1
    # 3.6 h -> weights/CS1_RS_S1.pth and weights/CS1_RS_S1_2000.pth
    run python train.py --configs config_CS1.py --dataset RS --dataset_split_set_ID S1
    # 7.3 h -> weights/HA1_RS_S1.pth and weights/HA1_RS_S1_2000.pth
    run python train.py --configs config_HA1.py --dataset RS --dataset_split_set_ID S1
    # 2.2 h -> weights/CS1_AAQAA3_S1.pth and weights/CS1_AAQAA3_S1_2000.pth
    run python train.py --configs config_CS1.py --dataset AAQAA3 --dataset_split_set_ID S1
    # 3.0 h -> weights/HA1_AAQAA3_S1.pth and weights/HA1_AAQAA3_S1_2000.pth
    run python train.py --configs config_HA1.py --dataset AAQAA3 --dataset_split_set_ID S1

    # Models of the capped nup98 12-mer simulated with other force fields (CHARMM22* and Amber14SB)
    # 2.1 h -> weights/CS1_nup98C_12_1.pth
    run python train.py --configs config_CS1.py --dataset nup98C_12 --dataset_split_set_ID 1
    # 2.8 h -> weights/HA1_nup98C_12_1.pth
    run python train.py --configs config_HA1.py --dataset nup98C_12 --dataset_split_set_ID 1
    # 2.1 h -> weights/CS1_nup98AC_12_1.pth
    run python train.py --configs config_CS1.py --dataset nup98AC_12 --dataset_split_set_ID 1
    # 3.1 h -> weights/HA1_nup98AC_12_1.pth
    run python train.py --configs config_HA1.py --dataset nup98AC_12 --dataset_split_set_ID 1

    # Models without cross-product modules (ablation)
    # 1.9 h -> weights/CS1_NoCP_nup98_12_1.pth
    run python train.py --configs config_CS1_NoCP.py --dataset nup98_12 --dataset_split_set_ID 1
    # 3.8 h -> weights/HA1_NoCP_nup98_12_1.pth
    run python train.py --configs config_HA1_NoCP.py --dataset nup98_12 --dataset_split_set_ID 1

    # CLN025 models trained on structures selected by fold state (folded or unfolded structures in the train split)
    # 2.8 h -> weights/CS1_CLN025_FinTr2_5.pth
    run python train.py --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID FinTr2_5
    # 5.8 h -> weights/HA1_CLN025_FinTr2_5.pth
    run python train.py --configs config_HA1.py --dataset CLN025 --dataset_split_set_ID FinTr2_5
    # 2.5 h -> weights/CS1_CLN025_FinTr3.pth
    run python train.py --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID FinTr3
    # 5.2 h -> weights/HA1_CLN025_FinTr3.pth
    run python train.py --configs config_HA1.py --dataset CLN025 --dataset_split_set_ID FinTr3
    # 4.7 h -> weights/CS1_CLN025_UinTr4.pth
    run python train.py --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID UinTr4
    # 10.0 h -> weights/HA1_CLN025_UinTr4.pth
    run python train.py --configs config_HA1.py --dataset CLN025 --dataset_split_set_ID UinTr4
    # 4.8 h -> weights/CS1_CLN025_UinTr5.pth
    run python train.py --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID UinTr5
    # 10.1 h -> weights/HA1_CLN025_UinTr5.pth
    run python train.py --configs config_HA1.py --dataset CLN025 --dataset_split_set_ID UinTr5
    # 4.9 h -> weights/CS1_CLN025_UinTr6.pth
    run python train.py --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID UinTr6
    # 10.4 h -> weights/HA1_CLN025_UinTr6.pth
    run python train.py --configs config_HA1.py --dataset CLN025 --dataset_split_set_ID UinTr6
}

sampling() {
    # End-to-end sampling first generates coarse-grained structures with the CS1 model (dataset Diff_CS1_*_C1), then
    # the heavy atoms of each structure with the HA1 model, adds hydrogens and prunes the structures with outlier
    # GROMACS energies (dataset Diff_CS1_HA1_*_C1H1). Times are those of both steps. When the coarse-grained dataset
    # already exists, it is reused and only the heavy-atom step runs.
    # --n_samples train generates as many structures as the train split has (--n_samples test: the test split).

    # Main datasets
    # 2.3 h (coarse step: 0.7 h) -> datasets/generated/Diff_CS1_HA1_nup98_12_1_C1H1 (24,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train
    # 3.1 h (coarse step: 1.3 h) -> datasets/generated/Diff_CS1_HA1_nup98_24_1_C1H1 (12,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98_24 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train
    # 8.3 h (coarse step: 1.0 h) -> datasets/generated/Diff_CS1_HA1_CLN025_1_C1H1 (47,976 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train
    # 4.3 h (coarse step: 1.3 h) -> datasets/generated/Diff_CS1_HA1_RS_1_C1H1 (12,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset RS --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train
    # 1.6 h (coarse step: 0.5 h) -> datasets/generated/Diff_CS1_HA1_AAQAA3_1_C1H1 (12,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset AAQAA3 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train

    # Thermalized main datasets: each structure is solvated, energy-minimized and simulated for 100 ps with GROMACS.
    # CPU (--parallel runs one GROMACS process per core). Times measured in parallel on a multi-core workstation.
    # 30 h -> datasets/generated/Diff_CS1_HA1_nup98_12_1_C1H1_T100
    run python -m chemistry.thermalize --parallel --config T100 --dataset Diff_CS1_HA1_nup98_12_1_C1H1
    # 71 h -> datasets/generated/Diff_CS1_HA1_nup98_24_1_C1H1_T100
    run python -m chemistry.thermalize --parallel --config T100 --dataset Diff_CS1_HA1_nup98_24_1_C1H1
    # 52 h -> datasets/generated/Diff_CS1_HA1_CLN025_1_C1H1_U100
    run python -m chemistry.thermalize --parallel --config U100 --dataset Diff_CS1_HA1_CLN025_1_C1H1
    # 20 h -> datasets/generated/Diff_CS1_HA1_AAQAA3_1_C1H1_T100
    run python -m chemistry.thermalize --parallel --config T100 --dataset Diff_CS1_HA1_AAQAA3_1_C1H1
    # 28 h -> datasets/generated/Diff_CS1_HA1_RS_1_C1H1_T100
    run python -m chemistry.thermalize --parallel --config T100 --dataset Diff_CS1_HA1_RS_1_C1H1

    # Minimal datasets, generated with the epoch-2000 checkpoints of the minimal models (--model_epoch 2000)
    # 3.7 h -> datasets/generated/Diff_CS1_HA1_nup98_12_S1_C1H1 (40,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98_12 --dataset_split_set_ID S1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --model_epoch 2000 --pruning_method gmx_energy --n_samples test
    # 4.7 h -> datasets/generated/Diff_CS1_HA1_nup98_24_S1_C1H1 (20,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98_24 --dataset_split_set_ID S1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --model_epoch 2000 --pruning_method gmx_energy --n_samples test
    # 14.7 h -> datasets/generated/Diff_CS1_HA1_CLN025_S1_C1H1 (89,955 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --dataset_split_set_ID S1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --model_epoch 2000 --pruning_method gmx_energy --n_samples test
    # 6.7 h -> datasets/generated/Diff_CS1_HA1_RS_S1_C1H1 (20,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset RS --dataset_split_set_ID S1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --model_epoch 2000 --pruning_method gmx_energy --n_samples test
    # 2.4 h -> datasets/generated/Diff_CS1_HA1_AAQAA3_S1_C1H1 (20,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset AAQAA3 --dataset_split_set_ID S1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --model_epoch 2000 --pruning_method gmx_energy --n_samples test

    # Datasets of the capped nup98 12-mer simulated with other force fields
    # 1.2 h -> datasets/generated/Diff_CS1_HA1_nup98C_12_1_C1H1 (12,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98C_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train
    # 1.3 h -> datasets/generated/Diff_CS1_HA1_nup98AC_12_1_C1H1 (12,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98AC_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train

    # Dataset generated by the models without cross-product modules
    # 3.1 h -> datasets/generated/Diff_CS1_NoCP_HA1_NoCP_nup98_12_1_C1H1 (24,000 structures)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98_12 --configs_coarse config_CS1_NoCP.py --configs_fine config_HA1_NoCP.py --pruning_method gmx_energy --n_samples train

    # Effect of psi on heavy-atom sampling: heavy atoms generated from the MD structures of the train split
    # 1.6 h each -> datasets/generated/Diff_HA1_nup98_12_1_Psi{0,1,2,5,10} (24,000 structures each)
    run python -m models.generate --configs config_HA1.py --dataset nup98_12 --ID Psi0 --ref_dataset_split train --pruning_method gmx_energy --n_samples train --psi 0.0
    run python -m models.generate --configs config_HA1.py --dataset nup98_12 --ID Psi1 --ref_dataset_split train --pruning_method gmx_energy --n_samples train --psi 1.0
    run python -m models.generate --configs config_HA1.py --dataset nup98_12 --ID Psi2 --ref_dataset_split train --pruning_method gmx_energy --n_samples train --psi 2.0
    run python -m models.generate --configs config_HA1.py --dataset nup98_12 --ID Psi5 --ref_dataset_split train --pruning_method gmx_energy --n_samples train --psi 5.0
    run python -m models.generate --configs config_HA1.py --dataset nup98_12 --ID Psi10 --ref_dataset_split train --pruning_method gmx_energy --n_samples train --psi 10.0

    # Effect of psi on coarse-grained sampling: coarse-grained structures generated with each psi...
    # 0.7 h each -> datasets/generated/Diff_CS1_nup98_12_1_Psi{0,1,2,5,10} (24,000 structures each)
    run python -m models.generate --configs config_CS1.py --dataset nup98_12 --ID Psi0 --lambda0 1.0 --psi 0.0 --n_samples train
    run python -m models.generate --configs config_CS1.py --dataset nup98_12 --ID Psi1 --lambda0 1.0 --psi 1.0 --n_samples train
    run python -m models.generate --configs config_CS1.py --dataset nup98_12 --ID Psi2 --lambda0 1.0 --psi 2.0 --n_samples train
    run python -m models.generate --configs config_CS1.py --dataset nup98_12 --ID Psi5 --lambda0 1.0 --psi 5.0 --n_samples train
    run python -m models.generate --configs config_CS1.py --dataset nup98_12 --ID Psi10 --lambda0 1.0 --psi 10.0 --n_samples train
    # ...then their heavy atoms, all with psi=2.0
    # 1.6 h each (2.3-2.4 h with the coarse step) -> datasets/generated/Diff_CS1_HA1_nup98_12_1_Psi{0,1,2,5,10}_2
    # (24,000 structures each)
    run python -m models.generate --ID_coarse Psi0 --ID_fine _2 --dataset nup98_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train --psi 2.0
    run python -m models.generate --ID_coarse Psi1 --ID_fine _2 --dataset nup98_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train --psi 2.0
    run python -m models.generate --ID_coarse Psi2 --ID_fine _2 --dataset nup98_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train --psi 2.0
    run python -m models.generate --ID_coarse Psi5 --ID_fine _2 --dataset nup98_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train --psi 2.0
    run python -m models.generate --ID_coarse Psi10 --ID_fine _2 --dataset nup98_12 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples train --psi 2.0

    # Energy of the conditioners along the sampling trajectories of the heavy-atom model
    # 1.7 h -> datasets/generated/Diff_HA1_nup98_12_1_CondU (24,000 structures and their conditioner energies)
    run python -m models.generate --configs config_HA1.py --dataset nup98_12 --dataset_split_set_ID 1 --ID CondU --ref_dataset_split train --save_cond_U --n_samples train

    # Examples of denoising trajectories (5 structures each)
    # ~5 min each (not timed) -> datasets/generated/Traj_* (denoising trajectories of the coarse-grained and heavy-atom
    # models)
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98_12 --dataset_split_set_ID 1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --save_trajectory --pruning_method gmx_energy --n_samples 5
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset nup98_24 --dataset_split_set_ID 1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --save_trajectory --pruning_method gmx_energy --n_samples 5
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset RS --dataset_split_set_ID 1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --save_trajectory --pruning_method gmx_energy --n_samples 5
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --dataset_split_set_ID 1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --save_trajectory --pruning_method gmx_energy --n_samples 5
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset AAQAA3 --dataset_split_set_ID 1 --configs_coarse config_CS1.py --configs_fine config_HA1.py --save_trajectory --pruning_method gmx_energy --n_samples 5

    # CLN025 datasets generated by the models trained on structures selected by fold state.
    # Coarse-grained structures (~0.5 h each, estimated from the coarse step of Diff_CS1_HA1_CLN025_1_C1H1)
    # -> datasets/generated/Diff_CS1_CLN025_<split set>_C1 (25,000 structures each)
    # then heavy atoms (time with the coarse step, as recorded in the dataset)
    # -> datasets/generated/Diff_CS1_HA1_CLN025_<split set>_C1H1 (25,000 structures each)
    # 4.8 h
    run python -m models.generate --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID FinTr2_5 --ID C1 --n_samples 25000
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --dataset_split_set_ID FinTr2_5 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples 25000
    # 4.8 h
    run python -m models.generate --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID FinTr3 --ID C1 --n_samples 25000
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --dataset_split_set_ID FinTr3 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples 25000
    # 3.4 h
    run python -m models.generate --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID UinTr4 --ID C1 --n_samples 25000
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --dataset_split_set_ID UinTr4 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples 25000
    # 3.3 h
    run python -m models.generate --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID UinTr5 --ID C1 --n_samples 25000
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --dataset_split_set_ID UinTr5 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples 25000
    # 3.2 h
    run python -m models.generate --configs config_CS1.py --dataset CLN025 --dataset_split_set_ID UinTr6 --ID C1 --n_samples 25000
    run python -m models.generate --ID_coarse C1 --ID_fine H1 --dataset CLN025 --dataset_split_set_ID UinTr6 --configs_coarse config_CS1.py --configs_fine config_HA1.py --pruning_method gmx_energy --n_samples 25000
}

figures() {
    # Figures 3-5 of the main text (time not measured; downloads the 5 main generated datasets and their processed
    # datasets if missing)
    # -> plots/figures_main/figure3.pdf, figure4.pdf and figure5.pdf
    run python -m figures.main_figures
    # The 14 figures of the Supplementary Information (time not measured; downloads the 34 generated datasets (4.6 GB,
    # ~22 min), the 9 processed datasets (3.7 GB, ~28 min) and the model weights if missing)
    # -> plots/figures_SI/*.pdf
    run python -m figures.SI_figures
}

tiers=("${@:-figures}")
if [[ " ${tiers[*]} " == *" all "* ]]; then
    tiers=(processing training sampling figures)
fi
for tier in "${tiers[@]}"; do
    case "$tier" in
        processing|training|sampling|figures) "$tier" ;;
        *) echo "Unknown tier '$tier'. Choose among: figures, sampling, training, processing, all." >&2; exit 1 ;;
    esac
done
