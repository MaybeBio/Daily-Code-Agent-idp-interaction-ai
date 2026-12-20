# Model card: Zephyr

Zephyr is a generative diffusion model that samples heavy-atom structural ensembles of disordered proteins.
It is trained on structures from molecular dynamics (MD) trajectories of a single protein sequence.

This card follows the structure proposed in Mitchell et al. (2019),
["Model Cards for Model Reporting"](https://doi.org/10.1145/3287560.3287596).

## Model details

* **Developers:** Olivier Trottier, Jack H. Gwozdecky and Sarah Rauscher (University of Toronto).
* **Model type:** score-based diffusion model built on graph neural networks
  that are equivariant to rotations and translations (SE(3)). The networks are not equivariant to reflections, since
  the cross-product layers distinguish mirror images.
* **Version:** the models used in the associated publication (configurations `CS1` and `HA1`, trained for 4000 epochs;
  see [Model weights](#model-weights) for the epoch-2000 checkpoints used for the minimal-data experiments).
* **License:** MIT (see [LICENSE](https://github.com/rauscher-lab/zephyr/blob/HEAD/LICENSE)).
* **Paper:** Trottier, Gwozdecky and Rauscher (2026), "Generating Structural Ensembles of Disordered Proteins with
  Diffusion Models", [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.10.02.756250v1).
* **Code:** https://github.com/rauscher-lab/zephyr

### Architecture

A structure is generated in two stages by two separately trained networks:

1. **Coarse-structure model (`CS1`)**: generates a coarse-grained structure with two beads per residue, one backbone
   bead centred on the alpha-carbon and one sidechain bead (`c_alpha_sidechain` element class).
2. **Fine-structure model (`HA1`)**: generates the positions of all heavy atoms (`heavy_atoms` element class),
   conditioned on the coarse structure from stage 1.

Both networks share the same design ([`configs/config_CS1.py`](https://github.com/rauscher-lab/zephyr/blob/HEAD/configs/config_CS1.py),
[`configs/config_HA1.py`](https://github.com/rauscher-lab/zephyr/blob/HEAD/configs/config_HA1.py)):

* Equivariant graph neural network with 10 message-passing layers and 10 equivariant cross-product layers
  (`ECPL`), node and edge latent dimensions of 64, and layer normalization.
* Diffusion framework: EDM (Karras et al., 2022) with a log-SNR-linear noise schedule and 1000 diffusion steps.
* Sampling: stochastic differential equation (SDE) sampler with parameters ψ and λ₀
  (`psi=10`, `lambda0=1` for `CS1`; `psi=2`, `lambda0=1` for `HA1`), following the low-temperature SDE sampler of
  Chroma ([Ingraham et al., 2023](https://doi.org/10.1038/s41586-023-06728-8)). The conditioners below also follow
  Chroma's conditioner framework.
* Conditioning inputs: atom/bead type, residue type and sequence position (`CS1`); atom type, backbone membership,
  bonds and force-field Lennard-Jones and charge parameters (`HA1`).
* During sampling, `HA1` also uses conditioners that keep generated atoms close to their coarse-grained bead,
  keep bond lengths and angles within physical bounds and prevent atoms from coming too close to each other
  (`coarse_center_dist`, `bond_length_bounds`, `bond_angle_enddist_bounds`, `LJ_local_pdist_min_0.2`). Generated structures can be pruned by their GROMACS energy
  (`--pruning_method gmx_energy`).
* Size: about 0.76 million parameters per network.

An ablated variant without cross-product layers (`CS1_NoCP`, `HA1_NoCP`, latent dimension 75) is described in the
paper.

## Intended use

* **Primary use:** generating structural ensembles of a disordered protein (or peptide) whose MD ensemble was used to
  train the model, at a much lower cost than running new MD simulations.
* **Users:** researchers studying the conformational ensembles of disordered proteins.
* **Out of scope:**
  * Proteins or sequences other than the training sequence. Each model is trained on a single sequence and is not
    expected to transfer to other sequences.
  * Folded proteins, protein complexes and conditions (temperature, solvent, force field) that differ from the
    training MD simulations.
  * Kinetics or dynamics. The model samples independent structures and does not generate time-correlated
    trajectories.

## Training data

Each model is trained on structures from MD trajectories of one system:

| System | Processed dataset | Force field and water model | Trajectories |
|---|---|---|---|
| Nup98 FG-repeat fragment (12 residues) | `nup98_12` | CHARMM36m (`charmm36-nov2018`), TIP3P | 12 |
| Nup98 FG-repeat fragment (24 residues) | `nup98_24` | CHARMM36m (`charmm36-nov2018`), TIP3P | 12 |
| RS peptide | `RS` | CHARMM36m (`charmm36-nov2018`), TIP3P | 12 |
| (AAQAA)₃ peptide | `AAQAA3` | Amber ff14SB (`amber14sb_OL15`), TIP3P | 12 |
| Capped Nup98 fragment (12 residues) | `nup98C_12` | CHARMM36m (`charmm36-nov2018`), TIP3P | 12 |
| Capped Nup98 fragment (12 residues) | `nup98AC_12` | Amber ff14SB (`amber14sb_OL15`), TIP3P | 12 |
| Chignolin variant CLN025 | `CLN025` | CHARMM22*, TIP3P, 340 K (D. E. Shaw Research, [Lindorff-Larsen et al., 2011](https://doi.org/10.1126/science.1208351)) | 53 |

The simulations of all systems except CLN025 were run with GROMACS at 298 K and 1 bar (v-rescale thermostat,
Parrinello-Rahman barostat, bonds to hydrogen constrained). The input files are included with the MD trajectories on
Zenodo and Figshare, and the simulations are described in the Supplementary Information. The CLN025 trajectories are proprietary,
so the published `CLN025` dataset has its atom positions removed (see the [README](https://github.com/rauscher-lab/zephyr/blob/HEAD/README.md)). The capped Nup98
datasets (`nup98C_12`, `nup98AC_12`) are used to compare force fields.

All processed datasets are available on [Zenodo](https://zenodo.org/records/23224748) and
[Figshare](https://doi.org/10.6084/m9.figshare.35247592), and are downloaded automatically by the code (see the [README](https://github.com/rauscher-lab/zephyr/blob/HEAD/README.md#datasets)). Processing steps are implemented in
[`data/process.py`](https://github.com/rauscher-lab/zephyr/blob/HEAD/data/process.py) and described in the Supplementary Information.

**Data splits.** Structures are split into training, validation and test sets at the trajectory level, by randomly
assigning whole MD trajectories to each set. For all systems except CLN025, the MD trajectories were independently
initialized. For CLN025, the 2-microsecond trajectories each originate from a single 106-microsecond trajectory.
Splitting at the trajectory level avoids assigning structures from the same trajectory segment to different sets,
although temporal correlations between segments may remain for CLN025. For the systems with 12 trajectories, the default
split set (`1`) assigns 6 trajectories to training, 1 to validation and 5 to test (for `nup98_12`: 24,000 training,
4,000 validation and 20,000 test structures). The trajectories in each split are listed in
[`data/datasets_splits.json`](https://github.com/rauscher-lab/zephyr/blob/HEAD/data/datasets_splits.json). Additional split sets are used for the minimal-data
experiments (`S1`) and for the CLN025 experiments (`FinTr2_5`, `FinTr3`, `UinTr4`, `UinTr5`, `UinTr6`). The CLN025 sets
are not split by trajectory: they put folded (`FinTr`) or unfolded (`UinTr`) structures in the training set, using a
cutoff on the RMSD to the folded NMR structure (PDB 2RVD), and split the remaining structures randomly into validation
and test sets.

## Training procedure

* Optimizer: Adam (β = (0.9, 0.9), no weight decay), batch size 64, 32 batches per epoch, 4000 epochs.
* Learning rate: linear warm-up from 1e-4 to 1e-3 over the first 1000 epochs, constant at 1e-3, then exponential
  decay to 1e-4 and 1e-5 (decay from epoch 2500 for `CS1` and from epoch 2000 for `HA1`).
* An exponential moving average (EMA, β = 0.999) of the weights is kept and used for evaluation and sampling.
* `HA1` is trained with automatic mixed precision (float16).
* Random seed: 1.
* Commands for all training runs of the paper are listed in [`run_all.sh`](https://github.com/rauscher-lab/zephyr/blob/HEAD/run_all.sh).

## Evaluation

Generated ensembles are compared with the MD ensembles of the test trajectories. The metrics include:

* local geometry: bond lengths, bond angles and backbone dihedral angles (Ramachandran distributions and dihedral
  states), with Jensen-Shannon distances between the generated and MD distributions;
* force-field energy terms computed with GROMACS: bonds, angles, dihedrals (proper, improper and CMAP), short-range
  Lennard-Jones and Coulomb, and the total energy;
* global structure: radius of gyration and hydrogen-bond maps;
* cost: sampling time compared with the MD simulation rate.

The metrics are described in the main text and Supplementary Information.
Results are reported in the paper. There is no community benchmark for all-atom ensembles of disordered proteins.
The model is compared with MD, the current reference method for these ensembles.

Code to compute the metrics is in [`analysis/`](https://github.com/rauscher-lab/zephyr/blob/HEAD/analysis); an example is given in
[`analysis/analysis_tutorial.py`](https://github.com/rauscher-lab/zephyr/blob/HEAD/analysis/analysis_tutorial.py).

## Limitations and biases

* The model reproduces the ensemble of its training MD data, including any bias of the force field and any
  incomplete sampling of the MD simulations. These biases are discussed in the paper; no mitigation was applied.
* One model must be trained per sequence, which requires MD data for that sequence.
* Generated structures can contain local geometry errors (e.g. clashes or distorted bonds). Two optional steps
  address this. Pruning (`--pruning_method gmx_energy`) removes generated structures whose GROMACS energy terms are
  more than 5 standard deviations from the mean of the training structures. Thermalization (`chemistry.thermalize`)
  solvates each structure, minimizes its energy and runs a short MD simulation (100 ps at 298 K; 340 K for CLN025).
* The interpretability of the model was not studied.

## Compute

Training and sampling times for the models of the paper (from
[`data/benchmarking/training_sampling_times.json`](https://github.com/rauscher-lab/zephyr/blob/HEAD/data/benchmarking/training_sampling_times.json)), on
one NVIDIA RTX 6000 Ada Generation GPU (48 GB):

| System | `CS1` training (h) | `HA1` training (h) | Sampling, `CS1` + `HA1` (h per 10,000 structures) |
|---|---|---|---|
| `nup98_12` | 2.2 | 3.1 | 1.0 |
| `nup98_24` | 3.6 | 4.4 | 2.6 |
| `CLN025` | 3.5 | 8.3 | 1.7 |
| `RS` | 3.5 | 7.3 | 3.6 |
| `AAQAA3` | 1.8 | 2.8 | 1.3 |

For comparison, the MD simulation rates of the same systems are in
[`data/benchmarking/md_benchmarking.json`](https://github.com/rauscher-lab/zephyr/blob/HEAD/data/benchmarking/md_benchmarking.json).

## Model weights

Weights are stored on [Zenodo](https://zenodo.org/records/23224748) and [Figshare](https://doi.org/10.6084/m9.figshare.35247592) in
`model_weights.zip` (46 files, 0.5 GB) and are downloaded automatically when needed (see the [README](https://github.com/rauscher-lab/zephyr/blob/HEAD/README.md#weights)). Files are named
`<model>_<dataset>_<split set>.pth`, for example `CS1_nup98_12_1.pth` and `HA1_nup98_12_1.pth`.
Each file is a full training checkpoint: network weights, EMA weights, optimizer and scheduler state, training
statistics per epoch, and random number generator states.

Every file is the final checkpoint (epoch 4000), except the files ending in `_S1_2000.pth`. These are the
epoch-2000 checkpoints of the `S1` models, which were used to generate the minimal-data datasets
(`--model_epoch 2000` in [`run_all.sh`](https://github.com/rauscher-lab/zephyr/blob/HEAD/run_all.sh)). Both the epoch-2000 and the final `S1` checkpoints are provided.

Each of the following is available for both `CS1` and `HA1`:

| Dataset | Split sets |
|---|---|
| `nup98_12` | `1`, `S1` (epochs 2000 and 4000) |
| `nup98_24` | `1`, `S1` (epochs 2000 and 4000) |
| `RS` | `1`, `S1` (epochs 2000 and 4000) |
| `AAQAA3` | `1`, `S1` (epochs 2000 and 4000) |
| `CLN025` | `1`, `S1` (epochs 2000 and 4000), `FinTr2_5`, `FinTr3`, `UinTr4`, `UinTr5`, `UinTr6` |
| `nup98C_12` | `1` |
| `nup98AC_12` | `1` |

The ablated models without cross-product layers are `CS1_NoCP_nup98_12_1.pth` and `HA1_NoCP_nup98_12_1.pth`.

## Citation

```
Olivier Trottier, Jack H. Gwozdecky and Sarah Rauscher (2026).
Generating Structural Ensembles of Disordered Proteins with Diffusion Models. bioRxiv.
https://www.biorxiv.org/content/10.64898/2026.10.02.756250v1
```
