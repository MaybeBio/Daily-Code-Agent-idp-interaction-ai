# β-Autoencoder for IDP conformational landscapes

Compress the conformational ensemble of an intrinsically disordered protein (IDP) from a molecular dynamics (MD) simulation into a **2-D latent space** with a β-variational autoencoder (TensorFlow/Keras), and use the latent coordinates to draw free-energy landscapes.

```mermaid
flowchart LR
    A["GROMACS trajectory<br/>prot.gro + prodrun.xtc"] --> B["01_get_distances.py<br/>pairwise bead distances"]
    B --> C["02_normalize.py<br/>X_scaled.npy + scaler.save"]
    C --> D["03_train_beta_vae.py<br/>β-VAE, 2-D latent space"]
    D --> E["latent coordinates<br/>free-energy landscape<br/>training-loss curve"]
```

<!-- TODO: add one or two sentences on the system (protein name / length, force field, temperature, simulation length). -->

## Repository structure

```
beta-autoencoder-idp/
├── README.md
├── requirements.txt
├── scripts/
│   ├── 01_get_distances.py       # trajectory -> pairwise distance features
│   ├── 02_normalize.py           # features -> X_scaled.npy, scaler.save
│   └── 03_train_beta_vae.py      # β-VAE training, latent space, free-energy landscape
├── data/
│   ├── README.md                 # description of every data file
│   ├── raw/                      # GROMACS input: prot.gro, prodrun.xtc, ...
│   └── features/                 # idp_distances*.npy, X_scaled.npy, scaler.save
└── results/
    ├── latent_coordinates/       # latent coordinates (.npy)
    ├── latent_scatter/           # latent-space scatter plots
    ├── free_energy/              # free-energy landscapes
    └── training_loss/            # training-loss curves
```

Large simulation files are **not** stored in Git, see [`data/README.md`](https://github.com/bhupen-001/Beta-autoencoder-IDP/blob/HEAD/data/README.md).

## Workflow

All scripts find their files relative to the repository root, so they can be started from any directory.

| Step | Script | Input | Output |
|---|---|---|---|
| 1 | `scripts/01_get_distances.py` | `data/raw/prot.gro`, `data/raw/prodrun.xtc` | `data/features/idp_distances3nd.npy` |
| 2 | `scripts/02_normalize.py` | `data/features/idp_distances*.npy` | `data/features/X_scaled.npy`, `data/features/scaler.save` |
| 3 | `scripts/03_train_beta_vae.py` | `data/features/X_scaled.npy` | `results/…` |

```bash
pip install -r requirements.txt

python scripts/01_get_distances.py
python scripts/02_normalize.py
python scripts/03_train_beta_vae.py
```

### 1. Features: pairwise distances

For every frame, the distances between all pairs of backbone (`BB`) beads are computed with MDAnalysis and SciPy (`pdist`). Only every `STRIDE`-th bead is used (`STRIDE = 3` in the script; with 2 the output is called `idp_distances2nd.npy`). With *n* beads this gives *n(n−1)/2* features per frame; distances are in Å.

The molecule must be whole in the trajectory (no periodic-boundary jumps). If `prodrun.xtc` is not, use the PBC-corrected `prodrun_nopbc.xtc` and set `TRAJECTORY` in the script.

### 2. Normalisation

`scripts/02_normalize.py` scales the distance features and writes the result to `X_scaled.npy`. The fitted scaler is stored in `scaler.save` so that new data can be transformed in the same way. <!-- TODO: state which scaler is used (e.g. StandardScaler / MinMaxScaler). -->

### 3. β-VAE

The encoder maps each frame to the mean μ and the log-variance of a 2-D Gaussian. A latent point *z = μ + σ·ε* is decoded back to the input features. The loss is

```
loss = MSE(x, x_recon) + β · KL( N(μ, σ²) ‖ N(0, 1) )
```

and the latent coordinates that are saved and plotted are the means μ.

| Setting | Value |
|---|---|
| Encoder | 512 → 512 → 256 → 128 (tanh) → μ, log σ² (linear) |
| Latent dimension | 2 |
| Decoder | 128 → 256 → 512 → 512 (tanh) → linear output |
| Weight initialisation | Glorot uniform |
| β | `1e-12` (`0.01` is left as a comment) |
| Optimiser | Adam, learning rate 1e-4 |
| Epochs / batch size | 200 / 256 |
| Free-energy plot | PyEMMA `plot_free_energy`, 300 bins, kT = 2.479 kJ/mol (298 K) |

The settings are defined in `main()` and in the default arguments of `train()` in `03_train_beta_vae.py`.
With β = 1e-12 the KL term is practically switched off, so the model behaves like a plain autoencoder with a 2-D bottleneck; larger β pushes the latent distribution towards N(0, 1) at the expense of the reconstruction.
The β value is part of every output file name (e.g. `free_energy_landscape_beta1e-12.png`), so runs with different β do not overwrite each other.

## Results

<!-- TODO: replace the three example figures by the outputs of one final run (the file names then contain β). -->

| Latent space | Free-energy landscape | Training loss |
|---|---|---|
| ![Latent space](https://github.com/bhupen-001/Beta-autoencoder-IDP/raw/HEAD/results/latent_scatter/latent_scatter0.1_3.png) | ![Free-energy landscape](https://github.com/bhupen-001/Beta-autoencoder-IDP/raw/HEAD/results/free_energy/free_energy_landscape0.1_3.png) | ![Training loss](https://github.com/bhupen-001/Beta-autoencoder-IDP/raw/HEAD/results/training_loss/training_loss0.5_2.png) |

The free-energy landscape is F = −kT ln p(z₁, z₂) in kJ/mol, computed from the latent coordinates with PyEMMA.

## Notes

* **Scale of β.** Both terms of the loss are averaged (over frames and features / latent dimensions) instead of summed. Relative to a summed squared error, the KL term is therefore weighted by about β·D/L, with D input features and L latent dimensions. β values are thus not directly comparable with those in the literature.
* **Shuffling.** Training data are shuffled with a buffer of 2000 frames. For trajectories with many more frames this is only a local shuffle.
* **Free energy.** The landscape uses all frames with equal weight (valid for an unbiased simulation) and assumes T = 298 K. Adjust `kT` in `plot_free_energy()` if the simulation temperature differs.
* **Training.** There is no validation set; only the training loss is recorded. The trained network is not saved, only the latent coordinates and the figures.
* **Reproducibility.** No random seeds are set.

## Optional: Markov state model on the latent space

The latent coordinates keep the frame order of the trajectory and can be used for a Markov state model, for example with PyEMMA:

```python
import numpy as np
import pyemma

z = np.load("results/latent_coordinates/latent_coordinates_beta1e-12.npy")   # (n_frames, 2)
clusters = pyemma.coordinates.cluster_kmeans(z, k=100, fixed_seed=42)
msm = pyemma.msm.estimate_markov_model(clusters.dtrajs, lag=10)              # lag in frames
```

Choose the lag time from an implied-timescales plot (`pyemma.msm.its`, `pyemma.plots.plot_implied_timescales`).

## References

* I. Higgins et al., *β-VAE: Learning basic visual concepts with a constrained variational framework*, ICLR 2017.
* N. Michaud-Agrawal et al., *MDAnalysis: A toolkit for the analysis of molecular dynamics simulations*, J. Comput. Chem. 32, 2319 (2011).
* M. K. Scherer et al., *PyEMMA 2: A software package for estimation, validation, and analysis of Markov models*, J. Chem. Theory Comput. 11, 5525 (2015).
