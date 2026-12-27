

This page documents **ThermoMaps (TM)** — the third and final stage of the `learning_thermodynamics` module (pipeline module 4). TM trains a temperature-conditioned diffusion model over the SPIB reaction-coordinate space. Once trained, the model can generate latent-state samples at *any* temperature, including temperatures that were never simulated directly. This page covers the training stage only: generation and nearest-neighbour backmapping live in module 5 and are documented in [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping).

Sources: [README.md](learning_thermodynamics/tm/README.md#L1-L8), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L1-L6)

## Role in the Pipeline: Inputs, Outputs, and the Module-4 → 5 Contract

TM sits at the end of the learning cascade. Upstream, per-temperature MD trajectories (see [MD Campaign Orchestration](10-md-campaign-orchestration)) are reduced by AMINO ([AMINO Feature Reduction](13-amino-feature-reduction)) and mapped to metastable reaction coordinates by SPIB ([SPIB Reaction Coordinates and Metastable States](14-spib-reaction-coordinates-and-metastable-states)). TM consumes the per-trajectory SPIB representations together with `tm_manifest.json` — the explicit file→temperature contract — and emits a trained checkpoint plus `run_metadata.pt`. That metadata file is the *entire* interface to module 5: it holds everything needed to reconstruct the model and map generated samples back to physical units.

```
Input:  runs/<system>/<run_id>/learning_thermodynamics/spib/
          (per-trajectory representations + tm_manifest.json)
Output: runs/<system>/<run_id>/learning_thermodynamics/tm_seed<SEED>/
          models/                          trained checkpoints
          outputs/training/run_metadata.pt normalization, temperature scaling,
                                            and model configuration
```

The following diagram (Mermaid; renders in any Mermaid-capable viewer) shows where TM training sits in the end-to-end data flow — solid arrows are file handoffs, and the highlighted node is this page:

```mermaid
flowchart LR
    A[Multi-temperature MD trajectories] --> B[AMINO feature reduction]
    B --> C[SPIB latent space + tm_manifest.json]
    C --> D{{"ThermoMaps training\n(this stage)"}}
    D --> E[(run_metadata.pt\n+ checkpoints)]
    E --> F[Module 5: sampling at any T]
    F --> G[Backmapping to all-atom]
    G --> H[Ensemble validation]
```

![IDPAnneal pipeline overview](https://github.com/tiwarylab/IDPAnneal/blob/main/docs/fig1_idpanneal.png?raw=true)

Sources: [README.md](learning_thermodynamics/tm/README.md#L10-L17), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L96-L99)

## The expTM Joint State: How Thermodynamics Enters the Diffusion

TM implements the **exponentially tilted ThermoMaps (expTM)** formulation. The diffused state is not just the latent coordinate `x`, but a **joint state** `(x, eta)` with `eta = (alpha, beta^{-1})` — the thermodynamic tilt and inverse temperature. Concretely, the implementation stores this state in three stacked channels: `coordinate` (the feature state), `fluctuation` (the thermal control `beta^{-1}`), and `mean` (the mean-shifting control such as pressure). Because the noise-prediction network sees all three channels at once, a single model learns *coupled* corrections to the feature and thermodynamic-control fields — temperature conditioning is structural, not a scalar input appended to the network.

Sources: [diffusion_process.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_process.py#L1-L10), [diffusion_model.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_model.py#L1-L15), [backbone.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/backbone.py#L1-L8)

| Channel index | Role | Manuscript symbol | Reference factor | Per-frame value from loader |
|---|---|---|---|---|
| 0 — `coordinate` | Feature state `x` | `x` | `Normal(pressures, temperatures)` | z-scored SPIB latent (d=2 by default) |
| 1 — `fluctuation` | Thermal control | `beta^{-1}` | unit Gaussian | scaled temperature (linear map to positive variance) |
| 2 — `mean` | Mean-shift control | `alpha` (NPT: `-P`) | unit Gaussian | scaled pressure (min–max map to `[-1, 1]`) |

Sources: [prior.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/prior.py#L49-L67), [train_tm.py](learning_thermodynamics/tm/thermodynamic-maps/runfile/train_tm.py#L198-L205), [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L401-L421)

Two scaling functions bridge physical and model units. `scale_temperature` linearly maps physical kelvin to a **positive model variance** on `[scaled_temperature_min, scaled_temperature_max]` (defaults 1–15 in `tm.yaml`); positivity matters because the scaled value is used directly as the prior's variance. `scale_pressure` min–max maps pressure to `[-1, 1]`. The API deliberately reuses physics vocabulary: datasets yield `(index, temperatures, pressures, sample)`, where `temperatures` denotes the model variance proportional to `beta^{-1}` and `pressures` denotes the completed-square Gaussian mean used by the NPT-oriented interface.

Sources: [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L14-L57), [config/tm.yaml](learning_thermodynamics/tm/config/tm.yaml#L16-L19), [diffusion_model.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_model.py#L1-L15)

## Core Components and Their Interactions

The training stage is assembled from five collaborating classes, glued together by the `train_tm.py` entry point. The next diagram is a Mermaid class-interaction view: **DiffusionTrainer** orchestrates each step, pulling joint states from the dataset, asking **VPDiffusion** for forward marginals, using the **prior** as the noise source, and pushing predictions through the **ConvBackbone**-wrapped **Unet1D**:

```mermaid
classDiagram
    class NumpyTrajectoryDataset {
        +from_manifest(tm_manifest.json)
        +z-score standardization
        +(index, temps, press, sample) items
    }
    class VPDiffusion {
        +cosine/polynomial schedule
        +kernel("jump"/"reverse_jump"/...)
    }
    class GlobalEquilibriumHarmonicPrior {
        +sample(batch, pressures, temperatures)
        +log_likelihood(samples, pressures, temperatures)
    }
    class ConvBackbone {
        +Unet1D model
        +Adam optimizer + MultiStepLR
        +save_state checkpoints
    }
    class DiffusionTrainer {
        +noise_batch()
        +denoise_batch()
        +train(epochs, loss_type, batch_size)
    }
    DiffusionTrainer --> NumpyTrajectoryDataset : batches
    DiffusionTrainer --> VPDiffusion : forward marginals
    DiffusionTrainer --> GlobalEquilibriumHarmonicPrior : prior kwargs
    DiffusionTrainer --> ConvBackbone : denoise + optimize
    ConvBackbone *-- Unet1D
```

| Component | Location | Responsibility |
|---|---|---|
| `NumpyTrajectoryDataset` | `src/tm/core/loader.py` | Manifest-driven loading, condition scaling, z-score standardization, 3-channel stacking |
| `VPDiffusion` | `src/tm/core/diffusion_process.py` | Discrete variance-preserving schedule + forward/reverse kernels |
| `Unet1D` + `ConvBackbone` | `src/tm/architectures/unet_1d.py`, `src/tm/core/backbone.py` | Noise prediction over the joint state; optimizer, scheduler, checkpoints, spatial interpolation |
| `GlobalEquilibriumHarmonicPrior` | `src/tm/core/prior.py` | Tilted `Normal(pressures, temperatures)` reference; `sample` and `log_likelihood` |
| `DiffusionTrainer` | `src/tm/core/diffusion_model.py` | Training loop, loss computation, checkpoint policy |
| `DiffusionSampler` | `src/tm/core/diffusion_model.py` | Reverse transport between ensemble and reference (consumed downstream by module 5) |
| `train_tm.py` | `runfile/` | CLI assembly, validation, metadata persistence |

Sources: [train_tm.py](learning_thermodynamics/tm/thermodynamic-maps/runfile/train_tm.py#L171-L205), [diffusion_model.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_model.py#L360-L393)

## The Tilted Prior as the Noise Source

The architectural signature of expTM is *what plays the role of the Gaussian noise*. In a standard diffusion model, the forward marginal is `x_t = sqrt(bar_alpha_t) x_0 + sqrt(1 - bar_alpha_t) eps` with `eps ~ N(0, I)`. Here, the `_forward_kernel_jump` draws `eps` from the **thermodynamically parameterized reference**: coordinate channels get `Normal(mean=pressures, variance=temperatures)` — the exponentially tilted harmonic prior, where under the manuscript's NPT convention `alpha = -P` so the completed-square mean is `P` — while the explicit `fluctuation` and `mean` channels get unit-Gaussian factors. The reverse process then learns to transport reference samples at a chosen `(T, P)` back to the learned ensemble at that condition, which is precisely what enables generation at unsimulated temperatures.

> [!TIP]
> Do not conflate the two "alpha/beta" vocabularies: `alpha_t`/`beta_t` and `bar_alpha_t` in `diffusion_process.py` are **diffusion-schedule coefficients**, entirely distinct from the manuscript's thermodynamic tilt `alpha` and inverse temperature `beta` carried in the joint-state channels.

Sources: [diffusion_process.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_process.py#L212-L225), [prior.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/prior.py#L69-L131)

All four kernel modes funnel through the same cumulative VP schedule built from a cosine (default) or polynomial noise schedule registered in `NOISE_FUNCS`. The `step()` wrapper additionally snaps explicit control channels back to the requested bath condition while the learned map updates the full joint state.

| Mode | Caller | Closed form | Returns |
|---|---|---|---|
| `"jump"` | Training via `noise_batch` | `x_t = sqrt(bar_alpha_t)·x0 + sqrt(1−bar_alpha_t)·eps_prior` | `(x_t, eps, None)` |
| `"forward"` (prior noise) | One Markov step | `x_{t+1} = sqrt(alpha_t)·x_t + sqrt(1−alpha_t)·eps_prior` | `(x_{t+1}, eps, None)` |
| `"forward"` (network noise) | Likelihood tracking | Reconstruct `x0_t` from network prediction, re-noise to `t_next` | `(x_{t+1}, eps_pred, None)` |
| `"reverse"` | Ancestral sampling | `x_{t-1} = sqrt(bar_alpha_{t-1})·x0_t + sqrt(1−bar_alpha_{t-1})·eps_pred` | `(x_{t-1}, eps_pred, None)` |
| `"reverse_jump"` | Training via `denoise_batch` | `x0_t = (x_t − sqrt(1−bar_alpha_t)·eps_pred) / sqrt(bar_alpha_t)` | `(x0_t, eps_pred, None)` |

Sources: [diffusion_process.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_process.py#L15-L79), [diffusion_process.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_process.py#L156-L210), [diffusion_process.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_process.py#L282-L338), [diffusion_process.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_process.py#L341-L412)

## Manifest-Driven Dataset Construction

TM never infers the file→temperature assignment from filenames or positional order. `load_manifest` reads `tm_manifest.json` (written by the SPIB prep stage), returning entries `{traj, temp, pressure, file}` sorted by SPIB trajectory index, and `NumpyTrajectoryDataset.from_manifest` builds **one condition per trajectory** — temperature is the active condition and pressure defaults to 0 unless the manifest sets it. This is the robust SPIB-driven path; the positional `traj<index>` layout with `--temperatures/--pressures` lists survives only for standalone grid experiments (note `DEFAULT_TEMPERATURES` in the runfile for that mode).

Sources: [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L100-L114), [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L192-L232), [train_tm.py](learning_thermodynamics/tm/thermodynamic-maps/runfile/train_tm.py#L18-L27)

Failure policy is explicit and configurable. With `strict: true` (the default in `tm.yaml`), any manifest file missing on disk raises `FileNotFoundError` — a training run is guaranteed to use the complete dataset. With `strict: false` (surfaced as `--no-strict`), missing files are skipped with a warning, tolerating uneven MD coverage. Each loaded file must be a 2D `(frames, latent_dim)` array sharing the same latent dimension as every other file; empty files and dimension mismatches hard-fail immediately.

Sources: [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L234-L280), [config/tm.yaml](learning_thermodynamics/tm/config/tm.yaml#L20-L22), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L82-L83)

After loading, `_finalize` computes a **global z-score** (`coordinate_mean`, `coordinate_std`) across all frames of all trajectories and raises on zero-variance latent dimensions — these statistics are later frozen into `run_metadata.pt` so module 5 can invert them. Per item, `__getitem__` stacks `(coordinates, temperature_channel, pressure_channel)` into a `(3, latent_dim)` sample; `perturb_scale` optionally adds Gaussian noise to the thermal channel (default `0.0` in the pipeline config).

Sources: [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L282-L295), [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L401-L421), [config/tm.yaml](learning_thermodynamics/tm/config/tm.yaml#L16-L20)

## Training Procedure

`train_tm.py:run()` executes a fixed, linearly readable sequence: seed everything (Python, NumPy, PyTorch, CUDA), build the dataset, refuse datasets smaller than `train_batch_size`, assemble components, train, and persist `run_metadata.pt`. Component construction pins the architecture knobs: `Unet1D(dim=model_dim, num_resolutions, self_condition=True, learned_sinusoidal_cond=True, resnet_block_groups=8)` over 3 input channels, a `ConvBackbone` that interpolates the spatial length to the nearest value divisible by 8, `VPDiffusion(diffusion_timesteps)` on the cosine schedule, and `GlobalEquilibriumHarmonicPrior` with the canonical channel map. `validate_args` rejects non-positive sizes and any `model_dim` not divisible by 8 (a GroupNorm constraint).

Sources: [train_tm.py](learning_thermodynamics/tm/thermodynamic-maps/runfile/train_tm.py#L233-L266), [train_tm.py](learning_thermodynamics/tm/thermodynamic-maps/runfile/train_tm.py#L98-L121), [train_tm.py](learning_thermodynamics/tm/thermodynamic-maps/runfile/train_tm.py#L171-L205)

The following Mermaid flowchart (reads top-to-bottom) traces one training step inside `DiffusionTrainer.train`:

```mermaid
flowchart TD
    A["Batch from DataLoader (sampler = RandomSampler)"] --> B["t ~ randint[0, T-2], shape (B,)"]
    B --> C["noise_batch: eps ~ prior(pressures, temperatures)\nx_t = sqrt(bar_alpha_t)·x0 + sqrt(1-bar_alpha_t)·eps"]
    C --> D["Unet1D(x_t, bar_alpha_t) → eps_pred"]
    D --> E["L2 loss on (eps, eps_pred), grad-clip norm 1.0"]
    E --> F["Adam (amsgrad, eps=1e-9) step\nMultiStepLR @ milestone 300, gamma 0.1"]
```

Optimization details worth knowing at this level: the trainer is instantiated with `network_pred_type="noise"` (targets are the drawn prior noise, not clean data), incomplete final batches are skipped (`b.size(0) != batch_size`), and gradient norms are clipped to 1.0 before each Adam step owned by the backbone. Only the `"l2"` and `"smooth_l1"` loss branches are usable — the L1/VLB branches reference undefined local names. Optional `test_loader` evaluation is supported but the pipeline passes none.

Sources: [diffusion_model.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_model.py#L219-L294), [diffusion_model.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_model.py#L339-L357), [backbone.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/backbone.py#L79-L96)

Checkpoint policy is dual-track: a rolling `<checkpoint_id>_latest.pt` is rewritten every epoch, and `<checkpoint_id>_<epoch>.pt` snapshots are kept every `checkpoint_interval` epochs plus at the final epoch (default interval 10 → `model_10.pt`, …, `model_50.pt`). Each checkpoint stores model state, optimizer state, and epoch, so interrupted SLURM jobs can be reasoned about precisely.

Sources: [diffusion_model.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/diffusion_model.py#L328-L337), [backbone.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/backbone.py#L98-L119), [config/tm.yaml](learning_thermodynamics/tm/config/tm.yaml#L24-L32)

## Running the Stage

Invocation is `tm/run_tm.sh <run.yaml> --run-id ID --seed 42 --submit`. The script sources `shared/paths.sh` and `shared/config.sh` (so `RUNS` and `MAMBA_BIN` must be set), resolves the system name and run id via the shared `helper.py`, and expects the per-run config at `runs/<system>/<run_id>/config/tm.yaml` (created by `init_run.sh`). Three preconditions are enforced with hard errors: the SPIB output directory exists, `tm_manifest.json` exists, and `promoted.json` — written by `promote_spib.sh` after screening — exists with a non-empty `file_prefix`. Promote a SPIB model before running this stage.

Sources: [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L9-L40), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L41-L58), [README.md](learning_thermodynamics/tm/README.md#L19-L32)

| CLI flag | Effect |
|---|---|
| `<run.yaml>` (positional) | Run spec, resolved to system/run-id via `helper.py` |
| `--run-id ID` | Override the resolved run id |
| `--seed N` | Seed, CLI over config; baked into the output directory name |
| `--spib-prefix PREFIX` | Cross-check only: errors if it disagrees with `promoted.json` |
| `--submit` | Wrap training in the `tm.sl` SLURM job instead of running inline |

> [!TIP]
> Two contracts make TM runs addressable and safe. First, the SPIB representation `file_prefix` is read from `promoted.json`, **not** from `tm.yaml`, so training always uses the promoted model's exact naming; `--spib-prefix` exists solely as a cross-check and fails loudly on disagreement. Second, the seed is resolved *before* the output directory is created — `tm_seed<SEED>/` — so runs with different seeds share one SPIB input while module 5 can address each trained model individually.

Sources: [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L41-L58), [README.md](learning_thermodynamics/tm/README.md#L24-L32)

Submission path: with `--submit`, the script `sbatch`s `tm.sl` from inside the output directory, exporting `IDPANNEAL_ROOT`; the batch job re-invokes `run_tm.sh` *without* `--submit` so the in-job call runs inline. `tm.sl` requests one NVIDIA L40S for up to 13 hours, runs a `gpu_probe_or_exit` check that refuses nodes whose GPU cannot create a CUDA context before committing hours of training, and keeps a per-job micromamba cache under `$TMPDIR` cleaned on exit. Before launching Python, the script snapshots the effective configuration via `record_config` (`tm.used.yaml` and `run.used.yaml`) and passes every `tm.yaml` key through as explicit CLI arguments to `train_tm.py`.

Sources: [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L60-L83), [tm.sl](learning_thermodynamics/tm/tm.sl#L1-L33), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L84-L97)

## Configuration and the run_metadata.pt Handoff

The pipeline reads `tm.yaml` keys verbatim: training schedule (`epochs` 50, `train_batch_size` 256, `learning_rate` 1e-4), capacity (`model_dim` 128, `num_resolutions` 4), discretization (`diffusion_timesteps` 200), conditioning range (`scaled_temperature_min/max` 1–15), data policy (`strict`, `perturb_scale` 0.0), and checkpoint naming (`checkpoint_id: model`, `checkpoint_interval: 10`). The full cross-module key inventory lives in [Configuration Reference](18-configuration-reference).

Sources: [config/tm.yaml](learning_thermodynamics/tm/config/tm.yaml#L1-L32), [README.md](learning_thermodynamics/tm/README.md#L34-L46)

`run_metadata.pt` is the single artifact module 5 needs. It merges `dataset.metadata()` — normalization and thermodynamic scaling — with model construction parameters:

| Metadata group | Keys |
|---|---|
| Normalization | `latent_mean`, `latent_std` (invert the z-score) |
| Physical conditions | `physical_temperatures`, `training_pressures`, `condition_temperatures`, `condition_pressures`, `condition_layout`, `trajectories_per_condition` |
| Scaled ranges | `scaled_temperature_min/max`, `scaled_pressure_min/max` (fixed −1/1), `scaled_training_pressures` |
| Model reconstruction | `file_prefix`, `file_suffix`, `data_dir`, `model_dim`, `num_resolutions`, `diffusion_timesteps`, `learning_rate`, `sample_shape`, `checkpoint_id`, `seed` |

Resulting output layout for one trained model:

```
tm_seed<SEED>/
├── models/                       model_latest.pt, model_<epoch>.pt
├── outputs/training/run_metadata.pt
└── tm.used.yaml                  effective config snapshot (seed-corrected)
```

Sources: [train_tm.py](learning_thermodynamics/tm/thermodynamic-maps/runfile/train_tm.py#L208-L230), [loader.py](learning_thermodynamics/tm/thermodynamic-maps/src/tm/core/loader.py#L423-L447), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L56-L58)

## Where to Go Next

- Upstream context — how the SPIB latent space, `tm_manifest.json`, and `promoted.json` are produced: [SPIB Reaction Coordinates and Metastable States](14-spib-reaction-coordinates-and-metastable-states)
- Downstream consumption of `run_metadata.pt` for sampling at arbitrary temperatures and backmapping: [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping)
- How the trained ensembles are checked against simulation: [Ensemble Validation and Figures](17-ensemble-validation-and-figures)
- Every `tm.yaml` key in run-directory context: [Configuration Reference](18-configuration-reference)
- Where the training temperatures come from: [MD Campaign Orchestration](10-md-campaign-orchestration)