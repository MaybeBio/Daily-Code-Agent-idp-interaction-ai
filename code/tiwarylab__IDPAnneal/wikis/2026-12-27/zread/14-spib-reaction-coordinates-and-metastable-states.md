

This page explains how IDPAnneal converts AMINO's reduced order parameters into two artifacts the rest of the pipeline depends on: a low-dimensional **reaction coordinate (RC)** and a discrete set of **metastable states**. SPIB (State Predictive Information Bottleneck) is the second of three stages inside `learning_thermodynamics`: it consumes the AMINO stage's `colvar_<i>_<T>.npy` files and hands a trained encoder, per-trajectory representations, and an explicit promotion manifest to the ThermoMaps generative stage.

Sources: [README.md](learning_thermodynamics/spib/README.md#L1-L4), [README.md](learning_thermodynamics/tm/README.md#L3-L6), [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L1-L17)

## Pipeline Position and Module Contract

The module is orchestrated as *prepare → screen → promote*. `prep_spib.py` runs on CPU and produces the shared seeds and contracts; `run_spib.sh` lays out one directory per candidate lag time and submits a single GPU job that trains and analyzes each; promotion is a separate, explicit human decision that publishes exactly one model for downstream consumption. Nothing is promoted automatically.

```mermaid
flowchart TB
    AM["AMINO stage<br/>colvar_i_T.npy: scaled selected order parameters"] --> PREP["prep_spib.py on CPU<br/>PCA-KMeans seeds, config.ini, tm_manifest.json"]
    PREP --> LAY{"run_spib.sh layout"}
    LAY -->|one dir per lag| DT["screening_dt/dt_N/<br/>config.ini with dt=N<br/>labels symlinked from pca_labels/"]
    LAY -->|optional --screen-beta| BE["screening_beta/beta_B/<br/>config.ini with beta=B at the first lag"]
    DT --> SL["spib.sl: one GPU job<br/>test_model_advanced.py trains<br/>analyze_spib.py diagnoses"]
    BE --> SL
    SL --> SUM["screening_dt/summary.txt<br/>lag vs occupied states"]
    SUM --> PR["promote_spib.sh<br/>spib/SPIB + promoted.json<br/>tm_manifest.json stamped with file_prefix"]
    PR --> TM["ThermoMaps stage 3<br/>temperature-conditioned diffusion over the RC"]
```

Sources: [README.md](learning_thermodynamics/spib/README.md#L30-L43), [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L39-L56)

The output directory `runs/<system>/<run_id>/learning_thermodynamics/spib/` is the module's entire public surface: `pca_labels/` (initial one-hot labels shared by all lags), `tm_manifest.json` (trajectory→temperature mapping), `screening_dt/dt_<N>/` (one training run per lag), the promoted model in `SPIB/`, and `config.ini` + `promoted.json` recording which lag was promoted.

Sources: [README.md](learning_thermodynamics/spib/README.md#L9-L16), [README.md](learning_thermodynamics/spib/README.md#L60-L63)

## The Information-Bottleneck Objective

SPIB trains a probabilistic encoder–decoder pair on time-lagged data. The encoder maps the order-parameter vector `x_t` to a `d`-dimensional latent `z`; the decoder predicts the probability distribution over the *future* state `s_{t+dt}` from `z`. The loss is a cross-entropy reconstruction term plus `beta` times a KL divergence: `kl_loss = mean(log_q − log_p)`, where `q(z|x)` is the Gaussian encoder posterior and `p(z|s)` is a prior modeled as a softmax-weighted mixture of K Gaussians centered on **representative points** — actual frames picked from the data, one per state.

Sources: [SPIB_training.py](learning_thermodynamics/spib/spib_src/SPIB_training.py#L59-L83), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L131-L153), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L155-L164)

```mermaid
flowchart LR
    X["x_t: N selected order parameters"] --> E["encoder MLP N-64-64 (ReLU)"]
    X --> ZM["z_mean: Linear(x) when encoder_type=Linear"]
    E --> LV["z_logvar = -10 * sigmoid(MLP(x)), in [-10, 0]"]
    ZM --> Z["z (d-dim bottleneck)"]
    LV --> Z
    Z --> RS["reparameterize: z = mu + eps*std"]
    RS --> DEC["decoder MLP, LogSoftmax head"]
    DEC --> PRED["p(s_t+dt given z) over K states"]
    PRI["prior: softmax-weighted mixture of K Gaussians<br/>centers = encoder applied to representative frames"] -.->|KL term scaled by beta| RS
    PRED --> LOSS["loss = cross-entropy + beta * KL"]
```

Sources: [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L20-L73), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L131-L164)

The default `encoder_type: Linear` has a deliberate physical meaning: `z_mean` is a **linear combination of the input order parameters**, so the encoder weight matrix `z_mean_encoder_weight0.npy` is a direct, interpretable OP→RC projection that downstream code reuses (start-structure projection, ThermoMaps sampling). The log-variance is always computed through a nonlinear MLP regardless of encoder type, and it is clamped to `[-10, 0]` via a sigmoid scaled by −10, which keeps the reparameterization noise bounded.

Sources: [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L103-L117), [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L91-L152)

## Time-Lagged Training Pairs

`data_init` converts each trajectory into supervised pairs `(x_t, s_{t+dt})`: the past window is `traj_data[t0:N-dt]`, the future window and the labels are both offset by the lag `dt`. Data are randomly permuted once and split 90/10 into train/test sets; weights (for reweighted ensembles) follow the same slicing, and their presence switches the output prefix from `Unweighted_*` to `Weighted_*`.

Sources: [SPIB_training.py](learning_thermodynamics/spib/spib_src/SPIB_training.py#L16-L54), [test_model_advanced.py](learning_thermodynamics/spib/spib_src/test_model_advanced.py#L104-L116)

The driver loops over `seed × dt × d × neuron_num1 × neuron_num2 × beta × learning_rate`, calling `data_init` per trajectory and concatenating all trajectories into one pooled train and test tensor per lag before any hyperparameter loop begins — so every candidate in a scan trains on an identical dataset construction.

Sources: [test_model_advanced.py](learning_thermodynamics/spib/spib_src/test_model_advanced.py#L146-L173), [test_model_advanced.py](learning_thermodynamics/spib/spib_src/test_model_advanced.py#L174-L193)

## Self-Distilled Metastable-State Discovery

The distinctive algorithmic element is the **label refinement loop**. Each epoch, `update_labels` reassigns every frame's state by taking the argmax of the decoder's predicted `p(s|z)` — the model labels its own data. Training converges when the L2 change of the state *population vector* stays below `threshold` for more than `patience` consecutive epochs. At that point, if more than one state is occupied and fewer than `refinements` updates have happened, the model adopts the new labels, re-estimates representative points (the real frame nearest the bias-weighted mean `z` of each state), and resets the Adam optimizer and LR scheduler for the next refinement round.

Sources: [SPIB_training.py](learning_thermodynamics/spib/spib_src/SPIB_training.py#L219-L280), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L237-L255), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L202-L235)

```mermaid
flowchart TD
    INIT["initialize: PCA-KMeans one-hot labels<br/>one representative frame per initial state"] --> E["epoch: minibatch Adam on CE + beta*KL"]
    E --> UL["reassign labels: argmax of decoder p(s given z)"]
    UL --> POP{"state-population change below threshold?"}
    POP -->|no| E
    POP -->|yes, fewer than patience epochs| E
    POP -->|yes for more than patience epochs| ONE{"more than one occupied state?"}
    ONE -->|no| STOP1["stop: single-state collapse guard"]
    ONE -->|yes| REF{"UpdateLabel and updates below refinements?"}
    REF -->|no| STOP2["stop: converged model"]
    REF -->|yes| UP["adopt new labels, re-estimate representatives<br/>reset Adam optimizer and LR scheduler"]
    UP --> E
```

Sources: [SPIB_training.py](learning_thermodynamics/spib/spib_src/SPIB_training.py#L243-L277), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L183-L200)

The practical consequence: `num_init_labels: 100` PCA–KMeans states are an intentional **over-segmentation** that training refines downward, while `beta` sets how aggressively the bottleneck discards information — and therefore how many metastable states survive. Reading `summary.txt` across a lag scan therefore gives a physically meaningful stability check: a good lag yields a state count robust to small lag changes.

Sources: [README.md](learning_thermodynamics/spib/README.md#L52-L56), [spib.default.yaml](learning_thermodynamics/config/spib.default.yaml#L11-L13), [spib.default.yaml](learning_thermodynamics/config/spib.default.yaml#L24-L24)

## Preparation: Seeds, Config, and the ThermoMaps Manifest

`discover_colvars` globs `colvar_<i>_<T>.npy` (with an `spib_inputs/` fallback for the AMINO layout that writes one level down), parses `(temp, center)` from filenames, applies the optional `temps` subset filter, and orders files **temperature-major** (all centers at T₀, then T₁, …). This ordering is a hard contract: trajectory index `k` in SPIB, in the analysis, and in the manifest all refer to this same sequence.

Sources: [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L27-L56)

Initial labels come from `pca_kmeans_labels`: the pooled colvars are projected through PCA (`pca_n_comp`, default 50) and clustered by KMeans (`num_init_labels`, default 100, `n_init=10`, seed 42), then split back into one-hot files per trajectory. Screening sub-directories pass `--labels-from <base>/pca_labels`, which reuses the base label set via a symlink instead of recomputing it — so every lag in a scan starts from *identical* initial conditions.

Sources: [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L59-L76), [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L119-L130)

`write_config` then auto-fills `config.ini` from `config.ini.template`: absolute paths for `traj_data` and `initial_labels`, plus every `spib:`-section override from `spib.yaml`. Note that the template's `traj_weights` line has no `=`, which is why the parser uses `allow_no_value`; an unset value means `traj_weights_path is None` and the run takes the `Unweighted` code path. Finally, prep writes `tm_manifest.json`: one `{traj, temp, pressure, file}` record per trajectory (temperature parsed from the filename, pressure from an optional config map or 0), with `spib_prefix: null` until promotion stamps it.

Sources: [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L79-L90), [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L148-L170), [config.ini.template](learning_thermodynamics/spib/config.ini.template#L19-L27), [test_model_advanced.py](learning_thermodynamics/spib/spib_src/test_model_advanced.py#L104-L108), [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L172-L189)

| Artifact | Producer | Contents |
|---|---|---|
| `pca_labels/labels_<k>_pca.npy` | `pca_kmeans_labels` | one-hot initial labels, one file per trajectory |
| `config.ini` | `write_config` | absolute colvar/label paths + `spib.yaml` hyperparameters |
| `tm_manifest.json` | prep manifest block | `{traj, temp, pressure, file}`; `spib_prefix` until promotion |
| `spib.used.yaml` | `record_config` in `run_spib.sh` | immutable config snapshot for reproducibility |

Sources: [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L50-L51), [spib_prep.ipynb](learning_thermodynamics/spib/spib_prep.ipynb) — the notebook `spib_prep.ipynb` reproduces this preparation step-by-step with plots ([README.md](learning_thermodynamics/spib/README.md#L36-L37))

## Screening Orchestration: run_spib.sh and spib.sl

`run_spib.sh` resolves the run identity through the shared helper (`run-spec`, `resolve-run-id`), requires `runs/<system>/<run_id>/config/spib.yaml`, snapshots both the run file and `spib.yaml` into `.used.yaml` records, and runs the CPU prep. It then reads `spib.dt` as a JSON array, creates `screening_dt/dt_<N>/` per lag with a per-dir `config.ini` (dt overridden) and its own config snapshot, and — under `--screen-beta` — repeats the layout for `screening_beta/beta_<B>/` at the first lag. A single SLURM job is generated by substituting placeholders into `spib.sl` and submitted from the output directory.

Sources: [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L39-L56), [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L58-L83), [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L85-L90)

Inside the job, `spib.sl` first runs the shared GPU probe and refuses a node whose GPU cannot create a Torch context before spending hours of wall time. `process_screen` then iterates each screening directory in version-sorted order: it trains via `test_model_advanced.py -config config.ini`, optionally runs `analyze_spib.py`, appends `<lag>\t<states>` to `summary.txt`, and handles the beta scan by re-deriving the lag from each dir's `config.ini` for figure titles.

Sources: [spib.sl](learning_thermodynamics/spib/spib.sl#L24-L31), [spib.sl](learning_thermodynamics/spib/spib.sl#L33-L52), [spib.sl](learning_thermodynamics/spib/spib.sl#L54-L56)

| Command | Purpose | Flags |
|---|---|---|
| `run_spib.sh <run.yaml> --run-id ID` | CPU prep + lag screening + one GPU job | `--prep-only` stops after labels/config/manifest; `--no-analysis` skips per-lag figures; `--screen-beta` adds a beta scan at the first lag |
| `promote_spib.sh <run.yaml> --run-id ID --from screening_dt/dt_<N>` | Promote one screening lag | `--prefix SUBSTR` disambiguates multiple models |
| `promote_spib.sh <run.yaml> --run-id ID --in-place` | Adopt a model already sitting in `spib/SPIB` (legacy runs) | `--prefix SUBSTR` selects among several |

Sources: [README.md](learning_thermodynamics/spib/README.md#L22-L27), [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L20-L35), [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L16-L31)

## Diagnostics: Reading a Trained SPIB Run

`analyze_spib.py` first locates the run's output prefix by globbing `*_z_mean_encoder_weight0.npy` in the `SPIB/` directory; when a scan shares one directory, `--dt-select`/`--beta-select` filter on the `_t=`/`_b=` tags the trainer embeds in filenames, and analysis outputs gain a `_t<dt>`/`_b<beta>` suffix so figures from different lags never overwrite each other.

Sources: [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L32-L61), [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L167-L175)

| Artifact | Question it answers |
|---|---|
| `state_count.txt` (`non_zero_states`) | How many states survived refinement — the screening headline number |
| `ib_space_labels_fe.png` | Initial PCA-KMeans labels vs converged SPIB labels, with the free-energy surface (−log H, contour spacing 0.8 kT) |
| `ib_space_states.png` | Converged state identities in the RC plane, with a tab20 legend |
| `free_energy_per_temp.png` | Per-temperature free-energy subplots computed on **shared bin edges** so panels are comparable across temperatures |

Sources: [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L208-L212), [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L228-L253), [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L256-L270), [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L273-L303)

Per-trajectory temperatures are re-derived by parsing each `colvar_<i>_<T>.npy` entry of `config.ini`'s `traj_data` list (not from file order), and the physical lag printed in titles is `dt_frames × 0.05 ns`. For interpretability, `--starts-pdb-glob` plus the AMINO feature pickle and scaling directory let `project_starts` map seed structures into the learned RC: it translates AMINO's selected atom-index pairs into CA-order positions, recomputes the same CA–CA distances on each start PDB, rescales with `min_all.npy`/`range_all.npy`, and applies the linear encoder analytically as `z = x @ W.T + b`.

Sources: [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L63-L74), [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L179-L183), [analyze_spib.py](learning_thermodynamics/spib/analyze_spib.py#L91-L152)

## Promotion: The Explicit Handoff to ThermoMaps

`promote_spib.sh` converts a screening result into the run's canonical model. With `--from screening_dt/dt_<N>` it copies that lag's `SPIB/` directory and `config.ini` into `spib/SPIB`; the model is identified by its weight-file stem (`PREFIX`), from which `dt` and `beta` are parsed via the `_t=`/`_b=` filename tags. The state count is resolved through a guarded fallback chain — the screening dir's `state_count.txt`, then `state_count_t<DT>.txt` in the run root, then any `state_count*.txt` — each candidate checked with `-f` so a missing file cannot trip `set -e`.

Sources: [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L43-L63), [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L65-L68)

The result is written twice: `promoted.json` records the full provenance, and `spib_prefix` is stamped into `tm_manifest.json`. ThermoMaps deliberately reads the prefix from `promoted.json` rather than its own config (a `--spib-prefix` cross-check errors on disagreement), so the trained diffusion model can never be paired with a mismatched RC.

Sources: [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L70-L80), [README.md](learning_thermodynamics/tm/README.md#L28-L33), [README.md](learning_thermodynamics/spib/README.md#L60-L63)

| `promoted.json` field | Source | Consumer |
|---|---|---|
| `file_prefix` | weight-file stem in `SPIB/` | TM loader locates `traj<k>_mean_representation0.npy` files |
| `dt`, `beta` | parsed from `_t=` / `_b=` filename tags | provenance of the promoted screening point |
| `states` | `non_zero_states` fallback chain | downstream sanity check |
| `from` | `--from` dir or `in-place` | audit trail |

Sources: [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L70-L76)

> [!TIP]
> Promotion is the only sanctioned path from screening to downstream stages: TM and module 5 read `promoted.json` and the stamped `tm_manifest.json`, never a raw screening directory. If you adopt a legacy model with `--in-place`, match its `file_prefix` to the lag recorded in TM's `tm.used.yaml` before reusing downstream outputs.

Sources: [README.md](learning_thermodynamics/spib/README.md#L39-L48), [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L76-L80)

## Deterministic Run Naming and the β Collision Guard

Every trained run writes a deterministic artifact set under a prefix `Unweighted_d=<d>_t=<dt>_b=<beta>_learn=<lr>`: the encoder weights and bias (`z_mean_encoder_weight0.npy`, `z_mean_encoder_bias0.npy`), per-trajectory 2D representations and converged labels (`traj<k>_mean_representation0.npy`, `traj<k>_labels0.npy`), per-traj state populations, representative-point parameters, and periodic checkpoints in `cpt<seed>/`. These files are exactly what `analyze_spib.py` and ThermoMaps consume.

Sources: [test_model_advanced.py](learning_thermodynamics/spib/spib_src/test_model_advanced.py#L180-L193), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L257-L274), [SPIB.py](learning_thermodynamics/spib/spib_src/SPIB.py#L276-L330), [test_model_advanced.py](learning_thermodynamics/spib/spib_src/test_model_advanced.py#L213-L216)

Filename formatting is itself a correctness mechanism: the trainer deliberately uses `%g` instead of `%.4f` for beta and learning rate, because `%.4f` would render `1e-5` as `0.0000` and every beta below `5e-5` would write identical filenames, quietly overwriting previous scan results.

> [!TIP]
> When adding new scanned hyperparameters to the output prefix, follow the `%g` convention (or quote the raw value) — filename collisions in a scan directory are silent data loss, and `analyze_spib.py`'s prefix-matching logic depends on these tags being unambiguous.

Sources: [test_model_advanced.py](learning_thermodynamics/spib/spib_src/test_model_advanced.py#L180-L185)

## spib.yaml Configuration Reference

Configuration flows through two layers: the run's `config/spib.yaml` (initialized from `spib.default.yaml`) drives prep, and prep injects its `spib:` section into the INI template consumed by the trainer. List-valued keys are JSON arrays — `dt: "[100, 200]"` triggers a two-lag screening scan, because `run_spib.sh` unpacks them with `json.loads` and the driver loops over each entry.

Sources: [spib.default.yaml](learning_thermodynamics/config/spib.default.yaml#L1-L16), [prep_spib.py](learning_thermodynamics/spib/prep_spib.py#L148-L170), [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L58-L64)

| Key (spib.yaml) | config.ini target | Meaning (default) |
|---|---|---|
| `dt: "[100]"` | Model Parameters / dt | Lag list in frames; one screening dir per entry |
| `d: "[2]"` | Model Parameters / d | Bottleneck / RC dimension(s) |
| `encoder_type: Linear` | Model Parameters | `Linear` = z_mean linear in order parameters |
| `neuron_num1 / neuron_num2` | Model Parameters | Encoder / decoder hidden widths (64 / 128) |
| `batch_size: 128` | Training Parameters | Minibatch size |
| `beta: "[1e-4]"` | Training Parameters | Bottleneck strength; controls state resolution |
| `learning_rate: "[1e-4]"` | Training Parameters | Adam step size |
| `threshold: 0.01`, `patience: 2` | Training Parameters | Label-population convergence criterion |
| `refinements: 8` | Training Parameters | Maximum label-update rounds |
| `lr_scheduler_step_size / gamma` | Training Parameters | StepLR decay (5 steps, ×0.8) |
| `log_interval: 10000` | Training Parameters | Checkpoint cadence in optimizer steps |
| `seed: "[0]"` | Other Controls | One full training run per seed |
| `UpdateLabel` / `SaveTrajResults` | Other Controls | Enable self-distillation / per-traj outputs |
| `pca_n_comp`, `num_init_labels`, `random_seed` | prep only | PCA→KMeans seed construction (50 / 100 / 42) |
| `temps`, `pressures` | prep only | Temperature subset; per-temp pressures for the manifest |

Sources: [spib.default.yaml](learning_thermodynamics/config/spib.default.yaml#L17-L34), [config.ini.template](learning_thermodynamics/spib/config.ini.template#L1-L27)

## Where This Fits

Upstream, the AMINO stage selects and scales the order parameters SPIB consumes — see [AMINO Feature Reduction](13-amino-feature-reduction). Downstream, ThermoMaps trains a temperature-conditioned diffusion model directly in the promoted RC space — see [Thermodynamic Maps Generative Model](15-thermodynamic-maps-generative-model). For how these directories slot into the run tree, see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow); for every key documented here and beyond, see [Configuration Reference](18-configuration-reference); for the GPU probe and batch mechanics referenced by `spib.sl`, see [HPC Deployment with SLURM](19-hpc-deployment-with-slurm); and for how SPIB figures are restyled into publication outputs, see [Ensemble Validation and Figures](17-ensemble-validation-and-figures).
