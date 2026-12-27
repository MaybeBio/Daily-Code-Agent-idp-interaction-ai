

Every stage of IDPAnneal is driven by a YAML config file, and this page is the key-by-key reference for all of them. All configs are plain YAML; a commented-out key means it is optional — the stage falls back to a sensible default or derives the value automatically when launched through a module's orchestrator script. Values shown are shipped examples meant to be edited per protein system, not immutable constants. The page covers the config lifecycle mechanics, the framework-wide paths layer, the per-system run file, and the full key inventory for modules 1–5 (pool generation, clustering, multi-temperature MD, learning thermodynamics, and generation/backmapping).

Sources: [CONFIG.md](CONFIG.md#L1-L15), [shared/schema.md](shared/schema.md#L1-L5)

## The Three-Layer Config Lifecycle

Each module config exists in exactly three forms, and understanding the division of labor between them is the foundation for every edit you will make. The `.default.yaml` file is git-tracked and acts as the shipped reference — it is never edited in place. The `config/X.yaml` working copy is gitignored and is where all your tuning happens; it is created automatically from the default the first time a module runs, so a fresh clone needs no setup step. Finally, when a stage completes, its `record_config` call copies the config as-read next to the output as `X.used.yaml`, so every result directory carries the settings that produced it (a parallel `run.used.yaml` records the run file).

| File | Tracked? | Purpose |
|------|----------|---------|
| `config/X.default.yaml` | yes | reference values; never edited in place |
| `config/X.yaml` | no (gitignored) | your working copy — edit this one |
| `<stage output>/X.used.yaml` | n/a | copy of the config that produced that output |
| `runs/<sys>/<rid>/run.used.yaml` | n/a | copy of the run file that produced that run |

```mermaid
flowchart LR
    subgraph GIT["Git-tracked"]
        DEF["config/X.default.yaml<br/>shipped reference — never edit"]
    end
    subgraph LOCAL["Working tree (gitignored)"]
        WORK["config/X.yaml<br/>your edits live here"]
    end
    subgraph OUT["Stage output dir"]
        USED["X.used.yaml<br/>as-read snapshot"]
    end
    DEF -->|"ensure_config:<br/>copy on first run"| WORK
    WORK -->|"read at launch"| RUN((stage run))
    WORK -->|"record_config"| USED
    RUN --> USED
```

Because the working copy is gitignored, tuning a config for one system never shows up as a repo change. To revert to shipped values, delete the working copy and let the next run recreate it — e.g. `rm learning_thermodynamics/config/amino.yaml` regenerates it from `amino.default.yaml`. The lifecycle functions themselves are six lines of shell in `shared/config.sh`: `ensure_config` copies the default only when the working file is missing (and hard-errors if neither exists), while `record_config` is a no-op-safe copy that creates the destination directory as needed.

Sources: [CONFIG.md](CONFIG.md#L17-L31), [shared/config.sh](shared/config.sh#L1-L35)

> [!TIP]
> The working-copy pattern is deliberately asymmetric: `X.default.yaml` is documentation, `X.yaml` is state. If a module suddenly behaves like the shipped defaults, check whether you (or a clean checkout) deleted the working copy — `ensure_config` will silently recreate it from the default.

## How Settings Resolve: Run File, Config, and CLI

Settings reach a stage from three independent sources, and the module orchestrators (such as `run_pool.sh`, `run_clustering.sh`, and the module-4 runners) merge them at launch. The **run file** names one system and its inputs and resolves the output location `runs/<system>/<run_id>/`; the module's **working config** carries stage-specific tuning; and **CLI flags** (`--run-id`, `--force`, `--mt-dir`, `--out-dir`) override the run-file fields per invocation. One non-obvious rule: the system name is not set in any config — it comes from the FASTA header, so a header `>TDP43_CR` places outputs under `runs/TDP43_CR/<run_id>/`.

```mermaid
flowchart TD
    RF["Run file<br/>runs/&lt;system&gt;/&lt;system&gt;.yaml<br/>fasta · msa_depths · cgmd · run_id"] --> ORCH
    WC["Module working config<br/>config/X.yaml"] --> ORCH
    CLI["CLI flags<br/>--run-id · --force · --mt-dir · --out-dir"] --> ORCH
    ORCH["Module orchestrator<br/>(run_module.sh, run_tm.sh, ...)"] --> EFF["Effective settings →<br/>runs/&lt;system&gt;/&lt;run_id&gt;/&lt;module&gt;/"]
    HDR["System name = FASTA header"] --> EFF
```

Run files are identified by the pair `(system, run_id)`, with `run_id` defaulting to `default`, optionally a label such as `test_calvados2`, or a timestamp via `--run-id auto` (e.g. `20261023_143022`). The precedence chain is explicit in the template: CLI `--run-id` > the `run_id` field in the file > `'default'`. Start new systems from `conformation_pool_generation/run.template.yaml`, which carries the full key set with comments.

Sources: [CONFIG.md](CONFIG.md#L63-L84), [conformation_pool_generation/run.template.yaml](conformation_pool_generation/run.template.yaml#L1-L21), [shared/schema.md](shared/schema.md#L3-L14)

## Framework Paths: `shared/paths.sh`

Beneath all YAML sits one shell-level file that every module sources: `shared/paths.sh`, created by copying `shared/paths.sh.template`. It holds cluster-wide locations, and module scripts derive everything else from these values, so edit order does not matter. The two CUDA overrides only affect the module-1 install; leave them empty to auto-detect, and set `OPENMM_CUDA_VERSION` at or below your driver's CUDA version.

| Key | Meaning |
|-----|---------|
| `IDPANNEAL_ROOT` | Framework directory; auto-detected, usually leave as-is |
| `RUNS` | Output root: `runs/<system>/<run_id>/<module>/` — point at large, fast, shared storage |
| `MAMBA_ROOT_PREFIX`, `MAMBA_BIN` | micromamba (or conda) root prefix and binary; environments build under each module's `tools/` |
| `TMPDIR` | Temp dir for env builds (defaults to `$RUNS/tmp`); a small node-local `/tmp` can overflow during large conda/pip extractions |
| `COLABFOLD_TAG`, `OPENMM_CUDA_VERSION` | Optional CUDA overrides for the module-1 install (empty = auto-detect), e.g. `1.6.2-cuda13` / `12.8` |

Sources: [shared/paths.sh.template](shared/paths.sh.template#L1-L28), [CONFIG.md](CONFIG.md#L44-L60)

## Run File Keys

The run file is small by design — it declares *what* to simulate, while module configs declare *how*.

| Key | Meaning |
|-----|---------|
| `fasta` | Sequence input, path relative to the run file (module-1 input) |
| `colabfold.msa_depths` | List of `[max_seq, max_extra_seq]` pairs; each becomes `AF2_rMSA/<depth>/`; `[]` skips ColabFold entirely. Multiple pairs query the MSA once and reuse it |
| `cgmd` | Coarse-grained engine: `calvados` \| `hps-ss` \| empty to skip CGMD |
| `run_id` | Output subdirectory (optional); CLI `--run-id` overrides, `auto` generates a timestamp |

Sources: [conformation_pool_generation/run.template.yaml](conformation_pool_generation/run.template.yaml#L1-L21), [CONFIG.md](CONFIG.md#L64-L84)

## Module 1 — Conformation Pool Generation Configs

Module 1 ships three generator configs under `conformation_pool_generation/config/`, one per generator backend. All generators produce all-atom `traj_AA.dcd` + topology outputs in the shared run tree.

**ColabFold (`colabfold.default.yaml`)** — module-level stable defaults for reduced-MSA AlphaFold sampling. Note the architectural split: MSA depths are *not* here — they are set per-sequence in the run file (see the run-file table above).

| Key | Default | Meaning |
|-----|---------|---------|
| `num_seeds` | 64 | Random seeds per depth for structure diversity |
| `num_recycle` | 3 | Recycling iterations |
| `num_relax` | 0 | Amber relaxation passes |
| `use_dropout` | true | Dropout sampling for conformational diversity |
| `msa_mode` | `mmseqs2_uniref_env` | MSA construction method |
| `model_type` | `auto` | AF2 model selection |

Sources: [conformation_pool_generation/config/colabfold.default.yaml](conformation_pool_generation/config/colabfold.default.yaml#L1-L9), [CONFIG.md](CONFIG.md#L86-L92)

**CALVADOS2 (`calvados.default.yaml`)** — parameters for the CALVADOS coarse-grained engine. The config records only the physical setpoints; runtime-derived values such as `N_save`/`steps` are computed from sequence length by the orchestrator (relevant to the snapshot caveat below).

| Key | Default | Meaning |
|-----|---------|---------|
| `temp` | 300.0 | Simulation temperature (K) |
| `ionic` | 0.15 | Ionic strength (M) |
| `pH` | 7.0 | Protonation state |
| `platform` | CUDA | OpenMM execution platform |
| `discard_first_nframes` | 10 | Equilibration frames dropped |

Sources: [conformation_pool_generation/config/calvados.default.yaml](conformation_pool_generation/config/calvados.default.yaml#L1-L7)

**HPS-SS (`hpsss.default.yaml`)** — the hydrophobicity-scale single-stream CG engine, with keys grouped into run, model/box, and output-cadence blocks. The sequence, `out_dir`, and `forcefield` keys are commented out because the orchestrator injects them from the run file; set them only for standalone use. Two defaults deserve attention when retuning: `equil_steps` must stay substantial because the chain starts as a straight line and needs relaxing before the full SS force field engages, and `discard_first_nframes: 1000` mirrors CALVADOS's equilibration-frame discard (3000 recorded − 1000 = 2000 kept).

| Group | Key | Default | Meaning |
|-------|-----|---------|---------|
| run | `temperature` | 300 | K |
| run | `dt_factor` | 10 | dt = dt_factor × 0.020455814925 fs |
| run | `fire_steps` | 0 | Optional FIRE minimization; set e.g. 10000 with short equilibration |
| run | `equil_steps` | 100000 | Bonds + pair only; relaxes the straight-chain start |
| run | `production_steps` | 30000000 | ≈ 300 ns at ~10 fs/step |
| run | `seed` | 12341 | RNG seed |
| model | `box_pad` | 50.0 | box = 3.8 × n_residues + pad (Å) |
| model | `pair_epsilon` | 0.2 | Ashbaugh-Hatch epsilon |
| model | `debye_kappa` | 0.1 | Yukawa (Debye) screening |
| model | `r_cut` | 35.0 | Electrostatics cutoff (Å) |
| model | `damping_ps` | 1.0 | Langevin damping (1/γ), ps |
| model | `angle_e_alpha` | 4.3 | SS angle helix-basin depth |
| output | `log_period` / `dump_period` / `restart_period` | 10000 | Logging, frame, and restart cadence |
| output | `discard_first_nframes` | 1000 | Leading frames dropped at backmap |

Sources: [conformation_pool_generation/config/hpsss.default.yaml](conformation_pool_generation/config/hpsss.default.yaml#L1-L36)

## Module 2 — Clustering Config

`clustering/config/clustering.default.yaml` controls how pooled conformations are featurized, filtered, and clustered into the representative structures that seed module 3. The two decision axes are the **feature mode** and the **CV selection mode**. `feature_mode: descriptors` builds IDP descriptors plus CV-filtered CB distances (the default), while `pca` reduces raw CB distances via PCA (`clustering_pca.template.yaml` is a ready-made variant with `feature_mode: pca` and `pca_components: 2`). CV selection either auto-solves a cutoff to retain ~`cv_target` features (`target`, the default — short IDPs keep all features) or applies a fixed `cv_threshold`, which you should set only after inspecting the CV histogram in the picking notebook.

| Key | Default | Meaning |
|-----|---------|---------|
| `feature_mode` | `descriptors` | `descriptors` (IDP descriptors + CV-filtered CB dists) \| `pca` (PCA on CB dists) |
| `pca_components` | 2 | Only used when `feature_mode: pca` |
| `cv_mode` | `target` | `target` (auto-tune to ~`cv_target`) \| `threshold` (fixed `cv_threshold`) |
| `cv_target` | 500 | Target feature count in `target` mode |
| `cv_threshold` | 0.38 | Fixed CV cutoff in `threshold` mode |
| `cluster_method` | `kmeans` | `kmeans` \| `regular_space` \| `both` (`both` splits `num_clusters`) |
| `num_clusters` | 10 | Representative structures picked (cluster centers seed module 3) |
| `random_seed` | 42 | Reproducibility |
| `n_init` | 10 | KMeans restarts (10 = deterministic; `'auto'` matches sklearn ≥ 1.4) |
| `filters.steric_clash` | disabled | `enabled`, `min_dist_nm: 0.11` — drops unphysical frames |
| `filters.peptide_bond` | disabled | `enabled`, `mean_cutoff_nm: 0.14`, `std_cutoff_nm: 0.02`; filter hits are reported per source |
| `max_re2e_nm` | 10.0 | Replace centers exceeding this end-to-end distance with the nearest cluster member below threshold |

Sources: [clustering/config/clustering.default.yaml](clustering/config/clustering.default.yaml#L1-L29), [clustering/config/clustering_pca.template.yaml](clustering/config/clustering_pca.template.yaml#L1-L27), [CONFIG.md](CONFIG.md#L94-L110)

## Module 3 — Multi-Temperature MD Config (`sim.yaml`)

`multitemp_aamd/config/sim.default.yaml` spans three concerns: GROMACS system preparation, the OpenMM engine choice and schedule, and storage controls. The `temperatures` list is the single most consequential key — those values become the "training" temperatures referenced everywhere downstream, from SPIB conditioning to generation targets. Production is restart-safe: a resumed run continues from its checkpoint toward `train_ns`/`total_ns` without losing or double-counting sampling, which is why walltime and length keys are paired (`walltime` per production job, `extend_walltime` per extension job, with `total_ns` raised in staged passes such as 500 → 1000 followed by `--extend`).

| Group | Key | Default | Meaning |
|-------|-----|---------|---------|
| prep | `forcefield` | `amber03ws` | Folder name under `forcefields/` (`amber03ws`, `amber03w-sc`, `amber99sbws`, `amber99sbws-stq`, `amber99sbws-STQp`, `a99SBdisp`) |
| prep | `water` | `tip4p2005s` | Water model written into the topology |
| prep | `water_gmx` | `tip4p` | `-cs` solvent box for `gmx solvate` |
| prep | `salt_conc` | 0.15 | M (NaCl) for ion placement |
| prep | `box_dist` | 1.2 | nm, octahedron `-d` padding |
| prep | `ff_select` | 1 | pdb2gmx force-field menu entry (1 = the local `.ff`) |
| prep | `water_select` | `tip4p2005s` | Water-model **name**; its pdb2gmx menu number is derived from the force field's `watermodels.dat` automatically (a bare number is also accepted) |
| engine | `engine` | `stock` | `stock` (standard OpenMM) \| `cupotential` (NVIDIA plugin, ~2× on GPU; opt-in, tested on amber03ws) |
| schedule | `equil_ns` | 10 | Equilibration length (ns) |
| schedule | `train_ns` | 200 | Training target (ns) from the start of production |
| schedule | `walltime` | `23:59:59` | SLURM wall time per production job; raise with `train_ns` |
| schedule | `total_ns` | 1000 | Extension target (ns); raise per staged pass and re-run `--extend` |
| schedule | `extend_walltime` | `1-23:59:59` | Wall time per extension job |
| schedule | `temperatures` | `[280, 300, 340, 380, 420, 460]` | K; one production run per temperature — these become the training temperatures downstream |
| storage | `save_water_dcd` | false | Also save the full system *with* water as DCD (large); `false` = only the no-water `.nc` |
| storage | `water_dcd_ns` | 10 | DCD frame interval (ns) when `save_water_dcd` is true |
| storage | `save_xml_state` | false | Also save `state_latest.xml` (portable but ~doubles checkpoint size); `false` = binary `.chk` only |

Sources: [multitemp_aamd/config/sim.default.yaml](multitemp_aamd/config/sim.default.yaml#L1-L36), [CONFIG.md](CONFIG.md#L112-L139)

> [!TIP]
> `water_select` takes the water-model *name*, not a menu number — the number is resolved per force field from `watermodels.dat` (tip4p2005s is #5 in amber03ws but #8 in amber99sbws-\*). Hardcoding a number is the classic way to silently mismatch solvation across force-field swaps.

## Module 4 — Learning Thermodynamics Configs

Module 4 has three sequential stages, each with its own config under `learning_thermodynamics/config/`: **AMINO** → **SPIB** → **TM**. When driven by the orchestrator, the inter-stage paths (`data_dir`, `amino_colvar_dir`, `spib_dir`) are injected from the run file; the config's commented path keys exist for standalone runs.

### AMINO (`amino.yaml`)

AMINO reduces the many pairwise distances from the MD into a small, non-redundant set of order parameters. Its keys group into five blocks:

| Group | Key | Default | Meaning |
|-------|-----|---------|---------|
| data location | `data_dir` / `out_dir` | (commented) | Module-3 MD input / AMINO output; set here or via `--mt-dir`/`--out-dir` |
| data location | `temps` | (commented) | Temperature subset; omit/empty = all discovered `T_*` dirs |
| data layout | `temp_glob` | `T_*` | Per-temperature subdirectory pattern (`openmm_*` for older data) |
| data layout | `topology` | `system.gro` | Per-rep topology (`start_sys.pdb` for older data) |
| data layout | `traj_glob` | `traj_train.nc` | Training window from `join_trajectories.sh --train`; falls back to raw `traj[1-9]*.nc` segments |
| data layout | `selection` | `not water` | mdtraj selection matching the `.nc` atoms |
| frame budget | `keep_frames` | 4000 | Frames kept per trajectory (first N); sets the frames used downstream by SPIB |
| frame budget | `keep_ns` / `frames_per_ns` | (commented) | ns-based alternative to `keep_frames` |
| frame budget | `cv_frames_per_traj` | 2000 | CV pass strides each traj to ~this many frames (keeps ranking cheap) |
| frame budget | `cache_trajs` | true | Keep loaded trajectories in memory (~2 GB for 60×4000) |
| features/CV | `atom_type` | `CA` | `CA` \| `CB` — atoms forming pairwise-distance features |
| features/CV | `cv_mode` | `target` | `target` (auto-tune to ~`cv_target`) \| `threshold` (fixed cutoff) |
| features/CV | `cv_target` | 500 | Target feature count in `target` mode |
| features/CV | `cv_threshold` | (commented) | `threshold` mode only; set after inspecting the CV histogram |
| AMINO | `amino_n` | 100 | Max order parameters (AMINO may select fewer) |
| AMINO | `amino_bins`, `amino_kde_bandwidth` | 50 / 0.02 | Mutual-information estimate internals |
| AMINO | `amino_from_file` | false | `true`: parse written `.dat` files instead of in-memory arrays |
| pruning | `ignore_correlated_feats` | false | Drop order parameters correlated above the cutoff after AMINO |
| pruning | `corr_threshold` | 0.9 | Correlation cutoff for the above |

Sources: [learning_thermodynamics/config/amino.default.yaml](learning_thermodynamics/config/amino.default.yaml#L1-L45), [CONFIG.md](CONFIG.md#L145-L196)

### SPIB (`spib.yaml`)

SPIB learns a low-dimensional reaction coordinate and metastable states from the AMINO order parameters. Its config has two layers: top-level keys for I/O and initial label bootstrapping, plus a nested `spib:` block whose values **override the INI template** at `learning_thermodynamics/spib/config.ini.template`. Several `spib:` values use string list syntax (e.g. `dt: "[100]"`) — a sweep across multiple lags or values is expressed by listing them inside the brackets.

| Group | Key | Default | Meaning |
|-------|-----|---------|---------|
| I/O | `amino_colvar_dir` | (path placeholder) | AMINO output (`colvar_<i>_<T>.npy` + scaling) |
| I/O | `out_dir` | (path placeholder) | SPIB output: labels, config, manifest, trained model |
| I/O | `temps` | (commented) | Temperature subset; omit = all found in `amino_colvar_dir` |
| init labels | `pca_n_comp` | 50 | PCA dimensions before clustering |
| init labels | `num_init_labels` | 100 | Initial states; SPIB refines these down during training |
| init labels | `random_seed` | 42 | PCA/k-means reproducibility |
| hyperparams | `dt` | `[100]` | Time delay in frames — sets the timescale of learned states; list syntax sweeps lags |
| hyperparams | `d` | `[2]` | Reaction-coordinate (bottleneck) dimension |
| hyperparams | `encoder_type` | `Linear` | `Linear` \| `Nonlinear` |
| hyperparams | `neuron_num1`, `neuron_num2` | `[64]` / `[128]` | Hidden-layer sizes |
| hyperparams | `batch_size`, `learning_rate` | 128 / `[1e-4]` | Training basics |
| hyperparams | `beta` | `[1e-4]` | Information-bottleneck strength — the main knob for state count (higher compresses harder → fewer states) |
| hyperparams | `threshold`, `patience`, `refinements` | 0.01 / 2 / 8 | A refinement round ends when state-population change stays under `threshold` for `patience` checks; `refinements` rounds total |
| hyperparams | `lr_scheduler_step_size`, `lr_scheduler_gamma` | 5 / 0.8 | Learning-rate decay |
| hyperparams | `log_interval` | 10000 | Logging frequency |
| hyperparams | `seed` | `[0]` | Training seed |
| hyperparams | `UpdateLabel` | `"True"` | Let SPIB refine state labels during training (core of the method) |
| hyperparams | `SaveTrajResults` | `"True"` | Write per-trajectory representations/labels/populations (consumed by TM and analysis) |

Sources: [learning_thermodynamics/config/spib.default.yaml](learning_thermodynamics/config/spib.default.yaml#L1-L34), [learning_thermodynamics/spib/config.ini.template](learning_thermodynamics/spib/config.ini.template#L1-L28), [CONFIG.md](CONFIG.md#L197-L225)

### TM (`tm.yaml`)

The TM stage trains a temperature-conditioned diffusion model over the SPIB latent space. It reads SPIB's per-trajectory representation files by naming pattern, so `file_prefix`/`file_suffix` must match what SPIB actually wrote (the defaults encode `d=2_t=100_b=0.0001`, i.e. the shipped SPIB hyperparameters — if you sweep `d`, `dt`, or `beta`, update these strings). Temperature is the active conditioning variable, read from SPIB's `tm_manifest.json` and mapped into the `[scaled_temperature_min, scaled_temperature_max]` range; the same scaling is stored in the run metadata and reused at generation time.

| Group | Key | Default | Meaning |
|-------|-----|---------|---------|
| input | `spib_dir`, `out_dir` | (commented) | SPIB output / TM output; set by `run_tm.sh` from the run file |
| input | `file_prefix` | `Unweighted_d=2_t=100_b=0.0001_learn=0.000100_` | SPIB representation filename prefix |
| input | `file_suffix` | `_mean_representation0.npy` | SPIB representation filename suffix |
| conditioning | `scaled_temperature_min` / `_max` | 1 / 20 | Physical temperatures mapped into this scaled range |
| conditioning | `perturb_scale` | 0.0 | Optional noise on the conditioning (0 = none) |
| conditioning | `strict` | true | `true` hard-fails if any manifest-listed trajectory is missing (guarantees the complete dataset); `false` skips missing files with a warning |
| training | `epochs` | 30 | Training epochs |
| training | `train_batch_size`, `learning_rate` | 256 / 0.0001 | Training basics |
| training | `model_dim` | 128 | Model width (capacity) |
| training | `num_resolutions` | 4 | Model depth |
| training | `diffusion_timesteps` | 200 | Number of diffusion steps |
| training | `seed` | 42 | Training seed; generation uses the same seed(s) |
| training | `checkpoint_id` | `model` | Checkpoint filename prefix |
| training | `checkpoint_interval` | 5 | Save `model_<epoch>.pt` every N epochs (plus rolling latest); 0 = latest only |

Sources: [learning_thermodynamics/config/tm.default.yaml](learning_thermodynamics/config/tm.default.yaml#L1-L32), [CONFIG.md](CONFIG.md#L227-L256)

## Module 5 — Generation and Backmapping Config (`generation.yaml`)

The final stage config covers three operations: building the MD reference (`training.pkl` / `validation.pkl`), generating latent samples from the trained TM model, and backmapping them by nearest-neighbour matching. Its four input paths are set by `run_generation.sh` from the run file; `spib_prefix` exists because a lag/beta sweep can leave several runs inside `spib/SPIB/`, and this string selects which one to read.

| Group | Key | Default | Meaning |
|-------|-----|---------|---------|
| reference | `md_layout` | `framework` | `framework` (`rep_<i>/T_<T>/`) \| `legacy` (`rep_<i>/openmm_<T>/`) |
| reference | `traj_name` | `traj_train.nc` | Production trajectory filename |
| reference | `validation_traj_name` | `traj_joined.nc` | Used with `--validation`; falls back to raw `traj*.nc` |
| reference | `topology` | `system.gro` | Per-T for framework runs; rep-level (`start_sys.pdb`) for legacy |
| reference | `md_selection` | `not water` | Subsets the topology to match the stripped `.nc` atom count |
| reference | `protein_selection` | `protein` | Atoms kept for rg/dssp/e2e observables |
| reference | `rg_atoms` | `all` | `all` \| `CA` (module 2 reports CA-only Rg) |
| reference | `keep_frames` | 4000 | Frame cap per traj to align with SPIB; `null` = all |
| reference | `skip_frames`, `reference_out` | (commented) | Drop leading frames (with `--validation`, the held-out tail) / override output path (default `<spib_dir>/training.pkl`) |
| reference | `amino_features`, `amino_scaling_dir` | derived | Validation reference only: AMINO features + scaling for projecting new MD through trained SPIB; auto-derived when omitted |
| generation | `seeds` | `[42]` | Which trained TM seed models to sample (must match training seeds); one output pickle per seed |
| generation | `num_samples` | 100000 | Samples per temperature |
| generation | `sample_batch_size` | 250 | Generation batch size |
| generation | `control_strength` | 1.0 | Conditioning strength during sampling |
| generation | `sample_temperatures` | (commented) | Default = the MD training temperatures; add more to interpolate/extrapolate, e.g. `[280, 290, ... 460]` |
| generation | `sample_pressures` | `[0]` | Pressures to generate at |
| backmap | `backmap_max_distance` | 0.05 | Latent-space acceptance cutoff, in units of the reference latent std — a sample is accepted if its nearest reference frame lies within it |
| backmap | `emit_structures` | false | Also write matched frames as a structure trajectory per temperature |

Sources: [generation_and_backmapping/config/generation.default.yaml](generation_and_backmapping/config/generation.default.yaml#L1-L39), [CONFIG.md](CONFIG.md#L260-L291)

## Cross-Cutting Rules

Three rules apply to every config in the repository. **First, optionality by commenting**: a commented-out key is optional, and the stage either falls back to a sensible default or derives the value automatically under the orchestrator — you only uncomment when you need to pin a value. **Second, the snapshot records the file, not derived values**: `record_config` copies the YAML as-read, but any value a module computes at runtime (for example CALVADOS `N_save`/`steps` derived from sequence length) is *not* captured in `X.used.yaml`. **Third, output collisions are guarded**: an absent output directory is created and run; an existing non-empty one stops with a warning; `--force` replaces only the selected stage's outputs; and overwriting a stage that feeds later modules prints a staleness warning naming the downstream directories without deleting them.

Sources: [CONFIG.md](CONFIG.md#L6-L24), [shared/config.sh](shared/config.sh#L27-L34), [shared/schema.md](shared/schema.md#L58-L77)

## Common Tuning Knobs

When adapting a new protein system, the repository's own guidance is that most runs change only a handful of keys per stage. These are the first levers to reach for, in pipeline order:

| Stage | Key | What it controls |
|-------|-----|------------------|
| AMINO | `cv_target` | Pairwise-distance feature count |
| AMINO | `amino_n` | Order-parameter count |
| SPIB | `dt` | Lag/timescale of learned states |
| SPIB | `d` | Latent (RC) dimension |
| SPIB | `beta` | Compression strength → number of metastable states |
| TM | `epochs`, `model_dim` | Training budget and capacity |
| TM | `scaled_temperature_min`/`max` | Conditioning range |
| Generation | `sample_temperatures` | Which temperatures to generate at |
| Generation | `num_samples` | Ensemble size per temperature |
| Generation | `backmap_max_distance` | Latent-space acceptance cutoff |

Sources: [CONFIG.md](CONFIG.md#L295-L303)

## Where to Go Next

With the key inventory in hand, natural next steps in the catalog are: [Running the Pipeline End to End](4-running-the-pipeline-end-to-end) to see these configs invoked in sequence, [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow) for how the resolved outputs land in the shared tree, and [Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots) for working with the `X.used.yaml` records in depth. For cluster-side concerns such as the `walltime` and CUDA keys, see [HPC Deployment with SLURM](19-hpc-deployment-with-slurm); to add new generators or force fields behind these same config surfaces, see [Extending Generators and Force Fields](21-extending-generators-and-force-fields).
