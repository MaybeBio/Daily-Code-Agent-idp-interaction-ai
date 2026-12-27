

This page covers **module 5 — `generation_and_backmapping/`**, the final generation stage of IDPAnneal. It takes the Thermodynamic Maps (TM) generative model trained in module 4 and produces a deployable ensemble of *real* all-atom structures: TM generates samples in the learned reaction-coordinate (SPIB latent) space, and each generated point is matched to the nearest frame of the multi-temperature MD reference, whose structure and observables it then adopts. Note the terminology: this *latent-space nearest-neighbour backmapping* is conceptually distinct from the coarse-grained→all-atom backmapping performed during pool generation (see [Coarse-Grained MD and Backmapping](8-coarse-grained-md-and-backmapping)) — here, no coordinates are generated at all; existing MD frames are *selected* to represent the generated distribution.

Sources: [README.md](generation_and_backmapping/README.md#L1-L11), [backmap.py](generation_and_backmapping/backmap.py#L1-L20)

## Why Nearest-Neighbour Backmapping

The TM model generates new conformations as points in the standardized SPIB latent space — a two-dimensional reaction coordinate (`spib1`, `spib2`) — not as atomic coordinates. To convert a generated point into a physical structure, the module exploits the fact that every latent value already appeared in the training MD: each generated point is matched to the closest MD reference frame *within a distance cutoff*, and that frame's structure and properties are adopted. The resulting ensemble consists entirely of real, physically valid structures whose distribution follows the generated model at the requested temperature. Provenance recorded during the reference build (`_traj`, `_frame`) makes the matched frames recoverable as actual coordinate trajectories.

Sources: [README.md](generation_and_backmapping/README.md#L3-L11), [build_reference.py](generation_and_backmapping/build_reference.py#L20-L27), [backmap.py](generation_and_backmapping/backmap.py#L13-L19)

```mermaid
flowchart LR
    subgraph M4["Module 4 outputs"]
        SPIB["SPIB stage<br/>tm_manifest.json<br/>representations + labels"]
        TM["tm_seed&lt;N&gt;/<br/>run_metadata.pt + models/"]
    end
    subgraph M5["Module 5 — generation_and_backmapping"]
        REF["build_reference.py<br/>training.pkl (FORMAT 1)<br/>+ _scaler.json"]
        GEN["sample_tm.py<br/>samples_seed&lt;N&gt;/T=*_P=*/*.npz"]
        BM["backmap.py<br/>cKDTree nearest-neighbour"]
        OUT["idpanneal_&lt;seed&gt;.pkl<br/>(FORMAT 2)"]
        STR["backmapped_T*.dcd<br/>(optional)"]
    end
    MD["Module 3 MD<br/>rep_i/T_T/traj_train.nc"]
    SPIB --> REF
    MD --> REF
    TM --> GEN
    REF --> BM
    GEN --> BM
    BM --> OUT
    BM -.->|--emit-structures| STR
    OUT --> VAL["Ensemble validation<br/>(page 17)"]
```

Sources: [README.md](generation_and_backmapping/README.md#L13-L28), [backmap.py](generation_and_backmapping/backmap.py#L15-L19)

## The Three-Stage Pipeline

The module is three explicit stages, deliberately split by hardware: the reference build and backmapping are CPU-bound (mdtraj + KD-tree work), while sampling is GPU-bound (reverse diffusion). This separation lets multiple seeds sample in parallel GPU jobs while the reference and matching stay off the accelerator.

| Stage | Script | Runner | Hardware | Input | Output |
|-------|--------|--------|----------|-------|--------|
| 1. Reference | `build_reference.py` | `run_reference.sh` | CPU | Module-3 trajectories + SPIB outputs | `training.pkl` (or `validation.pkl`) + `_scaler.json` |
| 2. Sampling | `sample_tm.py` | `run_generation.sh` | GPU | `tm_seed<N>/` model + metadata | `samples_seed<N>/T=*_P=*/*.npz` |
| 3. Backmap | `backmap.py` | `run_backmap.sh` | CPU | Stage 1 + Stage 2 outputs | `idpanneal_<seed>.pkl` (+ optional structures) |

Sources: [README.md](generation_and_backmapping/README.md#L31-L41), [README.md](generation_and_backmapping/README.md#L44-L64)

Seed handling is uniform across the stages. `--seeds "0 42 123"` on the runners overrides the config `seeds:` list (space- or comma-separated). Each seed reads its own trained model directory `learning_thermodynamics/tm_seed<N>/`, writes `samples_seed<N>/`, and produces `idpanneal_<seed>.pkl`. Critically, `sample_tm.py` re-seeds its sampler from the model's own metadata rather than a CLI seed, so the training and sampling randomness stay locked together — a given trained model always produces the same samples.

Sources: [README.md](generation_and_backmapping/README.md#L59-L64), [sample_tm.py](generation_and_backmapping/sample_tm.py#L71-L102), [run_generation.sh](generation_and_backmapping/run_generation.sh#L66-L77)

## Stage 1 — Building the MD Reference (`build_reference.py`)

The reference is the lookup table that backmapping queries. It is built once per run and reused: `training.pkl` in **FORMAT 1**, `Dict[temp][idx][prop]`, where `temp` is an MD temperature, `idx` the cluster-center index parsed from the SPIB colvar filenames (`colvar_<i>_<T>.npy`), and `prop` holds per-frame, frame-aligned arrays. The `tm_manifest.json` written by the SPIB stage provides the (trajectory → temperature, center) mapping, and `md_traj_path` resolves each trajectory/topology pair under either directory layout — `framework` (`rep_<i>/T_<T>/`) or `legacy` (`rep_<i>/openmm_<T>/`) — falling back to numerically ordered raw production segments (`traj1.nc`, `traj2.nc`, …) when the joined trajectory is absent.

Sources: [build_reference.py](generation_and_backmapping/build_reference.py#L1-L27), [build_reference.py](generation_and_backmapping/build_reference.py#L349-L373), [config/generation.default.yaml](generation_and_backmapping/config/generation.default.yaml#L10-L21)

Each cell of the reference combines two frame-aligned sources: MD observables computed with mdtraj, and SPIB latents/labels.

| Property | Meaning | Computation |
|----------|---------|-------------|
| `rg` | Radius of gyration (nm) | `md.compute_rg`, all heavy atoms or CA-only per `rg_atoms` |
| `e2e` | End-to-end distance | `md.compute_distances` between first/last CA |
| `asph` | Asphericity | `md.asphericity` |
| `dssp` | Per-residue secondary structure | `md.compute_dssp(simplified=False)`, raw 8-state codes |
| `spib1`, `spib2` | Reaction-coordinate values | standardized (see below) |
| `spib_label` | Metastable state per frame | column index of the one-hot label |
| `_traj`, `_top`, `_top_selection`, `_frame` | Provenance | source trajectory, topology, selection, frame index |

Sources: [build_reference.py](generation_and_backmapping/build_reference.py#L4-L21), [build_reference.py](generation_and_backmapping/build_reference.py#L418-L442), [README.md](generation_and_backmapping/README.md#L66-L85)

Frame budget alignment matters: `keep_frames: 4000` caps each trajectory at the same window SPIB trained on (200 ns), and `skip_frames` drops leading frames. Frame counts between the MD trajectory, SPIB representations, and labels are reconciled by truncation to the minimum, with an explicit warning on mismatch.

Sources: [config/generation.default.yaml](generation_and_backmapping/config/generation.default.yaml#L17-L21), [build_reference.py](generation_and_backmapping/build_reference.py#L391-L426)

There are two modes for obtaining latents. For `training.pkl`, the script reads SPIB's own per-trajectory outputs directly (`traj{k}_mean_representation0.npy` and `traj{k}_labels0.npy`). For a **validation reference** (`--validation`, producing `validation.pkl` from `traj_joined.nc`), new MD that SPIB never saw must be *projected* through the trained encoder: AMINO-selected order parameters are recomputed on the trajectory, scaled by the training min/range, then passed through the SPIB encoder and decoder (`argmax` over decoder logits gives the state label). Because a projection computed with the wrong preprocessing looks plausible and is silently wrong, the script cross-checks `amino_provenance.json` — the topology, selection, and superposition the AMINO features were computed with — against the current configuration, and refuses to proceed on mismatch unless `--skip-provenance-check` is given.

Sources: [build_reference.py](generation_and_backmapping/build_reference.py#L413-L416), [build_reference.py](generation_and_backmapping/build_reference.py#L284-L347), [build_reference.py](generation_and_backmapping/build_reference.py#L395-L411), [run_reference.sh](generation_and_backmapping/run_reference.sh#L61-L68)

> [!TIP]
> The latent standardization is the load-bearing invariant of the whole module. `build_reference.py` z-scores `spib1`/`spib2` with the *training* reference's pooled mean/std and writes them to `<out>_scaler.json`; a validation reference must reuse that same scaler via `--scaler-from` — two different scalers would place `training.pkl` and `validation.pkl` in two incompatible coordinate systems while labelling both `SPIB_1` and `SPIB_2`. Downstream, `backmap.py` detects whether a reference is standardized purely by the *presence* of this `_scaler.json` file beside the pickle.

Sources: [build_reference.py](generation_and_backmapping/build_reference.py#L444-L487), [backmap.py](generation_and_backmapping/backmap.py#L110-L117)

`--hold-out-training` makes the validation reference disjoint from training: per temperature/center cell, it skips the first `len(traj_train.nc)` frames of `traj_joined.nc`, so `validation.pkl` shares no frames with `training.pkl` — the precondition for honest held-out validation downstream (see [Ensemble Validation and Figures](17-ensemble-validation-and-figures)).

Sources: [build_reference.py](generation_and_backmapping/build_reference.py#L230-L233), [build_reference.py](generation_and_backmapping/build_reference.py#L358-L366), [run_reference.sh](generation_and_backmapping/run_reference.sh#L20-L31)

## Stage 2 — Sampling the Trained Model (`sample_tm.py`)

`sample_tm.py` reconstructs the exact training-time model from metadata: it loads `run_metadata.pt` (model dimensions, diffusion timesteps, checkpoint id, sample shape, physical temperatures/pressures), rebuilds backbone/diffusion/prior via `build_components` imported from the shared `train_tm` runfile, and loads the latest checkpoint before switching the backbone to sample mode. The module reuses the `idp-env` environment and the `thermodynamic-maps` package installed by module 4, with `PYTHONPATH` pointing at its `src/` and `runfile/` trees.

Sources: [sample_tm.py](generation_and_backmapping/sample_tm.py#L1-L27), [sample_tm.py](generation_and_backmapping/sample_tm.py#L71-L102), [run_generation.sh](generation_and_backmapping/run_generation.sh#L16-L19), [run_generation.sh](generation_and_backmapping/run_generation.sh#L64-L65)

Conditioning on temperature is what makes generation extrapolative. Physical sample temperatures are mapped into the model's conditioning range with `scale_temperature`, linearly interpolating between the *training* temperature min/max and the scaled bounds stored in metadata — which is why the config can request temperatures far beyond the six MD training points (e.g. 280–460 K). Pressures are scaled analogously. The sampling loop then runs batched reverse diffusion: `DiffusionSampler.sample_batch(x0="prior", mode="reverse", gamma=control_strength, ...)` with `network_pred_type="noise"`, writing one `.npz` per batch under `T=<temp>_P=<press>/` directories, with the physical values stamped alongside.

Sources: [sample_tm.py](generation_and_backmapping/sample_tm.py#L104-L128), [sample_tm.py](generation_and_backmapping/sample_tm.py#L130-L164), [config/generation.default.yaml](generation_and_backmapping/config/generation.default.yaml#L23-L31)

Key sampling parameters:

| Parameter | Default | Role |
|-----------|---------|------|
| `--num-samples` | 100000 (`num_samples`) | Samples per temperature |
| `--sample-batch-size` | 250 (`sample_batch_size`) | Batches per reverse-diffusion run |
| `--control-strength` | 1.0 (`control_strength`) | Strength of temperature/pressure guidance (`gamma`) |
| `--sample-temperatures` | config, else derived from `tm_manifest.json` | Physical temperatures to generate at |
| `--sample-pressures` | `[0]` | Physical pressures to generate at |
| `--likelihood` / `--n-noise-vecs` | off / 4 | Likelihood estimation with multiple noise vectors |

Sources: [sample_tm.py](generation_and_backmapping/sample_tm.py#L29-L68), [run_generation.sh](generation_and_backmapping/run_generation.sh#L58-L63)

## Stage 3 — Nearest-Neighbour Backmapping (`backmap.py`)

Backmapping is a small, well-defined algorithm operating entirely in the shared standardized latent space. First, `load_generated` globs `samples_seed<N>/T=*_P=*/*.npz`, parses the temperature from the directory name via the `T=..._P=...` regex, concatenates batch arrays, and — for 3-D targets — reduces via `coordinate_channel` to the first channel (the coordinate channel). In parallel, `pool_reference` flattens FORMAT 1 into pooled per-frame arrays: the stacked raw latents, every property concatenated across temperatures and centers, and the `(traj, top, top_selection, frame)` provenance list aligned to the pooled row order.

Sources: [backmap.py](generation_and_backmapping/backmap.py#L31-L54), [backmap.py](generation_and_backmapping/backmap.py#L57-L81)

```mermaid
flowchart TD
    A["Generated latents<br/>T=*_P=*/*.npz"] --> B{"Reference has<br/>_scaler.json?"}
    B -- "yes (standardized)" --> C["Use generated z-scored<br/>samples as-is"]
    B -- "no (raw)" --> D["Undo TM z-score:<br/>g_raw = g*tm_std + tm_mean<br/>then standardize by<br/>reference mean/std"]
    C --> E["cKDTree over standardized<br/>reference latents"]
    D --> E
    F["Check TM metadata<br/>latent_mean/latent_std vs<br/>reference stats (>5% mismatch<br/>= loud warning)"] --> E
    E --> G["query: dist, idx"]
    G --> H{"dist <= backmap_max_distance?"}
    H -- "accept" --> I["Adopt reference frame's<br/>rg/e2e/asph/dssp/spib1/spib2/<br/>spib_label; record eps"]
    H -- "reject" --> J["Dropped from ensemble"]
    I --> K["idpanneal_&lt;seed&gt;.pkl<br/>(FORMAT 2)"]
```

Sources: [backmap.py](generation_and_backmapping/backmap.py#L107-L124), [backmap.py](generation_and_backmapping/backmap.py#L126-L146), [backmap.py](generation_and_backmapping/backmap.py#L159-L188)

The coordinate-space reconciliation deserves attention because it encodes two historical conventions. If the reference pickle was written with a `_scaler.json` beside it, both the reference and the TM samples already live in TM's z-scored latent space and are used as-is. If not, the script undoes TM's z-scoring with the metadata's `latent_mean`/`latent_std`, then standardizes both sides with the reference statistics — always ending in one common space before the KD-tree query. When `--metadata` is provided, the script additionally compares TM's recorded statistics against the reference's and prints a loud warning on relative mismatches above 5% ("was training.pkl rebuilt with different settings?"), catching the classic failure mode of backmapping against a stale reference.

Sources: [backmap.py](generation_and_backmapping/backmap.py#L110-L146)

> [!TIP]
> `backmap_max_distance` (default `0.05`) is *dimensionless*: it is measured in units of the pooled reference latent standard deviation, because the query runs on standardized coordinates. It functions as an acceptance gate, not a relaxation — generated points beyond the cutoff are discarded, and every accepted sample records its acceptance distance as `eps` (the backmapping error). A per-temperature log line reports `accepted/total`, the acceptance fraction, and mean `eps`; if nothing is accepted the log explicitly says to raise the cutoff.

Sources: [config/generation.default.yaml](generation_and_backmapping/config/generation.default.yaml#L32-L35), [backmap.py](generation_and_backmapping/backmap.py#L170-L188), [README.md](generation_and_backmapping/README.md#L81-L85)

The output `idpanneal_<seed>.pkl` is **FORMAT 2**, `Dict[temp][prop]`, carrying the same property names as the reference plus `eps`. Two optional emission modes extend it for structural work: `--emit-structures` groups matched pooled frames by source trajectory (loading each trajectory once, slicing atoms if a top selection was recorded) and writes `backmapped_T<temp>.dcd` plus a `_top.pdb` per temperature into `backmapped_structures_seed<seed>/`; `--emit-provenance` writes `backmapped_T<temp>_prov.npz` with `traj/top/top_selection/frame` arrays aligned row-for-row with the pickle, enabling per-state exemplar extraction downstream.

Sources: [backmap.py](generation_and_backmapping/backmap.py#L8-L19), [backmap.py](generation_and_backmapping/backmap.py#L190-L217), [run_backmap.sh](generation_and_backmapping/run_backmap.sh#L58-L63)

## Output Formats and the Data Contract

The two pickle formats are the module's interface with the rest of the framework. Their shared property vocabulary (`rg`, `e2e`, `asph`, `dssp`, `spib1`, `spib2`, `spib_label`) is what allows validation code to compare generated ensembles against MD references directly; the nesting differs by exactly one level, reflecting the structural fact that a reference has per-frame provenance while a generated ensemble has collapsed each temperature into one pooled ensemble.

| Aspect | `training.pkl` (FORMAT 1) | `idpanneal_<seed>.pkl` (FORMAT 2) |
|--------|---------------------------|-----------------------------------|
| Nesting | `data[temperature][center][property]` | `data[temperature][property]` |
| Granularity | Per MD frame | Per accepted generated sample |
| Properties | `rg, e2e, asph, dssp, spib1, spib2, spib_label` + `_traj/_top/_top_selection/_frame` | Same observable set + `eps` (no provenance unless `--emit-provenance`) |
| Latent space | Standardized by training scaler | Matched in that same standardized space |

Sources: [README.md](generation_and_backmapping/README.md#L66-L85), [build_reference.py](generation_and_backmapping/build_reference.py#L4-L21), [backmap.py](generation_and_backmapping/backmap.py#L7-L19)

## Orchestration, Config Snapshots, and HPC Placement

Each stage has a runner that resolves the run directory (`runs/<system>/<run_id>/`) via the shared helper, records the config snapshot (`generation.used.yaml`), and enforces stage prerequisites: `run_backmap.sh` hard-fails without `training.pkl`, `run_generation.sh` hard-fails without the seed's trained model, and `run_reference.sh` refuses to run unless a SPIB model has been promoted — it reads the `file_prefix` from `promoted.json` to disambiguate the correct SPIB run when a lag/beta scan left several in `spib/SPIB/` (building the reference in a different latent space than the model was trained in is the most destructive silent error this module guards against).

Sources: [run_reference.sh](generation_and_backmapping/run_reference.sh#L40-L59), [run_generation.sh](generation_and_backmapping/run_generation.sh#L37-L44), [run_backmap.sh](generation_and_backmapping/run_backmap.sh#L37-L45), [build_reference.py](generation_and_backmapping/build_reference.py#L126-L147)

SLURM wrappers keep the hardware contract explicit. `generation.sl` requests one NVIDIA L40S for up to 12 hours, exports a per-job micromamba cache under `$TMPDIR`, and — before any sampling — runs `gpu_probe_or_exit` so a node whose GPU cannot create a PyTorch context is rejected immediately rather than failing mid-run. `reference.sl` is a 4-core, 64 GB, 6-hour CPU job. When temperature lists are not configured, `run_generation.sh` derives them from the distinct temperatures in `tm_manifest.json`, keeping generation aligned with the MD training grid by default while still allowing extrapolation via explicit `sample_temperatures`.

Sources: [generation.sl](generation_and_backmapping/generation.sl#L1-L33), [reference.sl](generation_and_backmapping/reference.sl#L1-L24), [run_generation.sh](generation_and_backmapping/run_generation.sh#L58-L63), [README.md](generation_and_backmapping/README.md#L44-L64)

## Configuration Summary

All keys live in the run's `config/generation.yaml` (working copy of `generation.default.yaml`; see [Configuration Reference](18-configuration-reference) for the three-form config discipline).

| Key | Default | Meaning |
|-----|---------|---------|
| `spib_dir` / `tm_dir` / `md_root` | set by runners | Module 4 SPIB dir, per-seed TM dir, module-3 MD root |
| `spib_prefix` | — | Substring selecting the SPIB run when a scan left several |
| `md_layout` | `framework` | `framework` (`rep_<i>/T_<T>/`) or `legacy` (`rep_<i>/openmm_<T>/`) |
| `traj_name` / `validation_traj_name` | `traj_train.nc` / `traj_joined.nc` | Training window vs joined (validation) trajectory |
| `topology` / `md_selection` / `protein_selection` | `system.gro` / `not water` / `protein` | Topology and atom selections matching the stripped trajectories |
| `rg_atoms` | `all` | `all` or `CA` (module-2 clustering reports CA-only Rg) |
| `keep_frames` / `skip_frames` | 4000 / unset | Per-trajectory cap (aligns with SPIB's 200 ns) / leading-frame drop |
| `seeds` | `[42]` | Which trained TM seed models to sample |
| `num_samples` / `sample_batch_size` / `control_strength` | 100000 / 250 / 1.0 | Sampling volume, batching, guidance strength |
| `sample_temperatures` / `sample_pressures` | MD training temps / `[0]` | Generation conditions (extrapolation allowed) |
| `backmap_max_distance` | `0.05` | Latent-space acceptance cutoff, in reference latent std units |
| `emit_structures` | `false` | Also write matched frames as a trajectory per temperature |
| `amino_features` / `amino_scaling_dir` | derived | AMINO features + training scaling for the validation projection |

Sources: [config/generation.default.yaml](generation_and_backmapping/config/generation.default.yaml#L1-L39)

## Operating the Module

The canonical sequence, per run (after [Thermodynamic Maps Generative Model](15-thermodynamic-maps-generative-model) training and SPIB promotion):

```bash
# 1. reference (training.pkl), once per run — CPU
./run_reference.sh <system-file> --run-id R                 # [--submit] for a CPU batch job
./run_reference.sh <system-file> --run-id R --validation --hold-out-training

# 2. sample the trained model(s) on GPU — one samples_seed<N>/ per seed
./run_generation.sh <system-file> --run-id R --seeds "0 42 123" --submit

# 3. backmap each seed's samples to idpanneal_<seed>.pkl — CPU
./run_backmap.sh <system-file> --run-id R --seeds "0 42 123"   # [--emit-structures] [--emit-provenance]
```

Sources: [README.md](generation_and_backmapping/README.md#L47-L57), [run_reference.sh](generation_and_backmapping/run_reference.sh#L30-L31), [run_backmap.sh](generation_and_backmapping/run_backmap.sh#L3)

A disciplined verification loop at the end of stage 3 is worthwhile: check the per-temperature acceptance fractions and mean `eps` in the backmap log, and compare `idpanneal_<seed>.pkl` observables against both `training.pkl` (fit quality) and `validation.pkl` (held-out generalization) — the figures module automates exactly this comparison, as described in [Ensemble Validation and Figures](17-ensemble-validation-and-figures). For the surrounding run-directory layout and how artifacts flow between modules, see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow); for batch-submission details beyond this module's two scripts, see [HPC Deployment with SLURM](19-hpc-deployment-with-slurm).
