

This page walks you through one complete IDPAnneal experiment — from a bare FASTA file to a backmapped, temperature-conditioned structural ensemble — using the framework's own orchestrator scripts. It is command-level and operational: every stage is invoked with a wrapper script against a single **system file**, and each stage reads the previous stage's output from a shared run directory by convention. The physics inside each stage (generators, force fields, AMINO/SPIB/TM) is deliberately out of scope here; those are covered by the Deep Dive pages linked in the reading progression at the end.

The workflow is five sequential stages: pool generation → clustering → multi-temperature all-atom MD → learning thermodynamics (AMINO → SPIB → Thermodynamic Maps) → generation + backmapping. Before running anything, you need exactly one piece of local setup: `shared/paths.sh` (copied from the template), which every wrapper sources to locate the framework root, output storage, and micromamba binary. There is no hidden global state — behaviour is controlled entirely by the system file plus the per-run YAML configs created at run initialization.

![IDPAnneal workflow](https://github.com/tiwarylab/IDPAnneal/blob/main/docs/fig1_idpanneal.png?raw=true)

*The IDPAnneal workflow: (A) conformation pool (CG-MD + AF2-rMSA), (B) clustering, (C) multi-temperature all-atom MD, (D) AMINO → SPIB → Thermodynamic Maps, (E) nearest-neighbour backmapping, (F) validation MD, (G) ensemble-level evaluation.*

Sources: [README.md](README.md#L3-L33), [README.md](README.md#L303-L315), [paths.sh.template](shared/paths.sh.template#L1-L28)

## The Run Directory Contract

All work is organized by **run**: a `(system, run_id)` pair. Every module writes into one shared tree — `runs/<system>/<run_id>/<module>/` — so each stage finds the previous stage's output predictably. The `<system>` name is the FASTA header's first token (not the YAML filename or directory), and `<run_id>` defaults to `run_000`, `run_001`, … when created via the scripts, or a timestamp via `--run-id auto`. Five module directories appear in a fixed order: `conformation_pool/`, `clustering/`, `multitemp_aamd/`, `learning_thermodynamics/` (with `amino/`, `spib/`, `tm_seed<seed>/`), and `generation_and_backmapping/`.

```mermaid
flowchart LR
    subgraph RUN["runs/&lt;system&gt;/&lt;run_id&gt;/"]
        CFG["config/<br/>one YAML per stage"] -->|"edited per run"| STAGES
        subgraph STAGES["module output tree"]
            M1["conformation_pool/<br/>traj_AA.dcd + top_AA.pdb"] --> M2["clustering/<br/>cc_*.pdb centers"] --> M3["multitemp_aamd/<br/>rep_i/T_temp/traj_joined.nc"] --> M4["learning_thermodynamics/<br/>amino → spib → tm_seedN"] --> M5["generation_and_backmapping/<br/>training.pkl → idpanneal_N.pkl"]
        end
        SNAP["*.used.yaml<br/>as-read config snapshots"]
    end
```

Each stage's handoff artifact is explicit: the pool produces all-atom `traj_AA.dcd` + topology (optionally standardized to one amber14 topology with `STANDARDIZE=1`); clustering produces `selected_structures/cc_*.pdb` centers; the MD campaign produces per-cell `traj_joined.nc` (plus `traj_train.nc` for the training window); learning produces `promoted.json` and `tm_seed<seed>/outputs/training/run_metadata.pt` (the module-4 → module-5 contract); generation produces `training.pkl` and `idpanneal_<seed>.pkl`. The full per-module output contract is documented in the run schema.

Sources: [shared/schema.md](shared/schema.md#L1-L77), [README.md](README.md#L73-L102), [run_pool.sh](conformation_pool_generation/run_pool.sh#L10-L14)

## Prerequisites and One-Time Setup

Before the first run, copy `shared/paths.sh.template` to `shared/paths.sh` and edit it: `MAMBA_BIN` is required (micromamba or conda), `RUNS` defaults to `<repo>/runs` but should point at large storage on a cluster, `TMPDIR` at big/fast storage for environment builds, and `COLABFOLD_TAG` / `OPENMM_CUDA_VERSION` optionally pin CUDA builds. Every wrapper hard-fails if `shared/paths.sh` is missing and re-exports `RUNS` and `MAMBA_BIN` as required variables — this single file is the only site-specific configuration in the framework.

Then build each module's self-contained environment under its own `tools/` directory (modules 4 and 5 share one `idp-env`): install the lighter modules first, `conformation_pool_generation` last (its ColabFold step needs an Apptainer container runtime and is slowest). The full sequence is covered by [Installation and Module Environments](3-installation-and-module-environments); the operational requirements to keep in mind here are: an NVIDIA GPU for the GPU stages (MD production, model training, generation), CPU sufficing for featurization/clustering/analysis, and a SLURM scheduler assumed by the batch scripts — though every stage can also run inline without SLURM.

Sources: [paths.sh.template](shared/paths.sh.template#L9-L28), [run_pool.sh](conformation_pool_generation/run_pool.sh#L20-L25), [README.md](README.md#L123-L201)

## Step 0 — Create a System and Its First Run

Two root scripts establish the run. `new_run.sh <fasta> [--name NAME] [--msa-depths "8,16 4,8"] [--cgmd calvados|hps-ss] [--gen "bioemu idpforge"] [--run-id ID]` normalizes the FASTA header so the resolved name equals the directory name, writes the **system file** `$RUNS/$NAME/$NAME.yaml` (containing `fasta:`, and only the module-1 choices you passed: `colabfold.msa_depths`, `cgmd`, `gen`), then immediately chains into `init_run.sh`. `init_run.sh <system.yaml> [--run-id ID]` validates the system file and FASTA, derives the system name from the FASTA header, creates `$RUNS/$NAME/<run_id>/config/`, and seeds it by copying every module's `config/*.default.yaml` into `config/<name>.yaml` — so a fresh run is fully configurable before any stage executes.

Omitting `--msa-depths` skips ColabFold in stage 1; omitting `--cgmd` skips the coarse-grained half entirely — these choices live in the system file and are consumed by every wrapper thereafter. The scripts print the run path on the last line; a convenient shell pattern from the README is `RUN=runs/MyProtein/MyProtein.yaml; ID=run_000`, reused by every subsequent command.

```bash
./new_run.sh MyProtein.fasta --msa-depths "8,16" --cgmd calvados   # → runs/MyProtein/run_000/config/
./init_run.sh runs/MyProtein/MyProtein.yaml                        # a further run → run_001
RUN=runs/MyProtein/MyProtein.yaml ; ID=run_000
```

Sources: [new_run.sh](new_run.sh#L1-L68), [init_run.sh](init_run.sh#L25-L79), [README.md](README.md#L223-L234)

## The End-to-End Command Chain

The complete pipeline, in execution order, with the collision/staleness guards each wrapper applies:

```mermaid
flowchart TD
    A["new_run.sh MyProtein.fasta<br/>--msa-depths / --cgmd"] --> B["init_run.sh system.yaml<br/>seeds config/ from module defaults"]
    B --> S1["① run_pool.sh $RUN --run-id $ID all<br/>colabfold + cgmd → traj_AA.dcd"]
    S1 --> S2["② run_clustering.sh<br/>pool → cc_*.pdb centers"]
    S2 --> S3a["③a setup.sh<br/>rep_i/T_temp dirs + prep_array.sl"]
    S3a --> S3b["sbatch prep_array.sl<br/>GROMACS prep → system.{gro,top}"]
    S3b --> S3c["③b launch_campaign.sh<br/>idempotent production submitter"]
    S3c --> S3d{"all cells<br/>simulation.finished?"}
    S3d -- "no (re-run)" --> S3c
    S3d -- yes --> S3e["③c join_trajectories.sh --train<br/>traj_train.nc (+ traj_joined.nc)"]
    S3e --> S4a["④a run_amino.sh<br/>order parameters → amino/"]
    S4a --> S4b["④b run_spib.sh<br/>lag screening → screening_dt/"]
    S4b --> S4c["④c promote_spib.sh --from screening_dt/dt_N<br/>promoted.json"]
    S4c --> S4d["④d run_tm.sh --seed N<br/>tm_seedN/run_metadata.pt"]
    S4d --> S5a["⑤a run_reference.sh<br/>training.pkl"]
    S5a --> S5b["⑤b run_generation.sh --seeds N<br/>samples_seedN/"]
    S5b --> S5c["⑤c run_backmap.sh --seeds N<br/>idpanneal_N.pkl"]
```

Every wrapper follows the same interface discipline: positional `<run.yaml>`, `--run-id` resolved via the precedence *CLI > system file `run_id` key > `default`*, a collision check that refuses to overwrite non-empty stage outputs without `--force`, a config snapshot (`record_config`) copied beside each output, and a staleness warning when downstream module directories already exist. `--submit` on the wrappers that support it dispatches the same orchestrator as a SLURM batch job instead of running inline. The command map below is the operational reference for the rest of this page.

| Stage | Wrapper | Key flags | Reads | Writes |
|---|---|---|---|---|
| ① Pool | `conformation_pool_generation/run_pool.sh` | `[colabfold\|cgmd\|all]`, `--run-id`, `--force`, `--submit` | system file, `config/{colabfold,calvados,hpsss}.yaml` | `conformation_pool/` |
| ② Clustering | `clustering/run_clustering.sh` | `--run-id`, `--force` | `conformation_pool/` | `clustering/` |
| ③ Setup | `multitemp_aamd/setup.sh` | `--run-id`, `--local` | `clustering/` | `multitemp_aamd/rep_*/`, `prep_array.sl` |
| ③ Prep | `sbatch prep_array.sl` | — | `rep_*/input.pdb` | `rep_*/system.{gro,top}` |
| ③ Production | `multitemp_aamd/launch_campaign.sh` | `--run-id`, `--max-resubmit N`, `--dry-run`, `--extend` | `rep_*/T_*/` | `traj*.nc`, marker files |
| ③ Status | `campaign_status.py --mt …` | `--target N` | NetCDF frame counts | read-only report |
| ③ Join | `multitemp_aamd/join_trajectories.sh` | `--train`, `--output`, `--max-ns`, `--force` | `traj*.nc` | `traj_train.nc` / `traj_joined.nc` |
| ④ AMINO | `learning_thermodynamics/amino/run_amino.sh` | `--run-id`, `--submit` | `multitemp_aamd/` | `learning_thermodynamics/amino/` |
| ④ SPIB | `learning_thermodynamics/spib/run_spib.sh` | `--prep-only`, `--no-analysis`, `--screen-beta` | `amino/` | `spib/screening_dt/`, `summary.txt` |
| ④ Promote | `learning_thermodynamics/spib/promote_spib.sh` | `--from DIR`, `--in-place`, `--prefix S` | screening dirs | `spib/SPIB/`, `promoted.json` |
| ④ TM | `learning_thermodynamics/tm/run_tm.sh` | `--seed N`, `--spib-prefix`, `--submit` | `spib/` | `tm_seed<seed>/` |
| ⑤ Reference | `generation_and_backmapping/run_reference.sh` | `--validation`, `--hold-out-training`, `--submit` | `multitemp_aamd/`, `spib/` | `training.pkl` / `validation.pkl` |
| ⑤ Sample | `generation_and_backmapping/run_generation.sh` | `--seeds "0 42"`, `--submit` | `tm_seed<seed>/` | `samples_seed<seed>/` |
| ⑤ Backmap | `generation_and_backmapping/run_backmap.sh` | `--seeds "0 42"`, `--emit-structures`, `--emit-provenance` | samples, `training.pkl` | `idpanneal_<seed>.pkl` |

Sources: [helper.py](conformation_pool_generation/helper.py#L27-L71), [README.md](README.md#L236-L266), [shared/schema.md](shared/schema.md#L70-L77)

## Stage 1 — Conformation Pool

`conformation_pool_generation/run_pool.sh $RUN --run-id $ID [colabfold|cgmd|all]` runs the module-1 generators. `all` (default) runs both halves: the ColabFold half is skipped cleanly if the system file has no `msa_depths`, and the CG half dispatches on the system file's `cgmd` key (`calvados` → CALVADOS2 simulation + cg2all backmapping, `hps-ss` → HOOMD HPS-SS + cg2all; unset → skipped). Each generator sub-step checks for output collisions independently, so a re-run with `--force` replaces only the targeted stage's outputs. Both halves converge on the same deliverable: all-atom `traj_AA.dcd` + `top_AA.pdb` under `AF2_rMSA/<depth>/`, `calvados/`, or `hps_ss/`.

Two environment toggles apply post-processing across generators: `STANDARDIZE=1` adds hydrogens to the amber14 all-atom standard (optionally minimizing with `MINIMIZE=1`), which guarantees all generators share one topology — useful for module 2. `--submit` sends the whole stage through `submit.sbatch` instead of running inline, with the log landing in the run's `conformation_pool/` directory.

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L42-L45), [run_pool.sh](conformation_pool_generation/run_pool.sh#L186-L193), [run_pool.sh](conformation_pool_generation/run_pool.sh#L221-L226), [shared/schema.md](shared/schema.md#L27-L35)

## Stage 2 — Clustering

`clustering/run_clustering.sh $RUN --run-id $ID` reads the pool at `runs/<system>/<run_id>/conformation_pool/` and writes representative cluster centers to `runs/<system>/<run_id>/clustering/`. The wrapper hard-fails with a clear message if module 1 has not run, and selects which pool sub-directory to cluster from the system file's `cgmd` choice (falling back to `calvados` when unset). Its output contract — `cc_*.pdb` files under `selected_structures/` — is exactly what module 3's setup enumerates; the clustering methodology (CV selection, diagnostics) is covered in [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection).

Sources: [run_clustering.sh](clustering/run_clustering.sh#L41-L54), [shared/schema.md](shared/schema.md#L37-L42)

## Stage 3 — Multi-Temperature MD Campaign

Module 3 is the only stage with a multi-step sub-chain, driven by a `rep_<i>/T_<temp>` cell grid (one cell per cluster center × temperature):

1. **`multitemp_aamd/setup.sh $RUN --run-id $ID`** — reads `cc_*.pdb` centers, stages `rep_<i>/input.pdb` plus one `T_<temp>/` directory per temperature, and templates `production.sl`, `restart.sl`, and `extend.sl` into each cell with the run's engine, temperatures, and walltimes baked in. The MD engine comes from `engine` in `config/sim.yaml` (`stock` OpenMM by default, `cupotential` opt-in); setup locks the engine into each cell on first run, and stock/cupotential checkpoints are not interchangeable, so a resume must keep the same engine. It also writes `prep_array.sl` and prints the exact next commands.
2. **`sbatch …/multitemp_aamd/prep_array.sl`** — GROMACS system preparation (CPU, one array task per center, embarrassingly parallel) producing `rep_<i>/system.{gro,top}`. Use `--local` on setup.sh to prep a single center sequentially instead.
3. **`multitemp_aamd/launch_campaign.sh $RUN --run-id $ID`** — the idempotent production submitter. Re-running it repeatedly converges to all-finished: each cell with `simulation.finished` is skipped, any cell whose job name appears in `squeue` is skipped, and only unfinished, unqueued cells get `sbatch production.sl` (which resumes from `state_latest.chk` via step accounting). A per-cell resubmit counter (default cap `--max-resubmit 20`, probe failures excluded from the budget) retires genuinely broken trajectories, and `.bad_node` files trigger a campaign-wide `--exclude` until removed. `--dry-run` previews submissions; `--extend` chains longer runs via `extend.sl` once the base production finished.
4. **Monitor with `campaign_status.py --mt runs/<sys>/<id>/multitemp_aamd [--target N]`** — a read-only rep × temperature table of stage markers and trajectory lengths (ns).
5. **`multitemp_aamd/join_trajectories.sh $RUN --run-id $ID --train`** — after the campaign completes, stitches each finished cell's `traj*.nc` segments (trimming restart overlaps) into continuous trajectories. `--train` cuts the training window at `train_ns` → `traj_train.nc` (what AMINO and `training.pkl` read); re-run without `--train` for the full `traj_joined.nc` (what `validation.pkl` reads).

> [!TIP]
> `launch_campaign.sh` is designed as a *safety net*, not a routine tool: SLURM auto-requeues preempted jobs (`production.sl` carries `--requeue`), so you only need to re-run the launcher for runs that fully died — crash, requeue disabled, or wall-clock expiry without requeue. Its idempotency makes this safe to do blindly.

Sources: [setup.sh](multitemp_aamd/setup.sh#L48-L130), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L3-L21), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L98-L157), [join_trajectories.sh](multitemp_aamd/join_trajectories.sh#L43-L72), [campaign_status.py](multitemp_aamd/campaign_status.py#L1-L26)

## Stage 4 — Learning Thermodynamics

Module 4 runs as a strict four-step sub-chain, each guarded by the previous step's artifact:

1. **AMINO** — `learning_thermodynamics/amino/run_amino.sh $RUN --run-id $ID` featurizes the module-3 trajectories into selected order parameters + `colvar_<i>_<T>.npy` + scaling, written to `learning_thermodynamics/amino/`. Fails fast if `multitemp_aamd/` doesn't exist.
2. **SPIB screening** — `learning_thermodynamics/spib/run_spib.sh $RUN --run-id $ID` first runs shared prep (PCA-KMeans labels + the explicit file→temperature contract `tm_manifest.json`), then lays out one `screening_dt/dt_<N>/` per lag from the run's `spib.yaml`, optionally `screening_beta/beta_<B>/` at the first lag with `--screen-beta`, and submits **one GPU job** that trains and analyzes every lag in turn, writing `screening_dt/summary.txt`. Nothing is promoted automatically — you read the summary and choose.
3. **Promote** — `learning_thermodynamics/spib/promote_spib.sh $RUN --run-id $ID --from screening_dt/dt_<N>` copies the chosen model to `spib/SPIB/` and writes `promoted.json` (lag, beta, state count, `file_prefix`) while stamping `file_prefix` into `tm_manifest.json`. This promotion step is the explicit human-in-the-loop gate: both TM training and module 5 hard-fail without it.
4. **Thermodynamic Maps** — `learning_thermodynamics/tm/run_tm.sh $RUN --run-id $ID --seed 42` trains the TM diffusion model on the promoted SPIB latent space, writing `tm_seed<seed>/models/` + `outputs/training/run_metadata.pt`. The seed resolves CLI > config (default 42) and is baked into the output directory name, so runs with different seeds share one SPIB input while module 5 can address each model independently.

Sources: [run_amino.sh](learning_thermodynamics/amino/run_amino.sh#L30-L54), [run_spib.sh](learning_thermodynamics/spib/run_spib.sh#L53-L96), [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L38-L92), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L44-L52), [run_tm.sh](learning_thermodynamics/tm/run_tm.sh#L84-L99)

## Stage 5 — Generation and Backmapping

Module 5 splits into three CPU/GPU-separated sub-stages against the run's `generation.yaml`:

1. **Reference** — `generation_and_backmapping/run_reference.sh $RUN --run-id $ID` builds `training.pkl` (MD observables + reaction-coordinate values) from the MD trajectories and the promoted SPIB prefix. Later, `--validation` builds `validation.pkl` from the full `traj_joined.nc` (requiring `training.pkl` first, since it borrows the training scaler; `--hold-out-training` additionally excludes the training window from validation).
2. **Sampling (GPU)** — `run_generation.sh $RUN --run-id $ID --seeds 42 [--submit]` runs the trained TM model per seed, requiring `learning_thermodynamics/tm_seed<seed>/` for each requested seed and writing `samples_seed<seed>/`. Sample temperatures default to the config's list or, if absent, the temperatures recorded in `tm_manifest.json`.
3. **Backmapping (CPU)** — `run_backmap.sh $RUN --run-id $ID --seeds 42` maps each seed's latent samples to atomistic structures using `training.pkl` as the nearest-neighbour reference, producing the final deliverable `idpanneal_<seed>.pkl` (optionally emitting PDB structures and provenance with `--emit-structures --emit-provenance`).

The seed bookkeeping is the one coupling to respect: `run_generation.sh` and `run_backmap.sh` must be passed the same `--seeds` as the `run_tm.sh --seed` that produced the models — a mismatch fails with an explicit "no trained model at `tm_seed<seed>`" error rather than silently generating from the wrong model.

Sources: [run_reference.sh](generation_and_backmapping/run_reference.sh#L48-L76), [run_generation.sh](generation_and_backmapping/run_generation.sh#L54-L79), [run_backmap.sh](generation_and_backmapping/run_backmap.sh#L43-L64)

## Safety Rails: Collisions, Staleness, and Config Snapshots

The wrappers enforce a uniform **collision policy** across all stages: an absent output directory is created and run; an existing non-empty directory **stops with a warning** (no overwrite); `--force` replaces *only* the selected stage's outputs; and overwriting a stage whose outputs feed later modules prints a staleness warning naming the existing downstream directories — it never deletes them, leaving you to re-run the affected stages. This is implemented once in the shared `helper.py` (`check-collision`, `warn-downstream`) against the fixed module order, so behaviour is identical at every stage.

Reproducibility is handled by a two-layer config convention: each run's `config/` holds the live YAMLs (edit these to tune the run — each stage reads from there), while `record_config` snapshots each stage's config as-read to `<stage>/<name>.used.yaml` beside its output, plus the system file as `run.used.yaml` at the run root. The two layers differ only if a config was edited between two stages of the same run — which is precisely when the snapshots tell you what actually produced a given result.

> [!TIP]
> Every wrapper re-derives the run root from `run-spec` (system file → FASTA → header name) rather than trusting the path you typed, so `runs/MyProtein/MyProtein.yaml` always resolves the same tree regardless of where you invoke it from — that's how each stage locates the previous stage's output without any explicit wiring.

Sources: [shared/config.sh](shared/config.sh#L19-L34), [helper.py](conformation_pool_generation/helper.py#L41-L71), [README.md](README.md#L278-L297), [shared/schema.md](shared/schema.md#L70-L77)

## Troubleshooting the End-to-End Run

Most failure modes surface as guard messages from the wrappers themselves; the table below maps each symptom to its verified cause and remedy.

| Symptom (exact guard) | Cause | Remedy |
|---|---|---|
| `ERROR: missing …/config/<x>.yaml (initialise this run with init_run.sh)` | Wrapper found no per-run config | Run `init_run.sh <system.yaml>` first |
| `ERROR: no conformation_pool at … (run module 1 first)` | Stage 2 ran before stage 1 | Execute `run_pool.sh` |
| `ERROR: no cluster centers at … (run clustering first)` | Stage 3 setup before stage 2 | Execute `run_clustering.sh` |
| `[collision] … already has outputs. Re-run with --force …` | Non-empty stage output, no overwrite | Pass `--force` (stage-only) or a new `--run-id` |
| `[stale] downstream outputs may now be out of date (not deleted): …` | Re-ran an upstream stage | Re-run the named downstream stages |
| `rep_<i>: system.{gro,top} missing -> run prep first; skipping its temps` | Prep array not yet run/finished | `sbatch prep_array.sl`, re-run launcher |
| `<name>: hit max-resubmit (N>=20) -> SKIP, investigate <dir>` | Cell repeatedly died | Inspect the cell dir; fix root cause, reset `.resubmit_count` |
| `excluding nodes the GPU probe rejected: …` | `.bad_node` files present | Exclusion is automatic/campaign-wide; clear files once nodes are fixed (`find "$BASE" -name .bad_node -delete`) |
| `ERROR: no promoted.json — promote a screened SPIB model first` | TM/reference ran before promotion | Run `promote_spib.sh --from screening_dt/dt_<N>` |
| `ERROR: several models; pass --prefix to pick one` | Ambiguous SPIB weight file | Re-run promote with `--prefix <unique substring>` |
| `ERROR: no trained model at tm_seed<seed>` | Generation/backmap seed ≠ TM seed | Use the same `--seeds` as `run_tm.sh --seed` |
| `ERROR: no reference training.pkl (run run_reference.sh first)` | Backmap before reference | Run `run_reference.sh` |
| `--hold-out-training requires --validation` | Flag misuse | Pass both together |

Sources: [helper.py](conformation_pool_generation/helper.py#L41-L71), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L61-L151), [run_clustering.sh](clustering/run_clustering.sh#L41-L44), [setup.sh](multitemp_aamd/setup.sh#L100-L103), [promote_spib.sh](learning_thermodynamics/spib/promote_spib.sh#L55-L59), [run_generation.sh](generation_and_backmapping/run_generation.sh#L68-L69), [run_backmap.sh](generation_and_backmapping/run_backmap.sh#L43-L44), [run_reference.sh](run_reference.sh#L30-L31)

## Reading Progression

You have now executed the pipeline operationally. The natural next steps follow the catalog: [Architecture Overview](5-architecture-overview) explains why the framework is shaped as per-run directories + per-module environments; [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow) formalizes the tree and handoff artifacts this page used informally. Then descend into the stages you actually ran: [Conformational Pool Generators](7-conformational-pool-generators) through [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection), [MD Campaign Orchestration](10-md-campaign-orchestration) through [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines), [AMINO](13-amino-feature-reduction), [SPIB](14-spib-reaction-coordinates-and-metastable-states), and [Thermodynamic Maps](15-thermodynamic-maps-generative-model), ending with [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping) and [Ensemble Validation and Figures](17-ensemble-validation-and-figures). For reference material, [Configuration Reference](18-configuration-reference) documents every YAML key you edited in `config/`, and [HPC Deployment with SLURM](19-hpc-deployment-with-slurm) details the batch scripts behind every `--submit` flag used on this page.
