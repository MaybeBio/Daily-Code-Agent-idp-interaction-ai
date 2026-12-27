

This page documents how IDPAnneal executes on SLURM-managed clusters: the shared configuration foundation every job sources, the template-instantiation pattern that generates per-cell job scripts, the resilience guards embedded inside each SBATCH script, and the idempotent campaign launcher that converges a multi-temperature MD campaign to completion. The design goal is that a full pipeline — hundreds of (center × temperature) GPU trajectories — survives preemption, broken GPUs, and NaN blow-ups without a human babysitting the queue.

## Deployment Architecture: Shared Foundation First

Every SLURM entry point in the repository resolves its environment from one file you create before anything runs: `shared/paths.sh`, produced by copying `shared/paths.sh.template`. This file pins the framework root (`IDPANNEAL_ROOT`, auto-detected from the script location), the run output root (`RUNS`, which you should point at large/fast cluster storage since the run tree `runs/<system>/<run_id>/<module>/` holds all trajectories), the micromamba prefix and binary (`MAMBA_ROOT_PREFIX`, `MAMBA_BIN`), and the scratch directory (`TMPDIR`, deliberately defaulted under `RUNS` because node-local `/tmp` on clusters is typically too small for conda/pip extraction). It also exposes optional CUDA pin-downs for installs (`COLABFOLD_TAG`, `OPENMM_CUDA_VERSION`), which matter because OpenMM/CUDA builds must match your driver's maximum supported CUDA version. Module scripts derive everything else from these values, so edit order does not matter.
Sources: [paths.sh.template](shared/paths.sh.template#L1-L28), [schema.md](shared/schema.md#L1-L20)

Two more shared scripts supply behavior every job reuses. `shared/config.sh` defines `ensure_config` (materialize a gitignored working `config/X.yaml` from the tracked `X.default.yaml` on first use) and `record_config` (snapshot the config as-read next to a stage's output, so a result carries the settings that produced it). `shared/gpu_probe.sh` defines `gpu_probe_or_exit`, a runtime GPU sanity check invoked at the top of every GPU job: it builds a minimal OpenMM CUDA context (or a torch CUDA tensor sum) inside the job's micromamba environment, printing the device name on success.
Sources: [config.sh](shared/config.sh#L19-L34), [gpu_probe.sh](shared/gpu_probe.sh#L16-L38)

The full deployment stack, from one-time cluster setup down to a running trajectory, layers as follows:

```mermaid
graph TB
    subgraph one-time["One-time cluster setup"]
        P["shared/paths.sh<br/>(copied from .template)"]
        INST["install.sh per module<br/>(builds tools/ envs)"]
    end
    subgraph generation["Job script generation"]
        SETUP["multitemp_aamd/setup.sh<br/>reads config/sim.yaml"]
        TEMPL["slurm/*.sl templates<br/>__PLACEHOLDER__ slots"]
        FILLED["per-cell scripts<br/>rep_i/T_temp/production.sl"]
    end
    subgraph execution["SLURM execution layer"]
        PREP["prep_array.sl<br/>CPU array job"]
        PROD["production.sl<br/>GPU job per cell"]
        LAUNCH["launch_campaign.sh<br/>idempotent resubmitter"]
    end
    subgraph injob["In-job guards (all GPU jobs)"]
        CACHE["per-job micromamba cache"]
        PROBE["gpu_probe_or_exit"]
        NAN["NaN auto-restart loop"]
    end
    P --> SETUP
    INST --> SETUP
    SETUP --> TEMPL --> FILLED
    FILLED --> PREP
    FILLED --> PROD
    LAUNCH -->|"sbatch + --exclude"| PROD
    PROD --> CACHE --> PROBE --> NAN
```

## Job Script Inventory and Resource Profiles

Each pipeline module ships its own SBATCH scripts, and their resource declarations form a deliberate taxonomy across three axes: partition (`beacon` for the reliable/queueable tier, `scavenger` for preemptible spare capacity), QoS, and GPU specificity (named `nvidia_l40s` GRES where a specific GPU model matters, generic `gpu:1` where any GPU suffices). The most demanding and least trustworthy work sits on different tiers: MD production and extensions run under `scavenger/scavenger` with `--requeue` (accepting preemption because restarts are cheap), while preparation, training, and sampling jobs run on `beacon` with fixed walltimes.
Sources: [production.sl](multitemp_aamd/slurm/production.sl#L1-L13), [prep_array.sl](multitemp_aamd/slurm/prep_array.sl#L1-L11)

| Job script | Module | Partition / QoS | GPU | CPU / Mem | Walltime | Notes |
|---|---|---|---|---|---|---|
| `prep_array.sl` | multitemp_aamd | beacon / default | none | 4 / 16gb | 4:00:00 | `--array=0-__NMAX__`, one CPU task per center |
| `production.sl` | multitemp_aamd | scavenger / scavenger | `nvidia_l40s:1` | 1 | `__WALLTIME__` | `--requeue`; equilibration + production per cell |
| `restart.sl` | multitemp_aamd | scavenger / scavenger | `nvidia_l40s:1` | 1 | `__WALLTIME__` | resume from `state_latest.chk` |
| `extend.sl` | multitemp_aamd | scavenger / scavenger | `nvidia_l40s:1` | 1 | `__EXTWALLTIME__` | `--requeue`; targets `extension_<N>.finished` |
| `submit.sbatch` | conformation_pool_generation | beacon / default | `gpu:1` | 4 tasks / 32gb | 24:00:00 | wraps `run_pool.sh` |
| `spib.sl` | learning_thermodynamics/spib | beacon / default | `nvidia_l40s:1` | 1 | 1-23:59:59 | trains each lag/beta screening dir in turn |
| `tm.sl` | learning_thermodynamics/tm | beacon / default | `nvidia_l40s:1` | 1 | 0-12:59:59 | re-invokes `run_tm.sh` inline |
| `generation.sl` | generation_and_backmapping | beacon / default | `nvidia_l40s:1` | 4 / 64gb | 0-11:59:59 | TM sampling; re-invokes `run_generation.sh` |
| `reference.sl` | generation_and_backmapping | beacon / medium | none | 4 / 64gb | 0-06:00:00 | CPU-only reference ensemble build |
| `amino.sl` | learning_thermodynamics/amino | beacon / medium | none | 8 / 64gb | 12:00:00 | CPU: trajectory I/O, CV pass, KDE |

Note that `extend.sl` also carries a hardcoded `#SBATCH --exclude=ihccs418,ihccs427` line annotated "bad L40S GPUs (remove when fixed)" — a useful template for how to persistently avoid known-bad hardware independent of the runtime probe.
Sources: [extend.sl](multitemp_aamd/slurm/extend.sl#L1-L13), [submit.sbatch](conformation_pool_generation/submit.sbatch#L1-L9), [amino.sl](learning_thermodynamics/amino/amino.sl#L1-L18)

## Template Instantiation: How Job Scripts Are Generated

IDPAnneal does not ask you to hand-edit SBATCH files per trajectory. Instead, `multitemp_aamd/setup.sh` treats the scripts in `slurm/` as templates with `__UPPERCASE__` placeholder slots and `sed`-substitutes them per cell. When it enumerates cluster centers (`cc_*.pdb`) and temperatures from the run config, it writes one filled `production.sl`, `restart.sl`, and `extend.sl` into each `rep_<i>/T_<temp>/` directory, substituting the temperature, production/equilibration lengths, walltimes, micromamba binary path, engine-selected OpenMM env and Python scripts, the engine name, the OpenMM source directory, and `__SHAREDDIR__` (so jobs can source the GPU probe by absolute path). The engine selection is itself config-driven: `engine: stock` maps to `tools/omm-env` with `run_production.py`, while `engine: cupotential` maps to `tools/cupotential-env` with the `*_cupotential.py` variants.
Sources: [setup.sh](multitemp_aamd/setup.sh#L91-L107), [setup.sh](multitemp_aamd/setup.sh#L65-L75)

The same generation pass handles the CPU prep tier: after staging per-center directories, setup.sh computes `NMAX = n_centers − 1` and renders `prep_array.sl` with every path and force-field/water/salt/box parameter baked in, so the array job needs zero arguments at submit time. Walltimes also come from config (`walltime`, `extend_walltime`, defaulting to `23:59:59`), keeping queue policy in YAML rather than scattered across scripts.
Sources: [setup.sh](multitemp_aamd/setup.sh#L109-L116), [setup.sh](multitemp_aamd/setup.sh#L56-L63)

Before generation, the placeholder-vs-filled contrast looks like this:

| Concern | Template (`slurm/production.sl`) | Filled output (`rep_0/T_320/production.sl`) |
|---|---|---|
| Walltime | `#SBATCH --time=__WALLTIME__` | `#SBATCH --time=23:59:59` |
| Temperature | `TEMP=__TEMP__` | `TEMP=320` |
| Production length | `PROD=__PROD__` | `PROD=200` |
| Environment | `MM=__MM__; OMMENV=__OMMENV__` | absolute paths to `MAMBA_BIN` and `tools/omm-env` |
| Engine scripts | `__PROD_SCRIPT__` / `__EQUIL_SCRIPT__` | `run_production.py` / `run_equilibrate.py` |
| Shared probe | `. __SHAREDDIR__/gpu_probe.sh` | `. /path/to/IDPAnneal/shared/gpu_probe.sh` |

Sources: [production.sl](multitemp_aamd/slurm/production.sl#L21-L49), [setup.sh](multitemp_aamd/setup.sh#L99-L101)

## In-Job Resilience Patterns

Every GPU job script embeds the same three defensive patterns, applied before any expensive work begins. The first is a **per-job micromamba cache lockfile**: each script exports `XDG_CACHE_HOME="${TMPDIR:-/tmp}/mamba_cache_${SLURM_JOB_ID:-$$}"`, creates it, and registers a trap to remove it on exit. This exists because micromamba's default cache lives on shared storage, and dozens of simultaneous array/parallel jobs contend for its lockfile.
Sources: [production.sl](multitemp_aamd/slurm/production.sl#L15-L19), [submit.sbatch](conformation_pool_generation/submit.sbatch#L16-L18)

> [!TIP]
> The `${SLURM_JOB_ID:-$$}` fallback matters when you run the same script by hand for debugging: it degrades to the shell PID, so a manual run still gets an isolated cache and the trap still cleans up. Never share `XDG_CACHE_HOME` across concurrent jobs — the lockfile contention it prevents manifests as mysterious multi-minute hangs at environment activation.

The second pattern is the **GPU probe gate**. Immediately after printing `nvidia-smi`, each GPU job sources `shared/gpu_probe.sh` and calls `gpu_probe_or_exit` before hours of simulation or training. This guards against two failure modes with opposite symptoms: a *broken* GPU (fails every job within seconds while SLURM keeps allocating the node) and *no* GPU visible at all (which would silently fall back to CPU and run far slower than intended). On failure the probe names the node, writes `.bad_node` in the job directory — but only when `${SLURM_JOB_ID}` is set, because a manual run cannot distinguish a broken GPU from no GPU allocated, and a false entry would make the launcher avoid a healthy node — and exits with code 90 so callers can tell a node problem from a job problem.
Sources: [gpu_probe.sh](shared/gpu_probe.sh#L1-L15), [gpu_probe.sh](shared/gpu_probe.sh#L44-L57), [production.sl](multitemp_aamd/slurm/production.sl#L25-L29)

The third pattern is the **NaN auto-restart loop** wrapping production. The job runs `run_production.py` with `-restart_type checkpoint` inside a bounded `while` loop (MAX_RETRIES=10), teeing stderr to a per-attempt error file. If `simulation.finished` does not exist and stderr matches a deliberately broadened `NAN_RE` regex (`is nan`, `is inf`, `energy is (nan|inf)`, particle coordinate/position NaN, `unstable`), the loop increments a `nan_streak`, exports `MD_REASSIGN_VEL=1` to resample velocities on the next attempt, and — after two consecutive NaNs — rolls `state_latest.chk` back one checkpoint from `state_backup.chk`. Non-NaN failures exit immediately with the child's code, because retrying a config error cannot help. This hardening targets high-temperature cells that blow up numerically.
Sources: [production.sl](multitemp_aamd/slurm/production.sl#L74-L93), [extend.sl](multitemp_aamd/slurm/extend.sl#L77-L97)

Two smaller guards complete the picture. An **engine lock file** (`.engine` in the cell directory) records which engine started the cell and refuses to proceed if a later submission uses the other, since cuPotential and stock checkpoints are not interchangeable. And **cuPotential preflight** checks `import nv_openmm_plugin` *inside* the job but deliberately does *not* write `.bad_node` on failure — a missing plugin is a config problem, not evidence the node is broken.
Sources: [production.sl](multitemp_aamd/slurm/production.sl#L33-L47), [restart.sl](multitemp_aamd/slurm/restart.sl#L23-L37)

| Guard | Trigger | Action | Distinguishes node vs job problems? |
|---|---|---|---|
| GPU probe | CUDA context fails to build | Write `.bad_node` (SLURM only), exit 90 | Yes — exit 90 + `.bad_node` = node; other errors = job |
| cuPotential preflight | plugin import fails | Error message, exit 1, no `.bad_node` | Yes — explicitly a config problem |
| Engine lock | `.engine` mismatch | Refuse with message, exit 1 | Job/config problem |
| NaN retry | stderr matches `NAN_RE` | Resample velocities, rollback after 2, ≤10 attempts | Numerical instability, not infrastructure |

## The Framework-Resolution Problem: SBATCH Scripts as Re-Entry Points

SBATCH scripts execute from SLURM's spool directory, not your checkout, so `$BASH_SOURCE`-based relative resolution is useless inside them. The repository solves this with a layered fallback: `submit.sbatch` first trusts `IDPANNEAL_ROOT` from the environment (exported by `run_pool.sh --submit`), then probes `$SLURM_SUBMIT_DIR` for the framework or module directory, and only then gives up with instructions to export the variable manually. The higher-level wrappers — `generation.sl`, `tm.sl`, `reference.sl`, `submit.sbatch` — are thin SBATCH shells that re-invoke the module's bash wrapper inline, passing the original `"$@"` (run.yaml, `--run-id`, seeds, etc.) straight through. This keeps resource declarations in the SBATCH file and all logic in one place (the wrapper), with `: "${IDPANNEAL_ROOT:?...}"` failing fast with an actionable message when the export is missing.
Sources: [submit.sbatch](conformation_pool_generation/submit.sbatch#L22-L33), [generation.sl](generation_and_backmapping/generation.sl#L11-L32), [tm.sl](learning_thermodynamics/tm/tm.sl#L11-L31), [reference.sl](generation_and_backmapping/reference.sl#L11-L23)

## Idempotent Campaign Orchestration

The largest SLURM workload in IDPAnneal is module 3: `n_centers × n_temperatures` independent GPU trajectories. Rather than a single giant array job, the framework submits one job per cell and relies on `launch_campaign.sh` as an *idempotent convergence loop* — you re-run it repeatedly (e.g., from cron or after every preemption storm), and each run submits only the cells that are neither finished nor in the queue. Its decision logic per cell is marker-and-queue-driven:

```mermaid
flowchart TD
    START["for each rep_i / T_temp cell"] --> CHK_PREP{"system.gro + system.top<br/>present in rep dir?"}
    CHK_PREP -->|"no"| SKIP_PREP["skip: run prep_array.sl first"]
    CHK_PREP -->|"yes"| MODE{"--extend mode?"}
    MODE -->|"yes + no simulation.finished"| BLOCK["skip: extend only completed runs"]
    MODE -->|"no / base"| FIN{"simulation.finished<br/>marker present?"}
    FIN -->|"yes"| DONE["skip: finished"]
    FIN -->|"no"| QUEUE{"job name in squeue?"}
    QUEUE -->|"yes"| RUN["skip: running/queued"]
    QUEUE -->|"no"| BUDGET{"resubmit count >= max<br/>(default 20)?"}
    BUDGET -->|"yes"| INVEST["skip + warn: investigate dir"]
    BUDGET -->|"no"| BADF{".bad_node present?"}
    BADF -->|"yes"| SUB_BAD["sbatch --exclude=bad_nodes<br/>clear .bad_node, count unchanged"]
    BADF -->|"no"| SUB["sbatch, increment .resubmit_count"]
    SUB_BAD --> NEXT
    SUB --> NEXT["next cell"]
    DONE --> NEXT
    RUN --> NEXT
```

The mechanism works because every state signal is a *file* in the cell directory, not queue state: `simulation.finished` (or `extension_<N>.finished` in extend mode) declares completion, `squeue -u "$USER" -h -o '%j'` is snapshotted once and matched against deterministic job names (`aamd_<system>_<i>_<T>`), and `.resubmit_count` bounds how many times a genuinely failing trajectory is retried before being flagged for human investigation. The launcher prints a closing summary (`finished=… running=… submitted=… blocked=…`) and announces `=== CAMPAIGN COMPLETE ===` only when every cell has its marker and nothing is in flight. `--dry-run` prints what it would do without submitting.
Sources: [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L1-L21), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L99-L157)

> [!TIP]
> The resubmit guard has a subtle fairness rule: a probe failure does *not* consume retry budget. The job never ran — it only discovered a bad node — so charging it to `.resubmit_count` would retire a trajectory that has not actually failed once. The launcher instead clears the `.bad_node` flag after resubmitting with `--exclude` in effect and leaves the count unchanged.

## Bad-Node Protocol: Campaign-Wide GPU Exclusion

The `.bad_node` files written by the GPU probe feed directly back into submission. `launch_campaign.sh` collects every `.bad_node` anywhere under the campaign's `multitemp_aamd/` tree, deduplicates the node names, and assembles a single `--exclude=node1,node2` flag applied to all subsequent `sbatch` calls — the exclusion is deliberately *campaign-wide*, because a GPU that cannot create a context is broken for every trajectory, not just the one that found it. The files persist until removed, and the launcher documents the recovery procedure in its own comments: once the node is fixed, `find "$BASE" -name .bad_node -delete` returns the node to rotation.
Sources: [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L62-L96), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L141-L152)

Why not `scontrol` per-job exclusion instead? The probe script explains the constraint directly: SLURM refuses `ExcNodeList` updates once a job is running, so the only workable division of labor is probe-writes-marker-inside-the-job, launcher-excludes-on-next-submission. Combined with `--requeue` on the scavenger scripts, the system's stated philosophy is that SLURM's auto-requeue handles *routine* preemption, while the launcher is the safety net for runs that *fully* die (crash, requeue disabled, walltime without requeue).
Sources: [gpu_probe.sh](shared/gpu_probe.sh#L46-L52), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L17-L21)

## Monitoring a Campaign

`campaign_status.py` is the read-only counterpart to the launcher: it submits nothing and reports, per run, a rep × temperature table of trajectory length (ns) and stage. Stage is read from the marker chain — `simulation.finished` for the base target, then every `extension_<N>.finished` present, forming a discoverable chain such as 200 → 500 → 750 ns. Length is measured from NetCDF frame counts (preferring `traj_joined.nc` plus any newer segments, else summing segments, excluding the equilibration segment `traj0`), multiplied by `--ns-per-frame` (default 0.05). It also joins `squeue -u <user> -h -o '%T %j'` against the `ext_<system>_<i>_<T>` job-name pattern to count RUNNING/PENDING cells, and surfaces per-cell `.bad_node` flags.
Sources: [campaign_status.py](multitemp_aamd/campaign_status.py#L1-L26), [campaign_status.py](multitemp_aamd/campaign_status.py#L74-L118)

| Observation channel | Signal | Producer | Consumer |
|---|---|---|---|
| Completion | `simulation.finished`, `extension_<N>.finished` | production/extend scripts | launcher skip, status stage chain |
| Retry budget | `.resubmit_count`, `.extend_count_<N>` | launcher on submit | launcher max-resubmit guard |
| Bad hardware | `.bad_node` (hostname inside) | GPU probe under SLURM | launcher `--exclude` |
| Engine identity | `.engine` (stock / cupotential) | job scripts on first run | engine-mismatch refusal |
| Progress | `traj<N>.nc` frame counts | OpenMM scripts | `campaign_status.py` ns table |

## Adapting the Deployment to Your Cluster

Three touchpoints absorb essentially all site-specific variation. First, `shared/paths.sh` is the only file you must create: set `RUNS` to large/fast storage and `TMPDIR` away from a small node-local `/tmp`; everything else has working defaults. Second, partition/QoS/GRES lines in the SBATCH templates (and their `__`-slot analogs in `setup.sh`) encode this repository's home cluster — `beacon`/`scavenger`, `nvidia_l40s` — and are the lines to edit for your scheduler's tiers and GPU models. Third, walltimes flow from `config/sim.yaml` (`walltime`, `extend_walltime`) through the template fill, so per-run queue policy is configuration, not code edits. Because every stage snapshots the config it read beside its outputs (`sim.used.yaml`, `run.used.yaml`), the job scripts that actually ran remain auditable after the fact.
Sources: [paths.sh.template](shared/paths.sh.template#L13-L28), [setup.sh](multitemp_aamd/setup.sh#L52-L62), [setup.sh](multitemp_aamd/setup.sh#L100-L105)

For the run-directory contract that all of this sits on top of — and the collision/staleness policy governing what `--force` may replace — see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow). The `ensure_config`/`record_config` mechanics and per-module default files are detailed in [Configuration Reference](18-configuration-reference) and [Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots); environment construction that `paths.sh` points at is covered in [Installation and Module Environments](3-installation-and-module-environments). To understand what production.sl is actually orchestrating on the compute side, continue to [MD Campaign Orchestration](10-md-campaign-orchestration), [IDP Force Fields and Water Models](11-idp-force-fields-and-water-models), and [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines).
