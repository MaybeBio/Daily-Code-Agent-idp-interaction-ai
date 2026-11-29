

NanoPulldown runs its screening pipeline on two SLURM clusters beyond the single-machine default: the **IFB Core Cluster** (France Bioinformatique) and **CAIUS** (Université de Strasbourg mésocentre). Each cluster is described by a *Snakemake profile* — a directory under `profiles/` whose `config.yaml` is consumed by `snakemake --profile profiles/<cluster>` and translates Snakemake's job graph into SLURM submissions. The profiles only govern *submission mechanics* (executor, partitions, job caps, per-rule SLURM resources); the *science settings and fold-job sizing* live in the machine configs (`config.ifb.yaml.example`, `config.caius.yaml.example`), which `setup.sh` installs as `config.local.yaml`. This page covers both profiles, the launch/supervision scripts, and the `hpc:` configuration block that plans fold chunks.

Sources: [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L1-L13), [profiles/caius/config.yaml](profiles/caius/config.yaml#L1-L11), [config.ifb.yaml.example](config.ifb.yaml.example#L1-L5), [README.md](README.md#L145-L152)

## Two Layers: Profile vs Machine Config

A common mistake is to treat the profile as "the cluster's settings" — in this repository the configuration is deliberately split across three files with a fixed merge order. The Snakefile deep-merges repo-wide defaults (`config.yaml`), then the gitignored machine file (`config.local.yaml`, generated from the cluster example), then the per-run overlay (`config_<run>.yaml`, selected by `NANOPULLDOWN_RUN_CONFIG`, which merges **last** and wins). The profile is *not* part of this merge: it is handed straight to Snakemake's `--profile` and controls only how jobs become `sbatch` calls.

```mermaid
flowchart TD
    A["config.yaml<br/>repo defaults: science + scheduling"] --> D["Deep merge<br/>Snakefile load_config()"]
    B["config.local.yaml<br/>machine config, from<br/>config.ifb / caius.yaml.example"] --> D
    C["config_&lt;run&gt;.yaml<br/>run overlay — merges LAST, wins"] --> D
    D --> E["Rules, dirs, params"]
    D -->|"hpc: block → fold_resources()"| F["Fold chunk jobs:<br/>GPU model, memory, walltime"]
    G["profiles/&lt;cluster&gt;/config.yaml<br/>--profile: SLURM submission only"] -->|"executor, jobs,<br/>default-resources, set-resources"| F
    G --> H["CPU jobs on the<br/>cluster's CPU partition"]
```

The split exists because of a Snakemake constraint: fold jobs have wildcard rule names (`run_esmfold2_chunk_NNN`) that are only known at parse time, so they **cannot** be listed under the profile's `set-resources` — their partition, GPU model, memory and walltime must therefore be computed by the Snakefile's `fold_resources()` from the `hpc:` block instead. Everything CPU-sized *is* statically known, so it lives in `set-resources` in the profile.

> [!TIP]
> Run overlays merge *after* `config.local.yaml`, so a value like `esmfold2.max_tokens: 1200` in `config_<run>.yaml` silently overrides the cluster limit. When a run needs a cluster-specific value (e.g. its own `dirs:`), put it in the overlay itself rather than relying on the machine file.

Sources: [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L8-L13), [config.ifb.yaml.example](config.ifb.yaml.example#L1-L4), [config.caius.yaml.example](config.caius.yaml.example#L1-L6), [README.md](README.md#L201-L203)

## Cluster Landscape: IFB vs CAIUS

Both clusters run the same ensemble science settings (5 independent folds per pair, 1 sample each, `lm_dropout: 0.3`, 20 loops / 200 steps — about 9× the Mac's per-pair compute); what differs is the cluster machinery. The table consolidates every dimension that a profile or machine config encodes:

| Aspect | IFB Core Cluster | CAIUS (Strasbourg) |
| --- | --- | --- |
| SLURM account | `npf_abinitio` | `ibmp` |
| Partitions | `fast` (CPU), `gpu` (GPU) | `public` (CPU), `publicgpu` (GPU, 24 h max, no preemption on H200 nodes) |
| GPU request style | `--gpus=h200:1` (plugin maps `gpu:` resource) | **untyped gres**: `--gres=gpu:1` + `--constraint=gpuh200` |
| Controller env | shared `abcfold-npf-pipeline` env (snakemake 9, SLURM plugin 2.7.1) + system conda | micromamba env `nanopulldown` from [envs/controller.yaml](envs/controller.yaml) |
| Compute-node internet | yes | **no** — installs and web-calling rules run on the login node |
| Fold chunking | `pairs_per_load: 20`, `max_tokens: 2000` (L40S ≤ 1200 tokens, H200 beyond) | `pairs_per_load: 30`, `max_tokens: 2880`, chunks cut at 1380 min vs 1440 min cap |
| Storage constraint | 500k **inode** cap on the project (fails every write when full) | 500 GiB home on BeeGFS, no file limit |
| Filesystem lag handling | `latency-wait: 90` (CephFS) | `latency-wait: 60` (BeeGFS) |
| Containers | Apptainer (no docker daemon) | Apptainer 1.3.1 via `module load`; sandbox builds on nodes lacking libfuse3 |

Sources: [README.md](README.md#L154-L168), [README.md](README.md#L219-L225), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L14-L22), [profiles/caius/config.yaml](profiles/caius/config.yaml#L1-L11), [config.ifb.yaml.example](config.ifb.yaml.example#L23-L26), [config.caius.yaml.example](config.caius.yaml.example#L33-L47)

## profiles/ifb — Capped GPU Sharing

The IFB profile submits with `executor: slurm`, prebuilt conda envs (`software-deployment-method: conda`), and `jobs: 100` as the queue-wide ceiling. Its central scheduling decision is the global resource cap `gpu=25`: fold chunks and the short `minimize_cif` jobs both claim Snakemake's `gpu` resource (which the SLURM plugin maps to `--gpus`), so the cap throttles *all* GPU work at once. The cap must stay **above** the number of queued fold chunks — with 12 chunks queued, minimize jobs were blocked behind all 12 of one run's H200 chunks. `docker_heavy` is deliberately left uncapped: on the Mac it keeps PLIP/minimize off the GPU's memory, but on IFB each SLURM job has its own GPU.

```mermaid
flowchart TD
    A["run_esmfold2_chunk_NNN<br/>pairs_per_load pairs per GPU job"] --> B["chunk's largest pair (tokens)"]
    B --> C{"hpc.gpu_classes<br/>max_tokens threshold"}
    C -->|"within threshold"| D["L40S — 48 GB<br/>mem 128000, 8 cpus"]
    C -->|"beyond (0 = unbounded)"| E["H200 — 141 GB<br/>mem 200000, 8 cpus"]
    D --> F["walltime from fold_time_fit<br/>× fold_runtime_safety<br/>+ fold_load_minutes"]
    E --> F
    F --> G{"est. minutes > fold_chunk_minutes?"}
    G -->|"yes"| H["cut the chunk smaller<br/>(CAIUS: 1380 vs 1440 cap)"]
    G -->|"no"| I["submit as planned"]
```

Per-rule sizing: `annotate_domains_batch` gets `runtime: 720` because IFB compute nodes have internet and the throttled InterPro/ScanProsite web calls run there; `minimize_cif` is pinned to `partition: gpu` with `gpu_model: "l40s"` — leaving H200s to the fold jobs — with `--exclude=gpu-node-7,gpu-node-9` (OpenMM's CUDA fails there: PTX newer than the driver, so the machine config sets `platform_preference: [OpenCL]`). Memory-heavy reporting rules (`collect_results_table`, `fig_metric_violins_interactive`: 16 GB) and `run_plip` (8 GB) are bumped from the 4 GB default. Notably, IFB has **no `group-components`**: the Snakefile's `group:` rules still bundle one pair's PLIP runs into one job, but a group job asks for the *sum* of its members (10 pairs × 5 PLIP ≈ 400 GB / 50 CPUs), which is risky on `fast`.

Sources: [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L14-L31), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L39-L73), [config.ifb.yaml.example](config.ifb.yaml.example#L28-L30), [README.md](README.md#L170-L173)

## profiles/caius — High-Throughput Job Packing

CAIUS is the throughput-tuned profile: `jobs: 400` across a `public` CPU partition, with fold jobs on `publicgpu` (8 H200 nodes hpc-n977–981, 64 cores / 2.3 TB each). Two decisions stand out.

**GPU slots via a custom resource.** CAIUS's `sbatch` rejects `--gpus`, so `minimize_cif` claims `gpu: 0` plus `gres: "gpu:1"` and a broad `constraint` list (`gpua100|gpuh100|gpul40s|...`) — which makes a global `gpu=` cap impossible (the plugin emits `--gpus` for any `gpu > 0`). Instead the profile invents the custom resource `minslot`, capped at 120: waiting `minimize_cif` jobs count against `jobs:`, and without a cap they once took all 400 slots, starving the CPU-side PLIP work down to ~1 concurrent job. The 120 = the realistically obtainable GPUs (~80–100) plus a short queue; the other ~280 slots serve PLIP/post/report steps.

> [!TIP]
> The same logical resource ("one GPU") needs *different Snakemake syntax per site*: `gpu: 1` on IFB vs `gpu: 0` + `gres` on CAIUS. When porting a profile, check whether your SLURM's accounting plugin supports `select/cons_tres` — the profile comments record that CAIUS's does not.

**SLURM job packing.** Seconds-long per-pair steps produced ~6,000 SLURM jobs for 625 pairs, so the profile sets `group-components` — per the Snakefile, each pack puts N of a group's connected components into **one** sbatch run by a sub-snakemake, asking for the sum of members' cpus/memory and the longest member's runtime. The packs are sized to exactly one node: `public` uses `CR_SOCKET_MEMORY` so any job gets a whole socket, and the common node is 24 cores / 94 GB — hence `annot=22`, `protein_fig=22`, `pair_post=22` (22 cpus, 88 GB) and `pair_plip=4` (20 PLIP containers at once, 80 GB peak). Measured MaxRSS across 58,801 steps: p99 1.6 GB.

Two more CAIUS-specific hardenings: `scheduler: greedy` (the default ILP scheduler writes its MPS file to `/tmp`, and hpc-login1's root fs filled up — the controller died on ENOSPC and cancelled 40 jobs), and `default-resources: tmpdir: '/tmp'` so *jobs* get node-local scratch while the controller's own `TMPDIR` is redirected to `$HOME/tmp/controller` by `run.sh`.

Sources: [profiles/caius/config.yaml](profiles/caius/config.yaml#L12-L46), [profiles/caius/config.yaml](profiles/caius/config.yaml#L48-L86), [Snakefile](Snakefile#L295-L300), [scripts/caius/run.sh](scripts/caius/run.sh#L19-L25)

## The hpc Block: Fold Chunk Planning

Fold chunks cannot be sized in the profile, so the machine configs carry an `hpc:` block read by the Snakefile's `fold_resources()`. On IFB, GPU class selection comes from `hpc.gpu_classes` — an entry `{gpu_model: l40s, max_tokens: 2000, mem_mb: 128000, cpus: 8}` and `{gpu_model: h200, max_tokens: 0, ...}` — picked by the chunk's largest pair, with the README documenting the working split: L40S up to 1200 tokens, H200 beyond. Walltime is estimated from a power-law fit; CAIUS ships a refit of measured IFB timings (~n³ on the CUDA kernels: `fold_time_fit: {coef_s: 20.4, exponent: 2.98}`), applied with `fold_runtime_safety: 1.3` (IFB keeps the more conservative 3.0) plus `fold_load_minutes: 30` for cold model loads.

The fit's real job is **chunking against partition walltime limits**. Since `publicgpu` caps jobs at 24 h, CAIUS sets `fold_runtime_max: 1440` and `fold_chunk_minutes: 1380` — the Snakefile cuts chunks whenever the estimated walltime approaches the ceiling (a 2400-token pair ≈ 3.4 h, 2880 tokens ≈ 5.8 h per pair on an H200). The profile adds `retries: 1` on both clusters: a timed-out fold chunk resumes and skips pairs it already folded, so a retry costs no redone work.

Sources: [config.caius.yaml.example](config.caius.yaml.example#L33-L47), [config.ifb.yaml.example](config.ifb.yaml.example#L11-L26), [profiles/caius/config.yaml](profiles/caius/config.yaml#L34-L35), [README.md](README.md#L170-L173), [README.md](README.md#L224)

## Launching and Supervising Runs

IFB launches directly from the login node inside tmux — the controller is the pre-existing shared env, with the system conda appended to `PATH` (the controller env has none):

```bash
export PATH=/shared/projects/npf_abinitio/conda/envs/abcfold-npf-pipeline/bin:$PATH:/shared/software/miniconda_deployment/bin
export CONDA_CHANNEL_PRIORITY=strict
NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml snakemake --profile profiles/ifb
```

CAIUS goes through `scripts/caius/run.sh`, which solves the offline-compute-node problem in two phases. First it runs the pipeline's **only web-calling targets locally on the login node**: the annotation cache outputs (`domains.done`, `cdd_sites.parquet`, the ELM index, DeepCoil weights, the IDR reference) plus `colabfold_msa` when ColabFold runs in server MSA mode — computed dynamically from the merged config so the target list follows whatever the run enables. It deliberately forwards any `--rerun-triggers` flags to this local pass, because a mismatched trigger setting once cascaded 1,750 downstream reruns. Only then does it hand off to `snakemake --profile profiles/caius`.

```mermaid
flowchart TD
    A["tmux on hpc-login<br/>TMUX_TMPDIR=~/.tmux-sock"] --> B["scripts/caius/run.sh"]
    B --> C["Phase 1 — web rules locally:<br/>annotation caches, ELM, DeepCoil,<br/>IDR reference, server-mode MSA"]
    C --> D["Phase 2 — snakemake --profile profiles/caius"]
    D --> E["CPU jobs → public (packed groups)<br/>GPU jobs → publicgpu, gres=gpu:1"]
    F["supervise.sh<br/>own tmux session"] -->|"controller dead?"| G["snakemake --unlock,<br/>dry-run: jobs left?"]
    G -->|"0"| H["FINISHED"]
    G -->|"> 0 and progressing"| I["relaunch run.sh<br/>--rerun-triggers mtime"]
    G -->|"no progress twice,<br/>or 4 relaunches"| J["STOPPED — STATUS file"]
    I --> F
```

For multi-day unattended screens, `scripts/caius/supervise.sh` polls (every 300 s) whether the run's tmux session is alive; when the controller exits it unlocks stale locks, dry-runs to count remaining jobs, and relaunches with `--rerun-triggers mtime` — required because a new controller re-plans fold chunks and default triggers would rerun finished chunks and everything downstream (750 jobs in one recorded incident). It gives up after `MAX_RELAUNCH=4` or two consecutive relaunches with no progress, and continuously writes a `STATUS` file (folded-pair count, PLIP reports, error counts, `squeue` summary). For validation without committing a full screen, IFB also ships `scripts/ifb/test_pipeline.sh`: an end-to-end **one-pair** test of every stage inside a *single* GPU SLURM job, with Snakemake running locally in the job and conda envs built into node-local scratch (`--conda-prefix`) so nothing touches the inode-capped project.

Sources: [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L4-L7), [scripts/caius/run.sh](scripts/caius/run.sh#L1-L62), [scripts/caius/supervise.sh](scripts/caius/supervise.sh#L1-L30), [scripts/caius/supervise.sh](scripts/caius/supervise.sh#L59-L102), [scripts/ifb/test_pipeline.sh](scripts/ifb/test_pipeline.sh#L1-L24), [README.md](README.md#L237-L241)

## One-Time Provisioning

Both clusters provision identically in spirit — Apptainer images (`plip.sif`, `aiupred.sif`), the shared rule conda envs (`snakemake --use-conda --conda-create-envs-only` from the same `envs/*.yaml` as the Mac), and the ESMFold2-Fast weights plus `ccd.pkl` into `$HF_HOME` so GPU jobs run offline — but the *where* differs, and the scripts encode each site's failure modes.

| Step | `scripts/caius/setup.sh` | `scripts/ifb/setup.sh` |
| --- | --- | --- |
| Where | login node, `nice -n 19` (compute nodes offline) | **as an sbatch job** (heavy conda solves; not the shared login node) |
| Steps | `micromamba controller config images envs weights` | `images envs weights` |
| Machine config | writes `config.local.yaml` from `config.caius.yaml.example` with `<HOME>` → `$HOME` | copy `config.ifb.yaml.example` manually |
| Image format | pull `.sif` **then rebuild as sandbox dir** — some nodes lack libfuse3 to mount squashfs | plain `apptainer pull` under a `.partial` temp name |
| Guard rails | all caches under `$HOME` (login `/tmp` < 1 GB free) | refuses to build envs below `MIN_FREE_INODES=170000` free (envs ≈ 146k files of the 500k cap); conda package cache forced to node-local scratch |

Both scripts leave a machine-config stub that still needs the human part: carrying over the Mac's `annotate:` block (the InterProScan contact email — EBI rejects requests without one) from `config.local.yaml.example`. On CAIUS, provisioning also includes ColabFold's database caveat: the ~1 TB GPU-padded MMseqs2 databases fit IFB's project storage but **not** CAIUS's 500 GiB home, so `colabfold.msa.mode: local` there needs project/scratch space — or small runs use `mode: server` from the login node via `run.sh`.

Sources: [scripts/caius/setup.sh](scripts/caius/setup.sh#L1-L35), [scripts/caius/setup.sh](scripts/caius/setup.sh#L53-L95), [scripts/ifb/setup.sh](scripts/ifb/setup.sh#L1-L33), [scripts/ifb/setup.sh](scripts/ifb/setup.sh#L60-L84), [config.local.yaml.example](config.local.yaml.example#L5-L12), [config.caius.yaml.example](config.caius.yaml.example#L57-L72)

## Where to Go Next

The profiles are the operational half of a two-layer resource model; the scheduling resources they enforce (`gpu`, `docker_heavy`, `minslot`) and their single-machine counterparts are dissected in [GPU Resource Guarding](24-gpu-resource-guarding). Every non-`hpc:` key referenced here (`esmfold2.*`, `colabfold.msa.*`, `minimize.platform_preference`) is catalogued in [Configuration Reference](22-configuration-reference). The fold jobs these profiles dispatch are specified in [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine) and [ColabFold Alternative Engine](8-colabfold-alternative-engine); the general detachment discipline (tmux, keep-going flags, resume semantics) shared with the Mac workflow is covered in [Launching Long Runs Safely](4-launching-long-runs-safely).
