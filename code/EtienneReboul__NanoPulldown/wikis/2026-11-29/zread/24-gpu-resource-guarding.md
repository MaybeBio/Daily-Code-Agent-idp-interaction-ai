

NanoPulldown folds protein pairs with GPU-bound engines (ESMFold2-Fast on Apple Silicon Metal or CUDA, ColabFold on CUDA) and re-energizes structures with OpenMM on cluster GPUs — all scheduled by a single Snakemake workflow. Nothing in the hardware prevents two 25 GB model loads from colliding in one machine's memory, and nothing in SLURM by itself stops a fleet of short minimization jobs from starving the CPU-side contact analysis (or vice versa). This page documents the three-layer guarding system the pipeline builds instead: rule-level resource claims, scheduler caps, and SLURM submission mapping. It is written for developers modifying rules, tuning profiles, or porting the pipeline to a new cluster.

Sources: [Snakefile](Snakefile#L990-L1007), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L23-L30)

## The Physics Being Guarded Against

The guards exist because of three measured failure modes. First, the ESMFold2-Fast checkpoint loads ~25 GB into memory — on the reference Mac that is Apple Silicon's *unified* memory shared with everything else, and "nothing else guards against multiple concurrent loads (this OOM-crashed the Mac once already)" per the `run_esmfold2` rule. Second, ESMFold2 memory grows **~quadratically with token count**, so an over-limit fold does not fail gracefully: it aborts the whole process on the Metal buffer cap. The pipeline therefore filters pairs at parse time — anything over the engine's `max_tokens` is dropped with a warning before a single job is submitted. Third, CUDA's allocator can hoard memory: at the H200 limit, a chunk's third pair hit OOM with 27 GiB *reserved but unallocated*, left over from the first two pairs, which is why the CUDA fold env sets `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`.

Sources: [Snakefile](Snakefile#L990-L1007), [Snakefile](Snakefile#L100-L129), [src/nanopulldown/core/fold_table.py](src/nanopulldown/core/fold_table.py#L53-L55), [Snakefile](Snakefile#L771-L781)

## Three Layers of Guarding

The system separates *what a job wants* (rule claims), *how much is allowed overall* (scheduler caps), and *how a claim becomes a SLURM submission* (`gpu_job_resources`). The same `gpu` claim flows through all three layers, taking a different concrete form per venue:

```mermaid
flowchart TB
    subgraph L1["Layer 1 — rule-level claims (Snakefile resources:)"]
        GPU["gpu<br/>FOLD_GPU_CLAIM = 1 locally,<br/>0 in gres mode"]
        DH["docker_heavy<br/>pool slot shared by model loads,<br/>OpenMM, PLIP, AIUPred containers"]
        MS["minslot<br/>CAIUS-only GPU queue slot"]
    end
    subgraph L2["Layer 2 — scheduler caps"]
        MAC["Local Mac: --resources gpu=1<br/>(mandatory launch flag)"]
        IFB["IFB profile: gpu=25"]
        CAIUS["CAIUS profile: minslot=120"]
    end
    subgraph L3["Layer 3 — SLURM submission (gpu_job_resources)"]
        GPUS["gpu_model → --gpus=&lt;model&gt;:1"]
        GRES["gres=gpu:1 + constraint feature"]
    end
    HW["Hardware: Mac unified memory · H200 fold nodes · L40s/A100/V100 minimize nodes"]
    GPU --> MAC
    GPU --> IFB
    MS --> CAIUS
    IFB --> GPUS
    CAIUS --> GRES
    MAC --> HW
    GPUS --> HW
    GRES --> HW
```

Sources: [Snakefile](Snakefile#L814-L856), [profiles/caius/config.yaml](profiles/caius/config.yaml#L14-L22), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L29-L30)

## Layer 1 — What Each Rule Claims

Two resource namespaces do the local work. The **`gpu` claim** marks true GPU consumers: every fold rule (`run_esmfold2`, `run_esmfold2_chunk_NNN`, `run_colabfold_chunk_NNN`) and a local-mode `colabfold_msa` GPU search claim `gpu=FOLD_GPU_CLAIM`. The **`docker_heavy` pool** (sized once by `config.yaml`'s `scheduling.docker_heavy_pool`) serializes heavyweight subprocesses: a model-loading fold rule claims the *entire* pool (`docker_heavy=DOCKER_HEAVY_POOL`) so no minimization or container run overlaps a model load; `minimize_cif`, `run_plip`, and the AIUPred-container annotation rules each claim only 1, so up to `docker_heavy_pool` of them run concurrently once the fold finishes. Note the deliberate CPU hygiene elsewhere: `annotate_disorder_batch` declares "CPU-only — no gpu= claim, the GPU stays free", DeepCoil's TensorFlow is pinned to CPU with `CUDA_VISIBLE_DEVICES=""`, and `slim_minipae` notes "PAE only: no GPU".

> [!TIP]
> The `gpu=1` claim on the Mac is **required, not a hint**: it only takes effect if the run is launched with `--resources gpu=1`. Snakemake caps declared resources only when you pass them on the command line — a launch without the flag re-enables exactly the concurrent-model-load OOM the claim exists to prevent.

| Rule | `gpu` claim | `docker_heavy` | Role in the guard |
|---|---|---|---|
| `run_esmfold2` / `*_chunk_NNN` | `FOLD_GPU_CLAIM` | whole pool | One model load at a time; blocks minimize/PLIP during it |
| `run_colabfold_chunk_NNN` | `FOLD_GPU_CLAIM` | whole pool | Same single-GPU-job guard as ESMFold2 chunks |
| `colabfold_msa` (local GPU mode) | `FOLD_GPU_CLAIM` | pool | MMseqs2-GPU search via `colabfold.msa.gpu: 1` |
| `colabfold_msa` (server mode) | none | — | Plain CPU job that needs internet |
| `minimize_cif` | none locally; profile-supplied on SLURM | 1 | Short OpenMM jobs, one slot each |
| `run_plip` | none | 1 | Containerized contact detection |
| `annotate_disorder_batch`, `annotate_elm`, `idr_compatibility`, `annotate_coils_batch` | none | 1 | AIUPred/DeepCoil containers, CPU-only |
| `slim_minipae` | none | none | PAE-only CPU work |

Sources: [Snakefile](Snakefile#L446-L455), [Snakefile](Snakefile#L510-L521), [Snakefile](Snakefile#L917-L931), [Snakefile](Snakefile#L965-L969), [Snakefile](Snakefile#L990-L1007), [Snakefile](Snakefile#L1032-L1037), [Snakefile](Snakefile#L1084-L1113), [Snakefile](Snakefile#L1155-L1162)

## Layer 2 — Scheduler Caps Across Three Venues

Each venue caps the `gpu` (and `minslot`) namespaces differently, and each cap encodes a recorded incident. On the **local Mac** there is no cap in the repo — you must pass `--resources gpu=1` (plus the `docker_heavy` pool you configured). On **IFB**, a global `resources: gpu=25` exists precisely because "queued-but-waiting fold jobs hold slots": at 12 queued chunks, every `minimize_cif` job sat blocked behind 12 of one run's 17 H200 chunks; 25 keeps the cap above the fold-chunk count so short jobs interleave. On **CAIUS** the cap is not `gpu` at all — SLURM 22.05 there rejects `--gpus`, so the profile claims `gpu=0` and uses `minslot=120` instead, sized to "the GPUs we can get (~80-100) + a short queue", because waiting `minimize_cif` jobs also count against `jobs: 400` and once took all 400 slots while CPU-side PLIP got ~1.

| Venue | GPU cap mechanism | Cap value | Rationale recorded in the profile |
|---|---|---|---|
| Local Mac | `--resources gpu=1` launch flag | 1 model load | Unified-memory OOM under concurrent loads |
| IFB | global `gpu` resource | 25 | Waiting fold chunks must not block `minimize_cif` |
| CAIUS | `minslot` resource (+ `jobs: 400`) | 120 | ≈ obtainable GPUs + short queue; protect PLIP slots |

Sources: [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L23-L30), [profiles/caius/config.yaml](profiles/caius/config.yaml#L14-L22), [profiles/caius/config.yaml](profiles/caius/config.yaml#L44-L46)

## Layer 3 — From Claim to SLURM Submission

On a cluster, `fold_resources()` translates a chunk into submission parameters. It first selects a **GPU class**: `hpc.gpu_classes` is an ordered list of `{max_tokens, gpu_model, mem_mb, cpus, partition, constraint}` dicts, and the class whose `max_tokens` covers the chunk's *largest* pair wins (fallback: the last, largest class). Chunk membership is built from token-sorted pairs for exactly this reason — homogeneous chunks keep small pairs off the few big GPUs. `gpu_job_resources()` then maps the class to plugin keys: `gpu_model` becomes `--gpus=<model>:1`, unless the class (or the `hpc.gpu_constraints` map) defines a SLURM feature `constraint` like `gpua100|gpuh200`, which replaces the model; in **gres mode** the claim inverts to `gres: gpu:1` with `gpu=0`, because the plugin emits `--gpus` for any `gpu > 0` and CAIUS's sbatch rejects it.

```mermaid
flowchart TD
    A["Chunk's pairs"] --> B["max pair_tokens over the chunk"]
    B --> C{"gpu_classes entry with<br/>max_tokens >= max?"}
    C -- "yes" --> D["first matching class"]
    C -- "no" --> E["last class (largest GPU)"]
    D --> F["gpu_job_resources(cls, minutes)"]
    E --> F
    G["fold_minutes = fold_load_minutes<br/>+ Σ per-pair fits × seed/sample scale<br/>× fold_runtime_safety"] --> F
    F --> H{"hpc.gpu_request"}
    H -- "gpus (default)" --> I["gpu_model → --gpus=&lt;model&gt;:1"]
    H -- "gres (CAIUS)" --> J["gpu=0 + gres=gpu:1"]
    I --> K["constraint override from<br/>hpc.gpu_constraints map"]
    J --> K
    K --> L["partition, mem_mb, cpus_per_task,<br/>runtime clamped to [fold_runtime_min, max],<br/>hpc.exclude_nodes → --exclude"]
```

Sources: [Snakefile](Snakefile#L814-L856), [Snakefile](Snakefile#L867-L878)

Two details make this robust in a distributed Snakemake run. Chunk rule names are generated at parse time, so the IFB profile cannot target them via `set-resources` — everything must flow through `fold_resources()` and the `hpc:` block. And because each remote job re-parses the Snakefile when it starts (by which time other chunks may have finished and renumbered the plan), the controller writes the chunk plan to `logs/folding/fold_chunks.json` and remote jobs read it back; dry runs never write it, so a parallel dry run cannot swap the plan under the controller's queued jobs. The chunking itself closes a chunk early when the running `fold_minutes()` estimate would exceed `hpc.fold_chunk_minutes` — essential under short partition walltimes like CAIUS's 24 h `publicgpu`.

> [!TIP]
> The time model behind walltime is a fitted power law per machine: `t(n) = base_s + coef_s × (n/600)^exponent`. The default is the Mac fit over 5,768 folds (exponent ≈ 2.16); CAIUS's H200 override uses ~n³ because CUDA kernels scale more steeply — ColabFold's fit is an unmeasured AF2-multimer guess with its own `runtime_safety: 3.0` and must be refit per machine.

Sources: [Snakefile](Snakefile#L784-L811), [Snakefile](Snakefile#L859-L903), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L9-L13), [profiles/caius/config.yaml](profiles/caius/config.yaml#L7-L8)

## Two Clusters, Two Philosophies

The profiles embody opposite answers to the same question — *who arbitrates GPU scarcity?* IFB lets the Snakemake scheduler arbitrate via the global `gpu=25` cap (the SLURM plugin maps the `gpu` resource to `--gpus`) and steers by model: `minimize_cif` asks for `gpu_model: "l40s"` explicitly "to leave the H200s to the fold jobs", on the `gpu` partition, with a 30 min runtime. CAIUS lets SLURM arbitrate (`jobs:` and partition limits; "No global gpu= cap") and steers by feature constraint and a custom `minslot` queue: minimizations claim `gres=gpu:1` on `publicgpu` with a broad accepted-feature list (`gpua100|gpuh100|gpul40s|gpua40|gpuh200|gpuv100|gpup100` — P100 was explicitly validated for OpenMM/OpenCL producing identical energies), each claiming `minslot: 1`. Both profiles hard-exclude broken nodes, for different reasons: CAIUS drops a V100 node whose dead GPU makes OpenMM *silently fall back to the CPU* (a correctness-of-performance trap — the job still finishes, ~22 min/sample instead of seconds); IFB excludes two nodes and uses OpenCL rather than CUDA because the cluster's driver rejects the installed PTX.

| Dimension | IFB | CAIUS |
|---|---|---|
| GPU request style | `gpu: 1` + `gpu_model: "l40s"` → `--gpus=l40s:1` | `gpu: 0` + `gres: "gpu:1"` + `constraint` features |
| Concurrency cap | `gpu=25` (global) | `minslot=120` + `jobs: 400` |
| Fold GPU targeting | implicit H200 (`hpc:` block) | `gpuh200` feature, droppable while big folds queue |
| Minimize partition / walltime | `gpu`, 30 min | `publicgpu`, 120 min (clash-heavy cases run on CPU) |
| Node exclusions | `--exclude=gpu-node-7,gpu-node-9` (PTX vs driver) | `--exclude=hpc-n862` (dead GPU → silent CPU fallback) |
| CPU job packing | none (`jobs:` throttles) | `group-components` packs seconds-long steps, one node per pack |

Sources: [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L29-L54), [profiles/caius/config.yaml](profiles/caius/config.yaml#L27-L72)

## Failure Modes and the Guards They Produced

Every cap and exclusion in this system traces to a dated incident recorded in a comment — the configs are effectively a war diary. The table maps each failure to its structural guard:

| Incident (as recorded) | Guard introduced |
|---|---|
| Mac OOM crash from concurrent ~25 GB model loads | `gpu=1` claim + mandatory `--resources gpu=1`; `docker_heavy` pool claim of model-load rules |
| Over-limit pair aborts the whole process (Metal buffer cap) | Parse-time `max_tokens` filter; pairs dropped with a warning before submission |
| H200 OOM: 27 GiB reserved-but-unallocated by pair 3 of a chunk | `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True` in the CUDA fold env |
| 12 waiting H200 fold chunks blocked every minimize job (IFB) | Global `gpu=25`, kept above fold-chunk count |
| Waiting minimize jobs consumed all 400 job slots; PLIP got ~1 (CAIUS) | `minslot=120` cap; each minimize claims `minslot: 1` |
| Dead GPU on a V100 node → OpenMM silently uses CPU | `slurm_extra: "--exclude=hpc-n862"` |
| CUDA PTX newer than driver (IFB minimize nodes) | OpenMM runs on OpenCL; nodes excluded anyway |
| Controller died on ENOSPC writing the ILP scheduler's MPS file to `/tmp` | `scheduler: greedy` on CAIUS |

Sources: [Snakefile](Snakefile#L100-L129), [Snakefile](Snakefile#L771-L781), [Snakefile](Snakefile#L990-L1007), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L23-L30), [profiles/caius/config.yaml](profiles/caius/config.yaml#L14-L22), [profiles/caius/config.yaml](profiles/caius/config.yaml#L39-L46), [profiles/caius/config.yaml](profiles/caius/config.yaml#L63-L72)

## Operating the Guards

When porting to a new cluster, work top-down through the layers: decide `hpc.gpu_request` first (does your scheduler accept `--gpus`?), author `gpu_classes` so the largest expected chunk lands on an adequate card, set the global cap above your fold-chunk count, and refit `fold_time_fit` from a first run before trusting the walltime estimates. Keep `pairs_per_load` chunks to ~1–2 h so downstream minimization and PLIP start promptly, and remember that a chunk reruns as a whole — already-folded and still-to-fold pairs are chunked separately so a rerun never relinks finished pairs and cascades into minimize/PLIP. Per-cluster `hpc:` blocks with measured values ship in `config.caius.yaml.example` and `config.ifb.yaml.example`, and the sizing arithmetic (tokens, memory, walltime) is detailed further in [Configuration Reference](22-configuration-reference). For how the guarded jobs fit into the wider execution strategy, continue with [HPC Cluster Profiles](25-hpc-cluster-profiles); the fold rules themselves are covered in [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine), [ColabFold Alternative Engine](8-colabfold-alternative-engine), and [Minimization and Interface Rescoring](9-minimization-and-interface-rescoring); launch discipline is in [Launching Long Runs Safely](4-launching-long-runs-safely).
