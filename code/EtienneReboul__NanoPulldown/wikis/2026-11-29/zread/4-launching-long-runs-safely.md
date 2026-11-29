

A NanoPulldown screen of thousands of bait×prey pairs folds for days, so the difference between a productive run and a dead one is decided in the launch command, not in the science. This page collects the launch protocol the pipeline was hardened against: the Snakemake resilience flags, detached launching on a Mac (`nohup` + `caffeinate`), tmux-based launching on SLURM clusters, an automatic supervisor with stall detection, and the profile-level guardrails that came out of real incidents. It complements [Quick Start](2-quick-start) (the short-run path) and [Cookiecutter Project Template](3-cookiecutter-project-template) (project scaffolding).

Sources: [README.md](README.md#L104-L116)

## The Resilience Flags

The long-run command is the quick-start command plus four safety layers. Each absorbs a specific failure mode of a multi-day run:

```bash
snakemake --use-conda --cores 4 --resources gpu=1 docker_heavy=2 \
  --keep-going --retries 2 --rerun-incomplete
```

| Flag | Failure it absorbs | Why it is cheap in this pipeline |
|---|---|---|
| `--resources gpu=1` | concurrent 25 GB ESMFold2 model loads → OOM | Required on **every** invocation: nothing else stops the scheduler dispatching several loads at once |
| `--keep-going` | ONE failed job (e.g. a PLIP container dying on a large pair) halts all scheduling; the run sits idle until someone notices | Only that pair's downstream steps are skipped; everything else continues |
| `--retries 2` | transient failures — docker, OpenCL, web services | A fold chunk skips the pairs it already folded, so a retry does not redo work |
| `--rerun-incomplete` | jobs a crash or kill left half-written | Snakemake re-runs only the incomplete jobs |

On the clusters the same trio is baked into the profiles (`keep-going: true`, `retries: 1`, `rerun-incomplete: true`), so cluster launches inherit it without typing it. `caffeinate -dimsu` is the Mac-only fifth layer: it keeps the machine awake for the whole run.

Sources: [README.md](README.md#L20-L26), [README.md](README.md#L93-L96), [README.md](README.md#L118-L127), [profiles/caius/config.yaml](profiles/caius/config.yaml#L34-L37), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L18-L21)

## Launching a Multi-Day Run on a Mac

The canonical launch is detached from the start — not a foreground shell you later try to keep alive. Note the deliberate isolation: `env -i` starts from a clean environment, then a fresh login shell activates the controller env *inside* the command.

```bash
nohup env -i HOME=$HOME USER=$USER TERM=xterm zsh -lic '
  cd ~/projects/NanoPulldown && conda activate nanopulldown &&
  NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml caffeinate -dimsu \
    snakemake --use-conda --cores 4 --resources gpu=1 docker_heavy=2 \
      --keep-going --retries 2 --rerun-incomplete' \
  > logs_<run>/snakemake_caffeinate.log 2>&1 &
```

**Do not** put the controller env on `PATH` by hand instead of `conda activate` in a clean shell. Its Python then stays ahead of the rule envs that `--use-conda` activates, and `run_esmfold2` dies at once with `No module named 'mlx'`. Once launched, verify within a few minutes that folding actually started:

```bash
grep "model loaded" logs_<run>/folding/run_esmfold2/*.log   # model in memory
grep "^\[fold_batch\]" logs_<run>/folding/run_esmfold2/<newest>.log  # per-pair progress
grep "Error in rule" logs_<run>/snakemake_caffeinate.log    # failures so far
```

The full lifecycle, including the supported stop-and-resume path:

```mermaid
flowchart TD
    A["nohup env -i zsh -lic (clean env)"] --> B["conda activate nanopulldown"]
    B --> C["caffeinate -dimsu snakemake<br/>--keep-going --retries 2 --rerun-incomplete"]
    C --> D{"grep 'model loaded'<br/>after a few minutes"}
    D -- "yes" --> E["monitor: [fold_batch] lines,<br/>grep 'Error in rule'"]
    D -- "No module named 'mlx'" --> B
    E --> F{"run finished?"}
    F -- "no" --> C
    F -- "yes" --> G["reports/report.zip"]
    E --> H["pkill -f bin/snakemake<br/>pkill -f 'nanopulldown fold'"]
    H --> I["snakemake --unlock"]
    I --> C
```

After a hard kill, the Snakemake lock survives — `NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml snakemake --unlock` before relaunching, or the new controller refuses to start.

> [!TIP]
> The `env -i` trick is the whole point: it guarantees the controller env is activated *after* the shell initializes, so the rule envs' Python versions never get shadowed by the controller's. A launch that works interactively can still fail detached if your login shell exports a conflicting `PATH` first.

Sources: [README.md](README.md#L106-L137)

## Launching on SLURM: tmux, Login-Node Web Rules, and Consistent Triggers

On clusters the controller runs on the login node inside `tmux`/`screen`, and on CAIUS the launch is scripted by [scripts/caius/run.sh](scripts/caius/run.sh), which splits the run into two phases. Compute nodes there have no internet, so every web-calling target is resolved **locally first** — `annotate_domains_batch` (InterPro/ScanProsite), the ELM index, DeepCoil weights, the IDR reference fetch, and optionally the ColabFold server-MSA batch — before the profile hands the rest to SLURM:

```bash
export TMUX_TMPDIR=~/.tmux-sock   # hpc-login1's /tmp can be full (tmux needs a socket)
tmux new -s <run>
NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml scripts/caius/run.sh 2>&1 | tee logs_<run>.caius.log
```

Two environment details in that script are load-bearing for long runs. The controller's `TMPDIR` is moved under `$HOME` (`$HOME/tmp/controller`) because the login node's `/tmp` fills up — here-documents and Snakemake temp files otherwise hit ENOSPC mid-run; jobs get node-local `/tmp` back via the profile's `tmpdir` resource. And the local phase reuses the *same* `--rerun-triggers` as the SLURM phase: with the default triggers, a changed pair list would rerun the annotation step from cache, and its newer `.done` marker would then cascade a rerun of every per-pair figure downstream — 1,750 jobs on 2026-10-26.

IFB follows the same tmux discipline with a different environment recipe: the existing `abcfold-npf-pipeline` controller env has no conda, so the system conda is appended to `PATH` after it, with `CONDA_CHANNEL_PRIORITY=strict` matching `setup.sh`:

```bash
export PATH=/shared/projects/npf_abinitio/conda/envs/abcfold-npf-pipeline/bin:$PATH:/shared/software/miniconda_deployment/bin
export CONDA_CHANNEL_PRIORITY=strict
NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml snakemake --profile profiles/ifb
```

| Aspect | Mac | IFB | CAIUS |
|---|---|---|---|
| Detach mechanism | `nohup` + `caffeinate` | tmux/screen on login node | tmux + `run.sh`, plus `supervise.sh` |
| Web-calling rules | same machine | SLURM jobs (nodes have internet) | login node via `run.sh` (nodes offline) |
| Safety flags | typed on the CLI | from `profiles/ifb` | from `profiles/caius` + `--rerun-triggers mtime` |
| Walltime pressure | none | 3 days (gpu partition) | 24 h → fold chunks cut at 23 h estimated |
| Progress check | grep the chunk logs | `squeue -u $USER` + same greps | `squeue` + the supervisor's `STATUS` file |

Sources: [scripts/caius/run.sh](scripts/caius/run.sh#L1-L62), [README.md](README.md#L188-L199), [README.md](README.md#L211-L241)

## The Supervisor: Auto-Resume with Stall Detection

[scripts/caius/supervise.sh](scripts/caius/supervise.sh) is the answer to "what happens at 3 a.m. when the controller dies". Run in its *own* tmux session, it polls every `POLL` (default 300 s) whether the controller's tmux session still exists, and when it disappears it dry-runs the workflow, then decides. The state machine:

```mermaid
stateDiagram-v2
    Watch: poll every 300 s, write STATUS
    Settle: sleep 120 s (SLURM/fs settle), then snakemake --unlock
    Count: dry-run --rerun-triggers mtime → jobs left
    Watch --> Watch: tmux session alive
    Watch --> Settle: controller session gone
    Settle --> Count
    Count --> FINISHED: 0 jobs left → exit 0
    Count --> STOPPED: dry run itself failed
    Count --> STOPPED: same job count twice in a row<br/>or MAX_RELAUNCH (4) reached
    Count --> Relaunch: tmux new -d -s SESSION<br/>run.sh --rerun-triggers mtime
    Relaunch --> Watch
```

Three design decisions matter for safety. First, after a crash the supervisor runs `snakemake --unlock` — a dead controller leaves its lock behind, and none is running at that moment, so unlocking is safe. Second, every relaunch passes `--rerun-triggers mtime`: a new controller re-plans the fold chunks, and with Snakemake's default triggers the finished chunks' changed `pairs` param would rerun them, relinking their structures and **redoing every minimization/PLIP job downstream — 750 jobs on 2026-10-22**. Third, stall detection bounds the loop: if two consecutive relaunches leave the same number of jobs, or `MAX_RELAUNCH` (4) is hit, the supervisor gives up and stamps `STOPPED` in the status file instead of relaunching forever. Along the way it maintains `$HOME/caius_logs/STATUS` — folded-pair and PLIP-report counts, relaunch counter, the last `steps (` progress line, per-controller error count, and an `squeue` summary — and snapshots `snakemake.log` before each relaunch for diffing.

```bash
export TMUX_TMPDIR=~/.tmux-sock
tmux new -d -s supervise \
  "NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml scripts/caius/supervise.sh"
```

> [!TIP]
> Relaunch behavior is only as good as the triggers it uses. Any *manual* resume on these clusters should also pass `--rerun-triggers mtime` — resuming without it is how the 750-job cascade happened. The mtime trigger is acceptable here because the pipeline's rules carry content digests as params, so Snakemake's params trigger already reruns exactly the jobs whose pair's sequence/curation actually changed.

Sources: [scripts/caius/supervise.sh](scripts/caius/supervise.sh#L1-L17), [scripts/caius/supervise.sh](scripts/caius/supervise.sh#L54-L102), [Snakefile](Snakefile#L176-L182)

## Profile-Level Guardrails: Incidents Hardened into Config

Both SLURM profiles encode capacity lessons as comments next to the setting they fixed. Reading them is a quick course in what goes wrong on multi-day runs:

| Guardrail | CAIUS | IFB | Incident that shaped it |
|---|---|---|---|
| `jobs:` cap | 400 | 100 | 150 GPU minimizations filled all slots and starved the CPU PLIP jobs |
| GPU slot cap | `minslot=120` | `resources: gpu=25` | Waiting `minimize_cif` jobs took all 400 slots (CAIUS); 12 queued fold chunks blocked every minimize behind them (IFB) |
| `retries` | 1 | 1 | A timed-out fold chunk resumes — finished pairs are skipped |
| `latency-wait` | 60 s (BeeGFS) | 90 s (CephFS lag) | Job outputs not yet visible on the shared FS |
| `scheduler` | `greedy` | default | The default ILP scheduler writes its MPS file to `/tmp`; the login node's root fs filled up (ENOSPC), the controller died and cancelled its 40 jobs |
| Job packing | `group-components: annot=22, protein_fig=22, pair_plip=4, pair_post=22` | none (`jobs:` throttles) | ~6,000 SLURM jobs for 625 pairs of seconds-long steps |
| Controller TMPDIR | `$HOME/tmp/controller` | — | `hpc-login1`'s `/tmp` fills; jobs still get node-local `/tmp` from the profile |
| `docker_heavy` | (n/a) | deliberately uncapped | On the cluster each job owns its GPU memory; the Mac's pool guard doesn't apply |

The Mac has its own analog of the slot-cap problem: `--resources docker_heavy=N` keeps `minimize_cif`/`run_plip` from running alongside a model load (`run_esmfold2` claims the whole pool), then lets up to N of them run concurrently. N=3 caused a swap/OOM crash on the dev Mac — start at 2 and watch `vm.swapusage` before raising it. This is covered in depth in [GPU Resource Guarding](24-gpu-resource-guarding).

Sources: [profiles/caius/config.yaml](profiles/caius/config.yaml#L12-L56), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L14-L38), [config.yaml](config.yaml#L1997-L2006)

## Chunking and Walltime Budgeting

Long runs survive walltime limits because folding is *chunked*. `esmfold2.pairs_per_load: 50` means one job folds ~50 pairs per single model load — avoiding a ~25 GB transient load-and-swap spike per pair — and downstream steps wait for the whole chunk, so ~1–2 h per chunk is the intended granularity. On partitions with hard walltime caps, `hpc.fold_chunk_minutes` additionally caps a chunk's *estimated* runtime: CAIUS's `publicgpu` allows 24 h, so chunks are cut at a 23 h estimate, by an H200 fit of the IFB timings.

The `hpc:` block turns the per-chunk time estimate into a SLURM walltime request:

| Knob | Default | Role |
|---|---|---|
| `gpu_classes` | l40s ≤ 1200 tokens; h200 unlimited | GPU picked per chunk by its **largest** pair; host RAM sized because 64 GB made a cold import take 494 s of page-cache thrash |
| `fold_runtime_safety: 3.0` | ×3 | Multiplies the estimate (model load + per-pair fit) into the request |
| `fold_runtime_min / _max` | 60 / 4320 min | Clamps to partition caps (IFB gpu: 3 days; CAIUS publicgpu: 1440 min) |
| `fold_load_minutes: 10` | 10 min | Model-load allowance per fold job |
| `fold_time_fit` | Mac fit `{base_s, coef_s, exponent}` | Per-fold time law; refit after your first run |
| `gpu_request` / `gpu_constraints` | `"gpus"` / `{}` | `--gres=gpu:1` and node-feature constraints for clusters without cons_tres (CAIUS) |

Minimization has an independent anti-hang budget: `minimize.max_minutes: 75` (checked between chunks, after the probe) saves an unconverged structure rather than looping forever, and is deliberately kept below the profile's 120 min `minimize_cif` runtime. Finally, budget *storage*: IFB's project is capped at 500k inodes and a full project fails **every** write in it — the rule envs alone take ~146k and each pair ~120 more (5 samples). Check headroom before a long run with `getfattr --only-values -n ceph.dir.rentries /shared/projects/<project>`. Measured scaling for budgeting larger allocations lives in the sizing note: fold time ≈ 1.24·10⁻⁶·n^2.74 s per run, peak memory ≈ 12.6 GiB + 1.51·10⁻⁵·n² GiB, with cold-node startup on network FS costing 10–25 min.

Sources: [config.yaml](config.yaml#L1824-L1840), [config.yaml](config.yaml#L2019-L2042), [config.yaml](config.yaml#L1951-L1954), [README.md](README.md#L160-L173), [README.md](README.md#L216-L225), [docs/jean_zay_sizing.md](docs/jean_zay_sizing.md#L10-L28), [docs/jean_zay_sizing.md](docs/jean_zay_sizing.md#L157-L175)

## Operational Checklist

| Phase | Check / command | Expected |
|---|---|---|
| Pre-flight | `getfattr --only-values -n ceph.dir.rentries <project>` (IFB) | Headroom ≥ ~170k inodes free |
| Pre-flight | pairs over `max_tokens` are dropped with a `[Snakefile]` warning | Over-limit pairs can abort a whole fold process on the Metal buffer cap — they are excluded instead |
| First minutes | `grep "model loaded" logs_<run>/folding/run_esmfold2/*.log` | Model in memory, not crash-looping |
| Ongoing | newest chunk log: `grep "^\[fold_batch\]"` | Per-pair progress lines |
| Failures | `grep "Error in rule" <controller log>` | List; `--keep-going` kept the rest running |
| Cluster | `squeue -u $USER`; CAIUS: read `STATUS` | Queue mix + relaunch counter |
| Stop | `pkill -f bin/snakemake; pkill -f "nanopulldown fold"` | Clean-ish shutdown |
| Resume | `snakemake --unlock` (after hard kill), then relaunch with `--rerun-triggers mtime` | Finished pairs/chunks skipped |

One expand-time failure mode deserves its own row: in fragment mode, `inputs expand` writes **nothing** if any protein's domain annotation fails — InterPro can answer 408 for an accession on every retry (P93736, P56757 did). Give such proteins their domains by hand in `configs/fragment_domains.yaml` (e.g. Pfam entries from `https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/<ACC>`) and rerun; the other annotations are cached, so only the missing protein is re-fetched.

Sources: [README.md](README.md#L131-L143), [Snakefile](Snakefile#L144-L150), [README.md](README.md#L160-L172)

## Where to Go Next

The launch protocol leans on resource accounting and cluster setup explained elsewhere: how the `gpu=1` / `docker_heavy` resource claims protect shared GPUs in [GPU Resource Guarding](24-gpu-resource-guarding); the full profile anatomy and per-site differences in [HPC Cluster Profiles](25-hpc-cluster-profiles); every knob touched above (`hpc:`, `esmfold2.pairs_per_load`, `minimize.max_minutes`) in [Configuration Reference](22-configuration-reference); and how the fold chunks themselves are planned in the engine pages, [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine) and [ColabFold Alternative Engine](8-colabfold-alternative-engine).