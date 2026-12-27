

IDPAnneal is a five-module pipeline, and its modules never talk to each other directly — they communicate through the filesystem. This page documents the **run directory contract**: the rules that determine where a run lives, which files a stage must find before it starts, what each stage leaves behind for the next one, and how the framework prevents you from silently overwriting or invalidating results. Everything here is enforced by shell entry points (`new_run.sh`, `init_run.sh`, per-module wrappers), a shared shell library (`shared/paths.sh`, `shared/config.sh`), and one Python helper that every module reuses. Reading this page will let you trace any artifact in a run back to the stage and configuration that produced it.

## The Run Identity: `(system, run_id)`

Every output in the framework is addressed by a two-part identity. As the canonical schema document puts it, "a **run** is identified by `(system, run_id)` and flows through the modules," and all module outputs live under one tree so each module finds the previous one's results predictably: `runs/<system>/<run_id>/<module>/` [schema.md](shared/schema.md#L3-L9). The `<system>` component is not chosen freely — it is the first token of the FASTA header. `init_run.sh` extracts it with `sed`/`awk` and refuses to proceed if the header is missing, because every wrapper resolves the sequence the same way [init_run.sh](init_run.sh#L26-L32). This is also why `new_run.sh` rewrites your FASTA with a normalized single-token header before delegating: it wants the name the wrappers resolve to equal the directory name it just created [new_run.sh](new_run.sh#L43-L45).

The physical root of the tree comes from `shared/paths.sh`, the one file every module sources. `RUNS` defaults to `$IDPANNEAL_ROOT/runs` but is explicitly meant to be repointed at large, fast cluster storage [paths.sh.template](shared/paths.sh.template#L10-L14). The same file also derives `$RUNS/tmp` for environment builds, so even scratch space respects the "runs live on big storage" rule [paths.sh.template](shared/paths.sh.template#L20-L23).

Two entry scripts create this world. `new_run.sh <fasta>` creates a *system* — `<system>.fasta` plus `<system>.yaml`, the "run file" that every later wrapper consumes — and fails if the system already exists [new_run.sh](new_run.sh#L36-L39). The run file it writes carries only the module-1 routing choices: `fasta:`, an optional `colabfold.msa_depths` list, an optional `cgmd:` engine, and an optional `gen:` list [new_run.sh](new_run.sh#L47-L62). It then `exec`s `init_run.sh`, so a system always materializes together with its first run [new_run.sh](new_run.sh#L67-L67). `init_run.sh <system.yaml>` creates the run root itself: `$RUNS/<system>/<run_id>/`, guarded against collisions on the run id [init_run.sh](init_run.sh#L34-L48).

The `run_id` is resolved with a fixed precedence, implemented once in `helper.py` and reused by every wrapper (clustering imports module 1's helper explicitly to guarantee identical parsing [run_clustering.sh](clustering/run_clustering.sh#L17-L18)):

| Precedence | Source | Example value |
|---|---|---|
| 1 | CLI `--run-id` (`auto` → timestamp) | `test_calvados2`, `20261023_143022` |
| 2 | `run_id:` key in the run file | `default` |
| 3 | Fallback | `default` |

Sources: [helper.py](conformation_pool_generation/helper.py#L27-L38), [schema.md](shared/schema.md#L11-L14)

The resulting layout looks like this (only files the framework itself writes are shown):

```
$RUNS/                              ← shared/paths.sh, overridable
└── <system>/                       ← first FASTA header token
    ├── <system>.fasta              ← normalized copy, written by new_run.sh
    ├── <system>.yaml               ← run file: module-1 routing choices
    └── <run_id>/                   ← created by init_run.sh
        ├── README.md               ← generated: system, config count, stage command
        ├── config/                 ← one editable config per module
        ├── conformation_pool/      ← module 1
        ├── clustering/             ← module 2
        ├── multitemp_aamd/         ← module 3
        ├── learning_thermodynamics/← module 4
        └── generation_and_backmapping/ ← module 5
```

Sources: [new_run.sh](new_run.sh#L36-L45), [init_run.sh](init_run.sh#L66-L82), [schema.md](shared/schema.md#L15-L20)

## The Config Contract: Three Lives of Every YAML

The run root's most important inhabitant is `config/`. At creation time, `init_run.sh` globs every `<module>/config/*.default.yaml` in the framework and copies each one into the run as `config/<name>.yaml`, dropping the `.default` marker — one editable snapshot per module, per run [init_run.sh](init_run.sh#L51-L61). From that point on, wrappers treat these files as a **precondition, not a default**: `run_pool.sh` checks for `colabfold.yaml`, `calvados.yaml`, and `hpsss.yaml` and aborts with "initialise this run with init_run.sh" if any is missing [run_pool.sh](conformation_pool_generation/run_pool.sh#L74-L79); clustering and the MD setup stage enforce the same check for `clustering.yaml` and `sim.yaml` [run_clustering.sh](clustering/run_clustering.sh#L40-L41), [setup.sh](multitemp_aamd/setup.sh#L46-L47).

The full lifecycle gives every config three forms, which `CONFIG.md` summarizes in its reference table [CONFIG.md](CONFIG.md#L10-L31):

| Form | Path | Tracked in git? | Role |
|---|---|---|---|
| Default | `<module>/config/X.default.yaml` | yes | shipped reference values, never edited |
| Run copy | `runs/<sys>/<rid>/config/X.yaml` | no | what a wrapper reads for this specific run |
| Used record | `<stage output dir>/X.used.yaml` | n/a | byte-for-byte copy of the config *as read*, beside the output it produced |
| Run-file record | `runs/<sys>/<rid>/run.used.yaml` | n/a | copy of the run file that drove the run |

Sources: [CONFIG.md](CONFIG.md#L12-L19), [init_run.sh](init_run.sh#L51-L61)

The "used record" mechanism is implemented by a single shell function, `record_config`, defined in `shared/config.sh` and invoked by every stage wrapper right before (or right after) doing real work: `run_pool.sh` stamps `run.used.yaml` into the run root and `colabfold.used.yaml` / `hpsss.used.yaml` / `calvados.used.yaml` beside their outputs [config.sh](shared/config.sh#L29-L34), [run_pool.sh](conformation_pool_generation/run_pool.sh#L80-L80), [run_pool.sh](conformation_pool_generation/run_pool.sh#L107-L107); clustering records both `clustering.used.yaml` and `run.used.yaml` [run_clustering.sh](clustering/run_clustering.sh#L48-L49); the MD setup records `sim.used.yaml` [setup.sh](multitemp_aamd/setup.sh#L52-L53). The generated run `README.md` states the rule in one sentence: "each stage copies the file it reads to `<stage>/<name>.used.yaml` beside its output" [init_run.sh](init_run.sh#L66-L79).

> [!TIP]
> The run directory is deliberately *self-contained*: configs are copied in, not symlinked, and each output carries its own `.used.yaml` snapshot. You can archive, move, or audit a single `runs/<system>/<run_id>/` folder months later and reconstruct exactly which settings produced every artifact — including the run file itself via `run.used.yaml`.

A second, module-scoped mechanism coexists with this: `ensure_config` materializes a gitignored working copy `config/X.yaml` next to `X.default.yaml` inside the module directory the first time a stage runs, so a fresh clone works with no setup step and per-system tuning never pollutes `git status` [config.sh](shared/config.sh#L19-L27), [CONFIG.md](CONFIG.md#L21-L24). Deleting a working copy restores shipped behavior on the next run [CONFIG.md](CONFIG.md#L26-L31).

## Stage Contracts: What Each Module Produces and Consumes

The schema document is explicit about the design intent: "Each stage reads the previous stage's output from the shared tree and writes its own" [schema.md](shared/schema.md#L22-L25). Because the addressing scheme is uniform, a stage never needs to be told where its input is — it derives it from the same `(system, run_id)` the previous stage used. The flow looks like this (each arrow is a directory hand-off inside one run root; notation: boxes are stage output directories, edge labels are the contract files):

```mermaid
flowchart TD
    RF["run file: runs/&lt;system&gt;/&lt;system&gt;.yaml<br/>fasta · msa_depths · cgmd"]
    CFG["config/*.yaml<br/>(staged by init_run.sh)"]

    subgraph M1["conformation_pool/"]
        AF2["AF2_rMSA/&lt;depth&gt;/AF2sample.dcd<br/>+ AF2sample_top.pdb"]
        CG["calvados/ or hps_ss/<br/>traj_AA.dcd + top_AA.pdb"]
    end
    subgraph M2["clustering/"]
        CC["cc_*.pdb<br/>cluster-center structures"]
    end
    subgraph M3["multitemp_aamd/"]
        REPS["rep_&lt;i&gt;/system.gro + system.top<br/>rep_&lt;i&gt;/T_&lt;temp&gt;/traj_joined.nc"]
    end
    subgraph M4["learning_thermodynamics/"]
        AM["amino/ colvar_&lt;i&gt;_&lt;T&gt;.npy + scaling"]
        SP["spib/ RC + states + tm_manifest.json"]
        TM["tm/ models/ + run_metadata.pt"]
    end
    subgraph M5["generation_and_backmapping/"]
        GEN["training.pkl<br/>idpanneal_&lt;seed&gt;.pkl<br/>samples_seed&lt;seed&gt;/"]
    end

    RF --> M1
    CFG --> M1
    AF2 --> M2
    CG --> M2
    CC --> M3
    REPS --> AM
    AM --> SP
    SP --> TM
    TM --> GEN
    REPS -. MD reference .-> GEN
```

Sources: [schema.md](shared/schema.md#L22-L68), [init_run.sh](init_run.sh#L51-L61)

The contract in tabular form — each row is verified in both the schema and the wrapper that enforces it:

| Stage | Consumes | Produces (contract files) | Enforced by |
|---|---|---|---|
| `conformation_pool/` | run-file FASTA + `msa_depths`/`cgmd` routing | all-atom `traj_AA.dcd` + `top_AA.pdb` per generator (`AF2_rMSA/<depth>/`, `calvados/`, `hps_ss/`) | `run_pool.sh` |
| `clustering/` | the entire `conformation_pool/` directory | `cc_*.pdb` cluster centers + CV/clustering diagnostics | `run_clustering.sh` |
| `multitemp_aamd/` | `cc_*.pdb` centers + `sim.yaml` `temperatures` | `rep_<i>/system.{gro,top}`, `rep_<i>/T_<T>/traj*.nc` → `traj_joined.nc` | `setup.sh`, `launch_campaign.sh` |
| `learning_thermodynamics/` | MD trajectories | `amino/` colvars + scaling; `spib/` RC/states + `tm_manifest.json`; `tm/run_metadata.pt` | module-4 orchestrators |
| `generation_and_backmapping/` | `tm/run_metadata.pt` + raw MD as reference | `training.pkl`, `idpanneal_<seed>.pkl`, `samples_seed<seed>/` | module-5 wrappers |

Sources: [schema.md](shared/schema.md#L27-L68), [run_pool.sh](conformation_pool_generation/run_pool.sh#L10-L14), [run_clustering.sh](clustering/run_clustering.sh#L4-L5), [setup.sh](multitemp_aamd/setup.sh#L5-L13)

Three hand-offs deserve a closer look. **Module 1 → 2** is the simplest existence check: clustering verifies `$RUN_ROOT/conformation_pool` exists and tells you to "run module 1 first" otherwise, then passes it wholesale to `cluster.py` as `--cp-dir` [run_clustering.sh](clustering/run_clustering.sh#L42-L52). **Module 2 → 3** expands one input into a matrix: `setup.sh` globs `cc_*.pdb`, creates `rep_<i>/` per center with the center copied to `input.pdb`, and creates a `T_<temp>/` subdirectory per configured temperature — each pre-populated with a symlinked force field and rendered `production.sl`/`restart.sl`/`extend.sl` SLURM scripts [setup.sh](multitemp_aamd/setup.sh#L86-L107). The `temperatures` list is the pivot here: it is read once from `sim.yaml` [setup.sh](multitemp_aamd/setup.sh#L59-L59) and, per `CONFIG.md`, "becomes the 'training' temperatures everywhere downstream" [CONFIG.md](CONFIG.md#L128-L130).

**Module 3 → 4** carries a restart-aware subtlety. Because production is restart-safe, each resume writes a new `traj<N>.nc` segment; `join_trajectories.sh` stitches them into `traj_joined.nc`, and "the downstream stages (AMINO, build_reference) read `traj_joined.nc`, falling back to the raw `traj*.nc` segments if no joined file is present" [README.md](multitemp_aamd/README.md#L115-L128). **Module 4 → 5** is the tightest coupling in the framework: the TM stage writes `models/` plus `outputs/training/run_metadata.pt`, which the schema names explicitly as "the module-4 → 5 contract" [schema.md](shared/schema.md#L54-L59). The manifest discipline runs both ways — TM's `strict: true` default hard-fails if any trajectory listed in `tm_manifest.json` is missing from disk, guaranteeing the complete dataset is used [CONFIG.md](CONFIG.md#L244-L244), and the temperature conditioning scale computed during training is stored in the run metadata and reused verbatim at generation time [CONFIG.md](CONFIG.md#L242-L242). Module 5 then reads its orchestrator-resolved inputs — AMINO's output via `data_dir` [CONFIG.md](CONFIG.md#L153-L153), SPIB's via `amino_colvar_dir` [CONFIG.md](CONFIG.md#L200-L200) and `spib_dir` [CONFIG.md](CONFIG.md#L235-L236) — and emits `training.pkl` (the MD reference of observables and reaction-coordinate values) plus one `idpanneal_<seed>.pkl` ensemble per trained seed [schema.md](shared/schema.md#L61-L68).

> [!TIP]
> Wrapper inputs are resolved through one shared code path — `helper.py run-spec` (which parses the run file into FASTA/engine/name) and `resolve-run-id`. This is why you can pass the same `<system>.yaml` to all five wrappers with the same `--run-id` and land every stage in the identical run root; there is no per-module path configuration anywhere in the framework.

## Guardrails: Collision Detection and Staleness Warnings

A shared tree that every stage writes into needs protection against two failure modes: destroying existing results, and leaving downstream results silently out of date. Both are handled by helper functions that every wrapper calls, and the policy is documented as a four-line contract [schema.md](shared/schema.md#L70-L77):

| Situation | Framework behavior |
|---|---|
| Stage output dir absent | create it and run |
| Stage output dir exists and non-empty | **stop with a warning** — no overwrite |
| `--force` passed | clear **only** that stage's output dir, then run |
| Stage re-run while downstream dirs exist | print a **staleness warning** naming downstream dirs; never delete them |

`check_collision` implements the first three rows: a non-empty stage directory without `--force` prints a collision message and returns `"stop"`, which wrappers treat as a graceful exit-0 skip; with `--force` it deletes exactly the stage directory passed to it [helper.py](conformation_pool_generation/helper.py#L41-L55). You can see the pattern at each stage boundary — `run_pool.sh` guards `AF2_rMSA/`, `hps_ss/`, and `calvados/` independently, so `--force` on the CG stage never touches your AlphaFold pool [run_pool.sh](conformation_pool_generation/run_pool.sh#L100-L100), [run_pool.sh](conformation_pool_generation/run_pool.sh#L153-L153), [run_pool.sh](conformation_pool_generation/run_pool.sh#L197-L197).

`warn_downstream_stale` implements the fourth row. It encodes the module order as a list — `conformation_pool → clustering → multitemp_aamd → learning_thermodynamics → generation_and_backmapping` — and after any successful stage run, checks which later-stage directories exist and are non-empty, warning "[stale] downstream outputs may now be out of date (not deleted)" [helper.py](conformation_pool_generation/helper.py#L58-L70). Every wrapper fires it as its last action [run_pool.sh](conformation_pool_generation/run_pool.sh#L147-L147), [run_clustering.sh](clustering/run_clustering.sh#L53-L53). The framework's stance is deliberately conservative: it will warn you that your 200-ns MD campaign no longer matches your new cluster centers, but it will never destroy days of compute on your behalf.

Module 3 adds a second guardrail layer *inside* its own subtree, because its units of work are `rep_<i>/T_<temp>/` cells rather than whole-stage directories. `launch_campaign.sh` is an idempotent launcher: per cell it skips if the `simulation.finished` marker exists, skips if a matching job is in `squeue`, and otherwise resubmits `production.sl`, which resumes from the checkpoint — it "converges to all-finished" [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L3-L21). Three marker files make this stateless-looking loop safe: `simulation.finished` (completion), `.resubmit_count` (a retry budget capped by `--max-resubmit`, default 20, so a broken run is not resubmitted forever), and `.bad_node` (a GPU-probe rejection that becomes a campaign-wide SLURM exclusion) [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L68-L68), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L126-L150), [README.md](multitemp_aamd/README.md#L107-L113). Extension runs get their own marker namespace (`extension_<total>.finished`) so extending can only build on completed training runs [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L92-L96).

## Where to Go Next

The contract on this page is the skeleton; the flesh is per-module. To see what goes on inside each subtree, follow the pipeline order: [Conformational Pool Generators](7-conformational-pool-generators), [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection), [MD Campaign Orchestration](10-md-campaign-orchestration), [SPIB Reaction Coordinates and Metastable States](14-spib-reaction-coordinates-and-metastable-states), and [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping). For the key-by-key meaning of every YAML file this page referenced, see [Configuration Reference](18-configuration-reference); for how the same configs are snapshotted into SLURM submissions on a cluster, see [HPC Deployment with SLURM](19-hpc-deployment-with-slurm) and [Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots).
