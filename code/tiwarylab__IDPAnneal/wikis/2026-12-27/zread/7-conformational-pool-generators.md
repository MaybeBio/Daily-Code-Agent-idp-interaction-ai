

This page explains the `conformation_pool_generation` module — the first stage of the IDPAnneal pipeline. Its single responsibility is to turn a one-letter protein sequence into a *diverse all-atom conformational pool* that downstream modules (clustering, MD, learning) can consume. The module implements three complementary generators behind one orchestrator: **ColabFold** (AlphaFold2 reduced-MSA sampling), **CALVADOS2** (coarse-grained MD), and **HPS-SS** (secondary-structure-aware coarse-grained MD). Every generator converges to a DCD + PDB pair in `runs/<system>/<run_id>/conformation_pool/`, which the clustering module combines in the next stage.

Sources: [README.md](/conformation_pool_generation/README.md#L1-L18)

## Why Three Generators

A single physics model imposes a single bias. AF2 samples folded-like, contact-driven conformers; coarse-grained IDP models sample diffusion-driven chain ensembles but with residue-level approximations. Running all three on the same sequence and pooling the results gives the clustering stage a wider conformational prior than any single generator. The table summarizes the design:

| Generator | Stage selector | Method | Engine / runtime | Backmapping | Output pair |
|-----------|---------------|--------|------------------|-------------|-------------|
| ColabFold | `stage=colabfold`, `msa_depths` non-empty | AlphaFold2 reduced-MSA sampling | `colabfold_batch` in an Apptainer container | **None** — AF2 output is already all-atom | `AF2sample.dcd` + `AF2sample_top.pdb` |
| CALVADOS2 | `cgmd: calvados` | Sequence-derived CG MD (OpenMM) | micromamba env `tools/calvados/env` | cg2all `CalphaBasedModel` | `traj_AA.dcd` + `top_AA.pdb` |
| HPS-SS | `cgmd: hps-ss` | CG MD with secondary-structure potentials (HOOMD-blue v2) | micromamba env `tools/hpsss/env` | cg2all `CalphaBasedModel` | `traj_AA.dcd` + `top_AA.pdb` |

The two CG generators share both the `cgmd` stage key (selection is just a YAML value swap) and the cg2all backmapping step — because both are Calpha-based, one-bead-per-residue models. Only the ColabFold branch skips backmapping entirely.

Sources: [README.md](/conformation_pool_generation/README.md#L7-L18), [hps_ss/README.md](/conformation_pool_generation/hps_ss/README.md#L1-L9)

## Orchestrator Anatomy: One Entry Point, Three Backends

Everything runs through `run_pool.sh`, which follows a deliberate split: **the shell sequences stages and launches stock tools; all logic lives in `helper.py`**. The shell never reimplements a transformation — it calls `python helper.py <subcommand>` for input derivation, trajectory reshaping, collision checks, and staleness warnings, and calls `micromamba run -p <env>` for the installed tools. This makes the bash layer a thin, auditable dispatch table.

The per-run contract comes from the run file (`run.template.yaml`):

```yaml
fasta: AAQAA3.fasta      # relative to the run file
colabfold:
  msa_depths:            # [] skips ColabFold entirely
    - [8, 16]            # tag -> AF2_rMSA/8_16/
cgmd: calvados           # calvados | hps-ss | empty -> skip CG stage
```

Stage dispatch is a pure case statement — `colabfold | cgmd | all`, where `all` simply runs both in sequence:

```mermaid
flowchart TB
    RF["run.yaml<br/>fasta + msa_depths + cgmd"] --> RP["run_pool.sh"]
    RP -->|"stage=colabfold"| CF["run_colabfold<br/>(skipped if msa_depths empty)"]
    RP -->|"stage=cgmd"| DISP{"cgmd key"}
    DISP -->|calvados| CAL["run_calvados"]
    DISP -->|hps-ss| HPS["run_hpsss"]
    DISP -->|empty| SKIP["SKIP"]
    RP -->|"stage=all"| CF
    RP -->|"stage=all"| DISP
```

Before any generator starts, the orchestrator resolves the run identity with `helper.py run-spec` (prints FASTA path, cgmd engine, sequence name) and `helper.py resolve-run-id` (precedence: `--run-id` CLI > `run_id` field in the run file > `'default'`, with `'auto'` expanding to a timestamp). It then verifies all three config snapshots exist under `runs/<system>/<run_id>/config/` — copied from `config/*.default.yaml` at run creation by `init_run.sh` — and records the run file into `run.used.yaml` for reproducibility.

Sources: [helper.py](/conformation_pool_generation/helper.py#L1-L16), [run.template.yaml](/conformation_pool_generation/run.template.yaml#L1-L21), [run_pool.sh](/conformation_pool_generation/run_pool.sh#L39-L94), [run_pool.sh](/conformation_pool_generation/run_pool.sh#L221-L228), [helper.py](/conformation_pool_generation/helper.py#L394-L516)

## Generator 1: ColabFold — Reduced-MSA AlphaFold Sampling

The ColabFold branch produces diversity by *starving the multiple-sequence alignment to controlled depths*. Each `[max_seq, max_extra_seq]` pair in `msa_depths` becomes an independent sampling run tagged `AF2_rMSA/<max_seq>_<max_extra_seq>/`. Stochasticity comes from dropout (`use_dropout: true`) across many seeds (`num_seeds: 64`), so each depth yields a wide rank-ordered set of unrelaxed models.

Two engineering details matter. First, ColabFold runs entirely inside an Apptainer container (`tools/colabfold/containers/colabfold.sif`) with `--nv` GPU passthrough and two bind mounts: a persistent `cache/` for MMseqs2/weights and the run's `AF2_rMSA/` working directory. Second, when sweeping **multiple depths, the MSA is queried exactly once** (`--msa-only` into `_msa/`), and the resulting `.a3m` file is copied into each depth's working directory — so depth sweeps pay the database search once, not per depth.

> [!TIP]
> The `_msa/` reuse path means a depth sweep like `[8,16], [4,8], [2,4], [1,2]` costs one MMseqs2 query plus cheap re-sampling per depth — a major runtime saving on deep sweeps.

Post-processing is pure reshaping, no force field: `helper.py af2-reshape` takes rank_001 unrelaxed PDB as the topology reference, stacks every `unrelaxed_rank_*` PDB with matching atom counts via mdtraj, and writes `AF2sample.dcd` + `AF2sample_top.pdb`. Any model with an inconsistent atom count fails loudly rather than silently corrupting the stack.

| Key (colabfold.yaml) | Default | Meaning |
|---|---|---|
| `num_seeds` | 64 | random seeds per depth → number of sampled models |
| `num_recycle` | 3 | AF2 recycling iterations |
| `num_relax` | 0 | Amber relax pass (off; keeps raw geometry) |
| `use_dropout` | true | enables stochastic sampling diversity |
| `msa_mode` | `mmseqs2_uniref_env` | MSA construction |
| `model_type` | auto | AF2 model selection |

Note the deliberate config split: sampling knobs live in the module-level `colabfold.default.yaml`, while `msa_depths` is *sequence-specific* and lives in the run file — empty `msa_depths` cleanly skips the whole branch.

Sources: [run_pool.sh](/conformation_pool_generation/run_pool.sh#L102-L141), [colabfold.default.yaml](/conformation_pool_generation/config/colabfold.default.yaml#L1-L9), [helper.py](/conformation_pool_generation/helper.py#L166-L196), [README.md](/conformation_pool_generation/README.md#L33-L41)

## Generator 2: CALVADOS2 — CG MD with the AUTO Length Rule

The CALVADOS branch stages the stock CALVADOS `single_IDR` example scaffolding (`prepare.py`, `residues_CALVADOS2.csv`, `input/idr.fasta`) into `calvados/` via `helper.py make-calvados-input`, runs the upstream `prepare.py --name <NAME>` and `<NAME>/run.py` entry points unchanged, and only then injects this framework's parameters.

Simulation length is not hand-tuned per sequence — it follows the **ColabCALVADOS AUTO rule**, computed once from sequence length in `helper.py`:

| Condition | `N_save` (frames/100 steps) | Resulting simulation |
|---|---|---|
| `N_res < 150` | 7000 | 70.7 ns, 1010 frames recorded |
| `N_res ≥ 150` | `ceil(3e-4 · N²) · 1000` | quadratic scaling, still 1010 frames |

`helper.py write-calvados-config` then overwrites exactly the keys `temp`, `ionic`, `pH`, `platform`, `steps`, `wfreq` in CALVADOS's generated `config.yaml` — line-by-line, leaving every other upstream-generated key untouched, and raising `KeyError` if an expected key is missing (fail-fast over silent misconfiguration).

The physics parameters come from `calvados.default.yaml` (300 K, ionic 0.15 M, pH 7, CUDA platform) plus `discard_first_nframes: 10`. Equilibration is handled by dropping the leading frames at post-processing rather than a separate phase: `helper.py calvados-pre-cg2all` loads the raw DCD from frame `discard` onward, unwraps periodic-boundary jumps (anchored to the single chain), centers coordinates, renames every bead to `CA`, and emits the three artifacts cg2all consumes: `<NAME>_cg.dcd`, `<NAME>_cg.pdb`, `<NAME>_fixed_cg.pdb`. After backmapping, `clean-calvados` deletes all scaffolding and intermediates, keeping only the four provenance files: `traj_AA.dcd`, `top_AA.pdb`, and the CG `<NAME>_cg.dcd`/`<NAME>_cg.pdb` pair for future re-backmapping.

Sources: [helper.py](/conformation_pool_generation/helper.py#L96-L115), [helper.py](/conformation_pool_generation/helper.py#L118-L163), [calvados.default.yaml](/conformation_pool_generation/config/calvados.default.yaml#L1-L7), [helper.py](/conformation_pool_generation/helper.py#L200-L227), [helper.py](/conformation_pool_generation/helper.py#L353-L379), [run_pool.sh](/conformation_pool_generation/run_pool.sh#L194-L219)

## Generator 3: HPS-SS — Secondary-Structure-Aware CG Model

HPS-SS is a HOOMD-blue v2 port of the LAMMPS HPS-SS model (Rizuan et al. 2022): one bead per residue, Ashbaugh-Hatch hydropathy pairwise interactions, Yukawa (Debye-screened) electrostatics, and sequence-dependent angle/dihedral potentials encoding secondary-structure propensity — the `angle_e_alpha` key is the helix-basin depth. Per-residue parameters (mass, charge, sigma, lambda, eps_d) come from the checked-in force-field table `hps_ss/stats_module.dat`, so the model is fully self-contained in the repository.

The engine split mirrors the module convention: `run_hpsss.py` is the config-driven driver (build chain → equilibrate → produce), while `hpsss_lib.py` holds the force field, system builder, and sequence parsing, shared between equilibration and production rather than duplicated.

> [!TIP]
> The chain is built as a **straight line**. Equilibration (`equil_steps: 100000`) runs with bonds + pair terms *only*, relaxing the chain before the full secondary-structure force field engages — too few equilibration steps can blow up production with NaNs. A FIRE minimization (`fire_steps`) is the documented alternative for short equilibrations.

The default frame budget is worth internalizing, because it is tuned to match CALVADOS output scale:

| Parameter | Default | Effect |
|---|---|---|
| `temperature` | 300 K | simulation temperature |
| `dt_factor` | 10 | ≈10 fs timestep |
| `production_steps` | 30,000,000 | 300 ns total |
| `dump_period` | 10,000 | 3,000 frames recorded |
| `discard_first_nframes` | 1,000 | first 100 ns dropped at backmapping |
| frames kept | **2,000** | last 200 ns — comparable ensemble size to CALVADOS |

The input contract is minimal: the orchestrator flattens the run's FASTA into a one-letter `sequence.dat` (HPS-SS never parses FASTA headers), and the same `discard_first_nframes` key is honored downstream by `backmap_hpsss.py`, keeping discard semantics identical across both CG generators.

Sources: [hps_ss/README.md](/conformation_pool_generation/hps_ss/README.md#L1-L39), [hps_ss/README.md](/conformation_pool_generation/hps_ss/README.md#L40-L61), [run_hpsss.py](/conformation_pool_generation/hps_ss/run_hpsss.py#L1-L46), [hpsss.default.yaml](/conformation_pool_generation/config/hpsss.default.yaml#L1-L36), [run_pool.sh](/conformation_pool_generation/run_pool.sh#L143-L182)

## The Convergence Point: cg2all Backmapping Interface

Both CG generators converge on the same interface contract, which is the module's key architectural symmetry. Each generator ends the CG phase by emitting a CA-named, unwrapped, centered single-chain trajectory (`*_cg.dcd` + `*_fixed_cg.pdb`). The orchestrator then calls the identical command for both:

```
convert_cg2all -p <name>_fixed_cg.pdb -d <name>_cg.dcd \
    -o traj_AA.dcd -opdb top_AA.pdb --cg CalphaBasedModel --device cpu
```

This is why the HPS-SS pre-processing script is a near-mirror of `calvados_pre_cg2all`: both build an mdtraj CA topology from the sequence, slice off discarded frames, and repair periodic images. The convergence target is also uniform — after `finalize-cg2all` validates that the pair loads and reports frame/atom counts, both CG branches deliver the same `traj_AA.dcd` + `top_AA.pdb` pair that clustering can consume identically. The ColabFold branch reaches the same *pair shape* (`AF2sample.dcd` + `AF2sample_top.pdb`) without any backmapping, since AF2 output is natively all-atom. For the internal mechanics of cg2all and the CG engines, see [Coarse-Grained MD and Backmapping](8-coarse-grained-md-and-backmapping).

```mermaid
flowchart TB
    subgraph gen["Generators"]
        CF["ColabFold<br/>natively all-atom"]
        CAL["CALVADOS2<br/>CA beads"]
        HPS["HPS-SS<br/>CA beads"]
    end
    BM["convert_cg2all<br/>--cg CalphaBasedModel"]
    CAL --> PRE1["calvados-pre:<br/>discard, unwrap, center, CA"] --> BM
    HPS --> PRE2["backmap_hpsss:<br/>discard, unwrap, center, CA"] --> BM
    BM --> AA1["calvados/<br/>traj_AA.dcd + top_AA.pdb"]
    CF --> AA2["AF2_rMSA/&lt;depth&gt;/<br/>AF2sample.dcd + AF2sample_top.pdb"]
    HPS -.-> AA3["hps_ss/<br/>traj_AA.dcd + top_AA.pdb"]
```

Sources: [run_pool.sh](/conformation_pool_generation/run_pool.sh#L207-L213), [backmap_hpsss.py](/conformation_pool_generation/hps_ss/backmap_hpsss.py#L1-L44), [helper.py](/conformation_pool_generation/helper.py#L382-L391)

## Output Standardization: The amber14 Canonicalization Option

Generators disagree on protonation state and atom naming: AF2 emits heavy atoms, while cg2all emits all-atom-with-hydrogen. When the pools are combined for clustering, these differences matter. Setting `STANDARDIZE=1` (optionally with `MINIMIZE=1`) routes every generator's output pair through `helper.py amber-standardize`, which re-topologizes each frame under **amber14** with PDBFixer + OpenMM: missing heavy atoms (including terminal OXT) are added, hydrogens are added at pH 7, and the final atom ordering is canonicalized by sorting on `(residue index, atom name)` — so all branches end up *atom-for-atom identical*, not merely equal in count. With `MINIMIZE` off (the default), only protonation is standardized and sampled geometry is preserved; with it on, each frame is also energy-minimized. The SLURM path passes both toggles through the environment unchanged.

Sources: [helper.py](/conformation_pool_generation/helper.py#L235-L311), [README.md](/conformation_pool_generation/README.md#L60-L61), [submit.sbatch](/conformation_pool_generation/submit.sbatch#L16-L17), [run_pool.sh](/conformation_pool_generation/run_pool.sh#L214-L218)

## Safety Rails: Collisions, Snapshots, Staleness

The module treats re-runs as the dangerous case and encodes three guards directly into the stage dispatch:

| Guard | Mechanism | Behavior |
|---|---|---|
| Stage collision | `helper.py check-collision` before each stage | Non-empty output dir without `--force` → prints a warning and **stops** (never silent overwrite). `--force` clears *only* the selected stage's directory and proceeds. |
| Config snapshot | `record_config` per stage | Copies the exact YAML used into `run.used.yaml` and per-stage `*.used.yaml` (`colabfold.used.yaml`, `calvados.used.yaml`, `hpsss.used.yaml`). |
| Staleness warning | `helper.py warn-downstream` after each stage | Walks the module order (`conformation_pool → clustering → multitemp_aamd → learning_thermodynamics → generation_and_backmapping`) and warns if any later module's output dirs exist that the new pool may have invalidated — they are never deleted. |

This design lets you regenerate a single stage — e.g. `run_pool.sh $RUN --run-id test cgmd --force` swaps only the CG branch — while explicitly surfacing, not hiding, the downstream consequences. The run-directory contract behind these paths is specified in [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow).

Sources: [helper.py](/conformation_pool_generation/helper.py#L23-L64), [README.md](/conformation_pool_generation/README.md#L48-L61), [run_pool.sh](/conformation_pool_generation/run_pool.sh#L95-L101)

## Execution Modes: Interactive and SLURM

Both execution modes funnel into the same `run_pool.sh`, differing only in how the node is acquired:

```bash
./run_pool.sh $RUN --run-id $ID all        # interactive, on a GPU node
./run_pool.sh $RUN --run-id $ID all --submit   # wraps submit.sbatch
sbatch submit.sbatch $RUN --run-id $ID all     # direct submission
```

`submit.sbatch` requests 1 GPU, 4 tasks, 32 GB, and 24 h on the `beacon` partition, resolves the framework root via the `IDPANNEAL_ROOT` export that `run_pool.sh --submit` provides (with fallbacks for manual `sbatch`), and isolates the micromamba lockfile per job via `XDG_CACHE_HOME`. Critically, it runs a **GPU probe before committing hours of simulation**: if the assigned node cannot create a CUDA context in the CALVADOS env (which also drives cg2all and standardization), it writes `.bad_node` and exits 90 so SLURM requeues elsewhere. Installation is split along the same runtime boundary: `install.sh` = `install_colabfold.sh` (Apptainer container, needs a container runtime) + `install_cg.sh` (the three micromamba envs: calvados, cg2all, hpsss) — clusters without Apptainer can run the CG generators alone.

| Flag / toggle | Scope | Effect |
|---|---|---|
| `--run-id ID` | run selection | picks the run directory; `auto` → timestamp |
| `--force` | one stage | replaces only that stage's outputs |
| `--submit` | orchestration | submits via SLURM from the run's own directory (logs land in `conformation_pool/`) |
| `STANDARDIZE=1` | all branches | unified amber14 all-atom topology |
| `MINIMIZE=1` | with STANDARDIZE | also energy-minimizes every frame |

Sources: [README.md](/conformation_pool_generation/README.md#L20-L46), [submit.sbatch](/conformation_pool_generation/submit.sbatch#L1-L47), [install.sh](/conformation_pool_generation/install.sh#L1-L15), [run_pool.sh](/conformation_pool_generation/run_pool.sh#L17-L37)

## Where Pools Go Next

The pool directory `runs/<system>/<run_id>/conformation_pool/` with its `AF2_rMSA/`, `calvados/`, and `hps_ss/` subdirectories is the module's entire public surface — everything above converges into those DCD + PDB pairs. From here:

- Follow the CG simulation engines and backmapping internals in [Coarse-Grained MD and Backmapping](8-coarse-grained-md-and-backmapping).
- See how the pools are combined and reduced to seed structures in [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection).
- For end-to-end usage from FASTA to pool, return to [Running the Pipeline End to End](4-running-the-pipeline-end-to-end).
- To add a fourth generator backend, the dispatch pattern to extend is documented in [Extending Generators and Force Fields](21-extending-generators-and-force-fields).
