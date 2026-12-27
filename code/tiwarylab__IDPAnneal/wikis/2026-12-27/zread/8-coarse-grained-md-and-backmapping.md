

The `cgmd` stage is the coarse-grained (CG) arm of IDPAnneal's conformational pool generation (Deep Dive, Module 1). It extends a single FASTA sequence into a nanosecond-scale CG trajectory — via **CALVADOS2** (OpenMM/CUDA) or **HPS-SS** (HOOMD-blue v2) — and then **backmaps** every CG frame to an all-atom ensemble with **cg2all**, producing the canonical deliverables `traj_AA.dcd` + `top_AA.pdb` that feed downstream clustering. This page dissects the orchestration logic, both CG engines, the shared backmapping pipeline, and the exact artifacts each branch writes into the run directory.

| Property | CALVADOS2 | HPS-SS |
|---|---|---|
| Selection key | `cgmd: calvados` | `cgmd: hps-ss` |
| Engine | OpenMM 8.4 (CUDA platform) | HOOMD-blue 2.9 (CPU mode) |
| CG model | One bead/residue, CALVADOS2 parameters | One bead/residue, Ashbaugh-Hatch + Yukawa + SS-aware bonded terms |
| Trajectory length | AUTO rule: ~70.7 ns (<150 res) or quadratic scaling | Fixed 300 ns (30M steps × ~10 fs) |
| Frames kept | 1000 (1010 recorded − 10 discarded) | 2000 (3000 recorded − 1000 discarded) |
| Output dir | `conformation_pool/calvados/` | `conformation_pool/hps_ss/` |
| Backmapping | cg2all `CalphaBasedModel` (shared) | cg2all `CalphaBasedModel` (shared) |

Sources: [README.md](conformation_pool_generation/README.md#L7-L16), [hps_ss/README.md](conformation_pool_generation/hps_ss/README.md#L1-L14), [install_cg.sh](conformation_pool_generation/install_cg.sh#L1-L41)

## Orchestration: How `run_pool.sh` Dispatches the CG Stage

The module orchestrator `run_pool.sh` accepts stages `colabfold | cgmd | all` and is the only entry point users invoke — either interactively or through `submit.sbatch` via the `--submit` flag, which lands the SLURM log inside `runs/<system>/<run_id>/conformation_pool/logs/`. Before any science runs, the script resolves the run spec (`run-spec` prints `FASTA<TAB>cgmd<TAB>NAME`), resolves the `run_id` (CLI > run file > `default`, `auto` → timestamp), and verifies that `init_run.sh` has already seeded `config/{colabfold,calvados,hpsss}.yaml` into the run directory. Each invoked config is snapshotted to `*.used.yaml` for reproducibility.

```mermaid
flowchart TD
    A["run_pool.sh RUN.yaml cgmd<br/>--run-id ID [--force]"] --> B{"run-spec:<br/>cgmd key"}
    B -->|"empty"| S["SKIP stage"]
    B -->|"calvados"| C["run_calvados"]
    B -->|"hps-ss"| H["run_hpsss"]
    B -->|"other"| E["ERROR exit 2"]
    C --> C1["make-calvados-input<br/>stage single_IDR scaffold"]
    C1 --> C2["prepare.py + write-calvados-config<br/>AUTO steps/wfreq"]
    C2 --> C3["NAME/run.py (OpenMM/CUDA)"]
    C3 --> C4["calvados-pre: discard+unwrap+CA rename"]
    H --> H1["run_hpsss.py (HOOMD v2)"]
    H1 --> H2["backmap_hpsss.py: discard+unwrap+CA topo"]
    C4 --> CG2["convert_cg2all<br/>--cg CalphaBasedModel --device cpu"]
    H2 --> CG2
    CG2 --> F["finalize-cg2all: verify traj_AA.dcd + top_AA.pdb"]
    F --> O{"STANDARDIZE=1?"}
    O -->|yes| A1["amber-standardize (+MINIMIZE)"]
    O -->|no| W["warn-downstream: stale-output check"]
    A1 --> W
```

Stage-level **collision safety** is enforced uniformly: a non-empty stage directory without `--force` halts with a warning (never a silent overwrite), while `--force` clears *only that stage's* outputs and afterwards warns that downstream directories (`clustering/`, `multitemp_aamd/`, …) may be stale — it never deletes them. This makes it safe to re-run `cgmd --force` after clustering has already consumed an older pool.

Sources: [run_pool.sh](conformation_pool_generation/run_pool.sh#L42-L95), [run_pool.sh](conformation_pool_generation/run_pool.sh#L220-L225), [helper.py](conformation_pool_generation/helper.py#L39-L70), [README.md](conformation_pool_generation/README.md#L52-L68)

## Branch 1: CALVADOS2

The CALVADOS branch wraps the upstream KULL-Centre `single_IDR` example. `make-calvados-input` copies the scaffolding (`prepare.py`, `residues_CALVADOS2.csv`) into the working dir and writes the sequence as `input/idr.fasta` with a header equal to the system name — the contract `prepare.py --name <name>` expects. The stock `prepare.py` then generates a per-sequence `config.yaml`, which `write-calvados-config` edits *in place, line by line*, injecting the SI physical parameters plus the simulation length derived from the **AUTO rule**; simulation is launched via `<name>/run.py --path <name>`.

The AUTO length rule (from the ColabCALVADOS convention, 10 fs timestep) ties trajectory length to chain size:

| Sequence length | Frame save interval `N_save` | Total `N_steps` | Physical length |
|---|---|---|---|
| `N_res < 150` | 7000 | 1010 × 7000 | ~70.7 ns |
| `N_res ≥ 150` | ⌈3×10⁻⁴ · N²⌉ × 1000 | 1010 × `N_save` | quadratic scaling |

All runs record **1010 frames** (`wfreq = N_save`); the first `discard_first_nframes = 10` are dropped downstream, yielding the standard 1000-frame pool regardless of chain length.

Sources: [helper.py](conformation_pool_generation/helper.py#L104-L125), [helper.py](conformation_pool_generation/helper.py#L128-L166), [run_pool.sh](conformation_pool_generation/run_pool.sh#L193-L204), [calvados.default.yaml](conformation_pool_generation/config/calvados.default.yaml#L1-L7)

After simulation, `calvados-pre` (`helper.py`) performs the pre-cg2all normalization: it loads the raw `<name>.dcd` against a synthesized CA-only topology, slices off the discard frames, makes molecules whole across periodic boundaries (`image_molecules` anchored on the single chain), centers coordinates, and superposes against frame 0 to emit `<name>_fixed_cg.pdb` + `<name>_cg.dcd`. Post-conversion, `clean-calvados` prunes the prepare/run scaffolding but deliberately *keeps the CG trajectory* (`<name>_cg.dcd`/`_cg.pdb`) alongside the all-atom deliverables, preserving provenance and enabling re-backmapping without re-simulating.

Sources: [helper.py](conformation_pool_generation/helper.py#L196-L236), [helper.py](conformation_pool_generation/helper.py#L322-L348), [run_pool.sh](conformation_pool_generation/run_pool.sh#L205-L213)

## Branch 2: HPS-SS — the HOOMD Engine

HPS-SS (Rizuan et al., JCIM 2022) is a HOOMD-blue port of the LAMMPS original: one bead per residue placed at the Cα position with a 3.8 Å virtual bond, hydropathy-scaled pairwise interactions, Yukawa electrostatics, and — its distinguishing feature — **sequence-dependent angle and dihedral potentials encoding secondary-structure propensity**. The engine (`run_hpsss.py`) is fully config-driven; nothing is hardcoded, and shared force-field construction lives in `hpsss_lib.py` so equilibration and production cannot drift apart.

```mermaid
stateDiagram-v2
    [*] --> BuildChain : build_single_chain()<br/>straight line along z, 3.8 Å spacing
    BuildChain --> FIRE : fire_steps > 0 (optional)
    BuildChain --> Equil : fire_steps = 0
    FIRE --> Equil : min.gsd
    state Equil {
        [*] --> BondsPairOnly : bonds + Ashbaugh-Hatch + Yukawa<br/>no angle/dihedral terms
    }
    Equil --> Carry : last short.gsd frame<br/>→ system.gsd, step reset to 0
    state Production {
        [*] --> FullFF : + two-basin angles<br/>+ seq-dependent dihedrals
        FullFF --> Logging : energy decomposition log<br/>every log_period
        FullFF --> RestartDump : restart_tmp1/tmp2.gsd<br/>phase-offset
        FullFF --> DCD : Production_dump.dcd<br/>every dump_period
    }
    DCD --> [*] : run_upto(prod_steps) = 30M ≈ 300 ns
```

The three-phase design is deliberate: the chain starts as a perfectly straight line, so equilibration runs **without** the secondary-structure bonded terms first (pair exclusions only 1-2/body) to relax it; production then activates the full force field (exclusions extended to 1-2/1-3/1-4/body) and swaps in table-based angle/dihedral potentials. The config comments are explicit that a too-short `equil_steps` can make production blow up with NaNs — keep it ~100,000 steps, or use `fire_steps` (e.g., 10,000 FIRE minimization) as a shorter alternative.

Sources: [hps_ss/README.md](conformation_pool_generation/hps_ss/README.md#L1-L14), [run_hpsss.py](conformation_pool_generation/hps_ss/run_hpsss.py#L30-L156), [hpsss.default.yaml](conformation_pool_generation/config/hpsss.default.yaml#L9-L24)

### Force-Field Internals (`hpsss_lib.py`)

Per-residue parameters come from `stats_module.dat` as `[mass, charge, sigma, lambda, eps_d]`. The pairwise and bonded terms compose as follows:

| Term | Function | Key parameters / behavior |
|---|---|---|
| Bond | harmonic | k=20, r₀=3.8 Å (all bonds type `'1'`) |
| Pair | `ashbaugh_pot` (table, width 1024) | LJ below 2^(1/6)·σ shifted by (1−λ)ε; λ-scaled LJ out to 4σ; λᵢⱼ = mean(λᵢ−0.08, λⱼ−0.08) — the `hps_shift` adjustment |
| Electrostatics | `hoomd.md.pair.yukawa` | ε = qᵢqⱼ × 4.150796 (kcal/mol·Å prefactor), κ=0.1 Å⁻¹, r_cut=35 Å |
| Angle | `bch_angle_pot` (table, width 1000) | Two-basin: helix (tα=1.6, k=106.4) vs. extended (tβ=2.27, k=26.3); basin depth `angle_e_alpha`=4.3 |
| Dihedral | `dihed_angle_pot` (table, per-type) | Alpha/beta double-well modulated by sequence-dependent ε_d |
| Integrator | Langevin | kT = T × 0.0019872067 kcal/mol/K; per-type γ = m / (damping_ps × 20.458…) |

The ε_d **mixing rule** propagates sequence information into dihedral preferences: each dihedral's ε_d is the average over the residues spanning it — three residues at the termini, four in the interior — and duplicate values are collapsed into a minimal set of HOOMD dihedral *types* so the table potentials are defined once per unique value.

> [!TIP]
> The dihedral-type collapse in `dihedral_types()` preserves first-seen ordering and uses 1-based type labels — when debugging force-field assignments, remember the typeid strings are indices into the collapsed `unique_eps_d` list, not raw parameter values.

Sources: [hpsss_lib.py](conformation_pool_generation/hps_ss/hpsss_lib.py#L14-L83), [hpsss_lib.py](conformation_pool_generation/hps_ss/hpsss_lib.py#L128-L184), [hpsss_lib.py](conformation_pool_generation/hps_ss/hpsss_lib.py#L186-L226)

### Timebase, Frames, and Restart Safety

With `dt = dt_factor × 0.020455814925` (dt_factor=10 → ~10 fs/step), `production_steps: 30,000,000` corresponds to 300 ns. Every production step is recorded at `dump_period=10000`, giving 3000 frames; `discard_first_nframes=1000` then drops the first 100 ns, keeping 2000 frames over the last 200 ns — mirroring CALVADOS's discard convention so both CG pools arrive at clustering with equilibrated tails. Crash resilience comes from **two staggered GSD restart dumps** (`restart_tmp1`/`restart_tmp2` at the same period but with `phase = 50 × restart_period`), guaranteeing a recent, complete frame exists no matter when a job dies. Energy decomposition is logged per component (`pair_table_energy`, `pair_yukawa_energy`, `angle_table_energy`, `dihedral_table_energy`, …), which is the primary diagnostic for detecting production instability.

> [!TIP]
> HPS-SS runs in `hoomd.context.initialize("--mode=cpu")` — the GPU requirement of this module comes only from CALVADOS/OpenMM and cg2all's environment check. That is why `submit.sbatch` probes the CUDA context against the *calvados* env, not the hpsss env.

Sources: [hps_ss/README.md](conformation_pool_generation/hps_ss/README.md#L40-L61), [run_hpsss.py](conformation_pool_generation/run_hpsss.py#L122-L156), [hpsss.default.yaml](conformation_pool_generation/config/hpsss.default.yaml#L26-L36), [submit.sbatch](conformation_pool_generation/submit.sbatch#L34-L38)

## The Shared Backmapping Pipeline

Both CG branches converge on an identical three-step backmapping contract: **normalize → convert → finalize**. Because CALVADOS and HPS-SS are both Cα-based one-bead models, the same cg2all checkpoint (`CalphaBasedModel.ckpt`, fetched from Zenodo at install time) reconstructs all-atom structure — heavy atoms plus hydrogens — from CG coordinates alone.

1. **Normalize** (`calvados-pre` for CALVADOS / `backmap_hpsss.py` for HPS-SS): discard leading frames, rebuild a topology where every atom is named `CA` (the name cg2all's `CalphaBasedModel` expects), unwrap periodic images (`image_molecules` with the chain anchored and `make_whole=True`), center, and superpose onto frame 0 so the fixed reference PDB has consistent orientation.
2. **Convert** (`convert_cg2all`): a single stock invocation — `-p <name>_fixed_cg.pdb -d <name>_cg.dcd -o traj_AA.dcd -opdb top_AA.pdb --cg CalphaBasedModel --device cpu` — performs the graph-neural-network reconstruction for every frame.
3. **Finalize** (`finalize-cg2all`): validates the pair exists and reports `n_frames`/`n_atoms` as the acceptance gate for the stage.

```mermaid
flowchart LR
    subgraph N ["Normalize"]
        R["Production DCD<br/>(3000 frames)"] --> D["discard first N frames"]
        D --> U["image_molecules<br/>make_whole + anchor chain"]
        U --> S["center + superpose frame 0"]
    end
    N --> O["*_cg.dcd + *_fixed_cg.pdb<br/>(CA-named topology)"]
    O --> CV["convert_cg2all<br/>CalphaBasedModel, device cpu"]
    CV --> AA["traj_AA.dcd + top_AA.pdb<br/>(all-atom ensemble)"]
    AA --> V["finalize-cg2all<br/>frame/atom count check"]
```

Note the device placement: cg2all's torch stack is installed CPU-only by design (`torch==2.1.0` from the CPU wheel index), so conversion cost is deterministic and does not contend with the GPU during CALVADOS runs.

Sources: [backmap_hpsss.py](conformation_pool_generation/hps_ss/backmap_hpsss.py#L24-L68), [helper.py](conformation_pool_generation/helper.py#L196-L236), [helper.py](conformation_pool_generation/helper.py#L383-L394), [run_pool.sh](conformation_pool_generation/run_pool.sh#L207-L213), [install_cg.sh](conformation_pool_generation/install_cg.sh#L15-L25)

## Output Artifacts and the Run-Directory Contract

Everything the `cgmd` stage produces lands under `runs/<system>/<run_id>/conformation_pool/{calvados,hps_ss}/`, and the pipeline contract (see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow)) treats `traj_AA.dcd` + `top_AA.pdb` as the only interface downstream modules may consume:

| Artifact | Branch | Role |
|---|---|---|
| `traj_AA.dcd` + `top_AA.pdb` | both | **Deliverable** — all-atom pool consumed by clustering |
| `<name>_cg.dcd` + `<name>_cg.pdb` | calvados | CG trajectory kept deliberately for provenance/re-backmap |
| `<name>_fixed_cg.pdb` | both | Normalized CA reference PDB fed to cg2all |
| `Production_dump.dcd` | hps-ss | Raw CG trajectory (pre-discard) |
| `start.gsd`, `short.gsd`, `system.gsd`, `restart_tmp*.gsd` | hps-ss | Phase checkpoints and crash-restart dumps |
| `Production.log` | hps-ss | Per-component energy decomposition |
| `calvados.used.yaml` / `hpsss.used.yaml` | both | Frozen config snapshot for reproducibility |

Sources: [README.md](conformation_pool_generation/README.md#L18-L23), [helper.py](conformation_pool_generation/helper.py#L322-L348), [hps_ss/README.md](conformation_pool_generation/hps_ss/README.md#L16-L27)

### Standardization Option: `STANDARDIZE=1` / `MINIMIZE=1`

With `STANDARDIZE=1`, every branch's output is re-topologized under **amber14** so the AF2 heavy-atom pool and the CG→cg2all all-atom pool end up with an *identical atom set, names, and order* — a prerequisite for mixing pools in clustering. Per frame, PDBFixer repairs missing heavy atoms (including terminal OXT), hydrogens are added at pH 7.0, and atoms are canonically re-ordered by `(residue index, atom name)`. `MINIMIZE=1` additionally energy-minimizes each frame (LangevinMiddleIntegrator, 300 K, NoCutoff, HBonds constraints) — off by default, so sampled geometry is preserved and only protonation is standardized.

Sources: [helper.py](conformation_pool_generation/helper.py#L239-L290), [run_pool.sh](conformation_pool_generation/run_pool.sh#L31-L36)

## Configuration Reference

Both branches are configured per run from files copied into `runs/<system>/<run_id>/config/` at run creation (full semantics in [Configuration Reference](18-configuration-reference)):

**`calvados.yaml`** (minimal — physical params only; simulation length is derived, not configured):

| Key | Default | Meaning |
|---|---|---|
| `temp` | 300.0 K | Simulation temperature |
| `ionic` | 0.15 | Ionic strength (M) for Debye screening |
| `pH` | 7.0 | Charge pattern via Henderson–Hasselbalch |
| `platform` | CUDA | OpenMM platform |
| `discard_first_nframes` | 10 | Leading frames dropped at `calvados-pre` |

**`hpsss.yaml`** (full engine control):

| Key | Default | Meaning |
|---|---|---|
| `temperature` | 300 K | Langevin bath temperature |
| `dt_factor` | 10 | dt = factor × 0.02045… → ~10 fs/step |
| `equil_steps` | 100000 | Relaxation **without** SS terms (keep substantial) |
| `fire_steps` | 0 | Optional FIRE minimization replacing some equilibration |
| `production_steps` | 30,000,000 | 300 ns at ~10 fs |
| `dump_period` / `log_period` / `restart_period` | 10000 | Output cadence (steps) |
| `discard_first_nframes` | 1000 | Leading frames dropped at backmap (first 100 ns) |
| `seed`, `box_pad`, `pair_epsilon`, `debye_kappa`, `r_cut`, `damping_ps`, `angle_e_alpha` | 12341, 50 Å, 0.2, 0.1, 35 Å, 1.0 ps, 4.3 | Model/box/Langevin parameters |

Sources: [calvados.default.yaml](conformation_pool_generation/config/calvados.default.yaml#L1-L7), [hpsss.default.yaml](conformation_pool_generation/config/hpsss.default.yaml#L1-L36), [README.md](conformation_pool_generation/README.md#L74-L79)

### Standalone Development Mode

Both engine steps can be driven manually, outside the orchestrator, using the installed environments directly — useful when iterating on the force field or configs:

```bash
# CG simulation (HOOMD v2 env)
$MAMBA_BIN run -p ../tools/hpsss/env python run_hpsss.py \
    --config ../config/hpsss.yaml --sequence <sequence.dat> --out-dir <dir>
# Backmapping preparation + conversion (cg2all env)
$MAMBA_BIN run -p ../tools/cg2all/env python backmap_hpsss.py \
    --sequence <sequence.dat> --dcd <dir>/Production_dump.dcd --out-dir <dir>
$MAMBA_BIN run -p ../tools/cg2all/env convert_cg2all \
    -p <dir>/hpsss_fixed_cg.pdb -d <dir>/hpsss_cg.dcd \
    -o <dir>/traj_AA.dcd -opdb <dir>/top_AA.pdb --cg CalphaBasedModel --device cpu
```

`backmap_hpsss.py` even prints the exact `convert_cg2all` command for the files it produced, so the hand-run path cannot diverge from the orchestrated one. For quick visual inspection of CG frames, `gsd2pdb.py` converts any GSD snapshot into a CA-bead PDB complete with CONECT bonds.

Sources: [hps_ss/README.md](conformation_pool_generation/hps_ss/README.md#L29-L38), [backmap_hpsss.py](conformation_pool_generation/hps_ss/backmap_hpsss.py#L66-L85), [gsd2pdb.py](conformation_pool_generation/hps_ss/gsd2pdb.py#L1-L30)

## Practical Guidance

Three operational facts matter most when running this stage on HPC. First, **the environments are deliberately split**: `install_cg.sh` builds CALVADOS (python 3.13, OpenMM 8.4 + CUDA, mdanalysis, mdtraj, pdbfixer), cg2all (python 3.10, CPU torch 2.1.0, dgl 1.1.3, e3nn 0.5.1 + Zenodo checkpoint), and HPS-SS (python 3.9, HOOMD 2.9.*, gsd 2.*) — all pip/conda, no container runtime — while ColabFold is isolated in `install_colabfold.sh` precisely so GPU-less or container-less clusters can still run the CG generators. Second, `submit.sbatch` refuses to burn hours on a broken node: it imports OpenMM under a CUDA context probe and writes a `.bad_node` marker with exit code 90 if the GPU is unusable, and it isolates micromamba's lockfile in a per-job `XDG_CACHE_HOME`. Third, re-running the stage is idempotent-by-refusal: outputs plus no `--force` → stop; the CG trajectory intermediates survive cleanup so backmapping can be repeated without re-simulation.

Sources: [install_cg.sh](conformation_pool_generation/install_cg.sh#L1-L41), [submit.sbatch](conformation_pool_generation/submit.sbatch#L26-L47), [helper.py](conformation_pool_generation/helper.py#L39-L53)

## Next Steps

The `traj_AA.dcd` + `top_AA.pdb` pools produced here — combined with the ColabFold branch — are consumed by [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection). To understand how these artifacts sit inside the broader run directory and pipeline data flow, see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow); for the full key inventory of every config file touched here, see [Configuration Reference](18-configuration-reference); for SLURM deployment details beyond `submit.sbatch`, see [HPC Deployment with SLURM](19-hpc-deployment-with-slurm). Note that the *other* backmapping capability in this repository — nearest-neighbour backmapping of generative-model samples in `generation_and_backmapping/` — is covered separately in [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping).