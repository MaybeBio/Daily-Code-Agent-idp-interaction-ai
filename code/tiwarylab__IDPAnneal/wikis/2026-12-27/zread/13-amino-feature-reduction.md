

The AMINO stage is the first of the three learning stages in module 4 (`learning_thermodynamics`). Its job is narrow and precise: take the hundreds of thousands of frames produced by the multi-temperature MD campaign and compress them into a **small, non-redundant set of order parameters** — a handful of Cα/Cβ pairwise distances that are maximally informative about the conformational landscape and minimally redundant with each other. Everything downstream (SPIB reaction coordinates, thermodynamic maps) consumes these order parameters, so this stage defines the feature vocabulary of the whole learned model. This page documents the stage's data flow, the vendored AMINO kernel (mutual-information clustering by Ravindra, Smith, and Tiwary), its configuration surface, its outputs, and the operational contract for running it on CPU.

Sources: [README.md](learning_thermodynamics/README.md#L1-L13), [run_amino.py](learning_thermodynamics/amino/run_amino.py#L1-L20)

## Stage Position and Component Map

Within the pipeline, AMINO reads module-3 MD output directly and writes into the run's `learning_thermodynamics/amino/` directory; SPIB then reads AMINO's outputs, and ThermoMaps reads SPIB's. The stage directory contains two layers: a **driver** (`run_amino.py` plus the shell/SLURM wrappers) and a **vendored algorithm package** (`learning_thermodynamics/amino/amino/`, imported as `amino`). The vendored package is extracted from `tiwarylab/af2rave` and is deliberately standalone — numpy, tqdm, and mdtraj only, so no full af2rave installation is required. An interactive companion, `amino_pipeline.ipynb`, mirrors the scripted pipeline; `run_amino.py`'s docstring states explicitly that the script "matches the IN notebook."

```mermaid
flowchart LR
    subgraph M3["Module 3 output"]
        TRJ["runs/&lt;sys&gt;/&lt;rid&gt;/multitemp_aamd/<br/>rep_i/T_temp/traj*.nc"]
    end
    subgraph STAGE["learning_thermodynamics/amino/ (CPU)"]
        DRV["run_amino.py<br/>discovery · featurization · CV filter<br/>COLVAR write · SPIB prep"]
        PKG["amino/ package (vendored)<br/>AMINO · find_ops · Colvar"]
    end
    subgraph OUT["runs/&lt;sys&gt;/&lt;rid&gt;/learning_thermodynamics/amino/"]
        DAT["i_T.dat (COLVAR)"]
        NPY["scaling + pkl + provenance"]
        SPIN["spib_inputs/*.npy"]
    end
    TRJ --> DRV --> PKG
    DRV --> DAT & NPY & SPIN
    SPIN --> SPIB["SPIB stage (page 14)"]
```

| Component | Path | Role |
|---|---|---|
| Pipeline driver | `learning_thermodynamics/amino/run_amino.py` | Discovery, featurization, CV filter, COLVAR I/O, AMINO invocation, pruning, SPIB prep |
| Vendored AMINO | `learning_thermodynamics/amino/amino/` (`wrapper.py`, `amino.py`, `colvar.py`) | MI-distance clustering kernel; PLUMED-style COLVAR handling |
| Shell orchestrator | `learning_thermodynamics/amino/run_amino.sh` | Run-file resolution, inline or `--submit` SLURM execution, config snapshotting |
| SLURM template | `learning_thermodynamics/amino/amino.sl` | 8 cores / 64 GB / medium QOS / 12 h; placeholders filled by the shell wrapper |
| Stage config | `learning_thermodynamics/config/amino.default.yaml` → per-run `config/amino.yaml` | Every tunable listed in the Configuration Reference below |
| Interactive twin | `learning_thermodynamics/amino/amino_pipeline.ipynb` | Notebook reference implementation of the same passes |

Sources: [\_\_init\_\_.py](learning_thermodynamics/amino/amino/__init__.py#L1-L6), [README.md](learning_thermodynamics/README.md#L7-L31), [run_amino.sh](learning_thermodynamics/amino/run_amino.sh#L1-L55), [amino.sl](learning_thermodynamics/amino/amino.sl#L1-L28)

## The Reduction Pipeline: Six Passes Over One Discovery

`run_amino.py` is structured around a single trajectory discovery followed by ordered passes. `discover()` walks `multitemp_aamd/rep_*/T_*/<traj_glob>`, parses the integer temperature from the directory name, and returns a `{temp: {rep_index: (rep_dir, [traj files])}}` map; a legacy fallback re-reads raw `traj[1-9]*.nc` segments with a loud warning if no joined training window exists. Trajectories are then loaded through `protein_subset_top()` (slice the per-rep topology to the `.nc` atom selection, default `"not water"`), made whole (`make_molecules_whole`), CA-superposed onto their own frame 0, and truncated to the frame budget (`keep_frames`, or `keep_ns × frames_per_ns` — the defaults assume 0.05 ns save intervals, i.e., 200 ns → 4000 frames).

```mermaid
flowchart TD
    A["1. discover(): rep_i / T_temp / traj*.nc"] --> B["2. load: protein slice · make whole · CA-superpose · frame cap"]
    B --> C["3. CV pass (STRIDED, ~cv_frames_per_traj)<br/>keep pairs with high coefficient of variation"]
    C --> D["4. write scaled COLVAR i_T.dat (ALL frames)"]
    D --> E["5. AMINO kernel → order parameters"]
    E --> F{"ignore_correlated_feats?"}
    F -- yes --> G["6a. Pearson |ρ| ≥ corr_threshold pruning"]
    F -- no --> H["6b. SPIB prep: spib_inputs/colvar_i_T.npy<br/>+ min/max/range + feature pkl"]
    G --> H
    H --> I["amino_summary.txt"]
```

The **feature space** is fixed before any reduction: `repr_atoms()` selects Cα atoms (or Cβ, falling back to Cα for glycine), and `dist_features()` builds all-pairs combinations and evaluates them with `md.compute_distances`. The first reduction — the **CV filter** — ranks every distance by its coefficient of variation `std/mean` pooled over all (center, temperature) blocks, computed on a strided subset (~`cv_frames_per_traj` frames per trajectory) so the ranking is cheap. Two modes exist: `cv_mode=target` auto-solves the cutoff so roughly `cv_target` features survive (the default, 500), while `cv_mode=threshold` applies a fixed `cv_threshold` that the config warns should be set only after inspecting the CV histogram in the picking notebook. The surviving pairs, their min/max scaling ranges, and their CV values are persisted immediately (`min_all.npy`, `max_all.npy`, `range_all.npy`, `coeffvar_selected_features.pkl`).

Sources: [run_amino.py](learning_thermodynamics/amino/run_amino.py#L53-L118), [run_amino.py](learning_thermodynamics/amino/run_amino.py#L123-L238), [amino.default.yaml](learning_thermodynamics/config/amino.default.yaml#L15-L35)

## The AMINO Kernel: Mutual-Information Distance Clustering

The kernel (`amino/amino.py`) treats each surviving feature as an **OrderParameter** — a name plus a trajectory normalized to unit standard deviation — and computes the dissimilarity between two order parameters as a normalized mutual information deficit over a `bins×bins` joint histogram: `d = max(0, 1 − I(X;Y)/H(X,Y))`, so identical variables give 0 and statistically independent ones give 1. `DistanceMatrix` memoizes every pairwise value in a `frozenset`-keyed dict; `initialize_distances` parallelizes the O(N²) evaluations with a `multiprocessing.Pool` sized from `os.sched_getaffinity(0)` — the job's actual core allocation rather than `mp.cpu_count()`, which on a shared node would massively oversubscribe the SLURM allocation.

> [!TIP]
> `os.sched_getaffinity(0)` vs `mp.cpu_count()` is a deliberate SLURM correctness fix: inside `sbatch -n 8`, `cpu_count()` reports the node's full core count while affinity reports the 8 cores the job owns. Replicating this pattern is mandatory for any parallel code you add to this repo.

Sources: [amino.py](learning_thermodynamics/amino/amino/amino.py#L1-L12), [amino.py](learning_thermodynamics/amino/amino/amino.py#L42-L160)

Reduction proper happens in two cooperating structures. `DissimilarityMatrix` maintains a working set of at most `size` order parameters chosen to maximize the **geometric mean of pairwise distances** (the paper's Eqn. 3): while the matrix has room it simply appends; once full, a new candidate is swapped in for the existing member whose removal most improves the product, using the prefix/suffix-product trick in `product_without_self` to compare swaps in O(N). Seeded with those representatives, `cluster()` runs a k-medoids-style loop (≤ 500 iterations): every order parameter is assigned to its nearest centroid in MI-distance space, then each cluster's centroid is recomputed as the member minimizing the summed squared distances — exactly the `distortion` metric — until the center set is stable.

```mermaid
flowchart TD
    OPS["OrderParameter f0..fK<br/>(std-normalized series)"] --> H2["2D histogram → bins×bins joint p(x,y)"]
    H2 --> MI["d(X,Y) = max(0, 1 − I(X;Y)/H(X,Y))"]
    MI --> MEMO["DistanceMatrix<br/>memoized, Pool-parallel"]
    MEMO --> GDM["DissimilarityMatrix(n)<br/>greedy geometric-mean swap-in (Eqn. 3)"]
    GDM --> CLUS["cluster(): k-medoids in MI space<br/>centroid = min Σd²"]
    CLUS --> DIST["distortion(n) = 1 + √Σd² for n = amino_n..1"]
    DIST --> JUMP["optimal n = argmax of D^(−dim/2) jumps,<br/>scanned for dim = 1..10 (largest n wins)"]
    JUMP --> SEL["selected order parameters f*_i"]
```

`find_ops()` orchestrates the model-order selection: for every candidate count `n` from `amino_n` down to 1 it builds a `DissimilarityMatrix(n)`, runs a full seed-and-cluster cycle, and records the distortion. The optimal cluster count is then chosen by scanning `distortion^(−dim/2)` difference arrays for `dim` in 1..10 and taking the argmax jump — repeating the scan over ten exponents and keeping the largest `num_ops` found makes the selection robust rather than sensitive to a single scaling choice. The `wrapper.AMINO` class exposes three entry points to this kernel — `from_file` (parse COLVAR files back), `from_colvar` (in-memory arrays, the default fast path), and `from_dm` (supply a precomputed distance matrix) — and its docstring quotes the kernel's cost as **O(N²·M)** with N order parameters and M data points, which is why the CV filter and the parallel DM construction matter so much for runtime.

Sources: [amino.py](learning_thermodynamics/amino/amino/amino.py#L163-L259), [amino.py](learning_thermodynamics/amino/amino/amino.py#L263-L324), [amino.py](learning_thermodynamics/amino/amino/amino.py#L328-L425), [wrapper.py](learning_thermodynamics/amino/amino/wrapper.py#L22-L101)

## How the Stage Drives the Kernel

`run_amino.py` prefers the in-memory path: the scaled blocks written to COLVAR `.dat` files are retained (`scaled_blocks`), and `AMINO.from_colvar` receives a single `Colvar` whose `data` is the transposed concatenation `(features, frames)`. Setting `amino_from_file: true` switches to the original path — `AMINO.from_file` parses the written `.dat` files back through `Colvar.read`, which understands the `#! FIELDS` PLUMED-style header — "kept for comparison," per the code comment. Selected order parameters are mapped back to residue pairs via `amino_sel = {fn: {"pair": ...}}`, using the `f<i>` naming convention from the CV pass.

> [!TIP]
> Before returning, the driver writes `amino_provenance.json` recording exactly how the feature indices were produced (topology file, atom selection, `atom_type`, `make_molecules_whole`, `superpose: own_frame_0`). The comment is explicit: `build_reference.py --project-spib` and any downstream consumer must reproduce this featurization bit-for-bit, because a different topology reorders atoms and a different superposition changes long-range distances — treat this file as a hard interface contract, not metadata.

Sources: [run_amino.py](learning_thermodynamics/amino/run_amino.py#L240-L290), [colvar.py](learning_thermodynamics/amino/amino/colvar.py#L23-L66)

After the kernel, an **optional correlation pruning** pass (`ignore_correlated_feats`) recomputes distances over only the selected pairs, builds the absolute Pearson correlation matrix, and greedily drops any order parameter correlated above `corr_threshold` (default 0.9) with an earlier-kept one — useful when AMINO's MI clustering still leaves near-collinear coordinates. Finally the **SPIB prep** pass writes the handoff bundle to `spib_inputs/`: fresh min/max/range scaling recomputed over the final pair set, `amino_selected_features.pkl` (name → residue pair), and one scaled `colvar_<i>_<T>.npy` per (center, temperature) trajectory. A text `amino_summary.txt` closes the run with the temperature/center lists, CV threshold, feature counts before and after pruning.

| Output artifact | Producer | Consumed by |
|---|---|---|
| `<i>_<T>.dat` (scaled, all frames) | COLVAR write pass | AMINO kernel (via `from_file` path); human inspection |
| `min_all/max_all/range_all.npy` | CV pass | Reproducible scaling of the full feature set |
| `coeffvar_selected_features.pkl` | CV pass | Pair provenance for the CV-filtered features |
| `amino_provenance.json` | post-kernel | `build_reference.py --project-spib`, any re-featurization |
| `spib_inputs/colvar_<i>_<T>.npy`, scaling `.npy`, `amino_selected_features.pkl` | SPIB prep pass | SPIB stage (next page) |
| `amino_summary.txt`, `amino.used.yaml` | driver / `record_config` | Run audit trail (reproducibility snapshot) |

Sources: [run_amino.py](learning_thermodynamics/amino/run_amino.py#L292-L344), [README.md](learning_thermodynamics/README.md#L23-L31)

## Configuration Reference

The stage reads `runs/<system>/<run_id>/config/amino.yaml`, a working copy created from `amino.default.yaml` at first use; `run_amino.sh` snapshots whatever config actually produced the outputs as `amino.used.yaml`. Keys fall into five groups; `data_dir` and `out_dir` are required either in the file or via `--mt-dir`/`--out-dir`.

| Group | Key | Default / Effect |
|---|---|---|
| Data location | `data_dir`, `out_dir`, `temps` | Module-3 input and output roots; `temps` subsets discovered `T_*` dirs (omit → all) |
| Data layout | `temp_glob`, `topology`, `traj_glob`, `selection` | `T_*`, `system.gro`, `traj_train.nc` (falls back to raw segments), `"not water"` — adapt for older `openmm_*` layouts |
| Frame budget | `keep_frames` (or `keep_ns` × `frames_per_ns`), `cv_frames_per_traj`, `cache_trajs` | 4000 frames (200 ns × 20/ns); CV pass strided to ~2000/traj; caching on |
| Features + CV | `atom_type` (`CA`\|`CB`), `cv_mode` (`target`\|`threshold`), `cv_target`, `cv_threshold` | CA pairs; target mode auto-tunes to ~500 features; fixed threshold only after histogram inspection |
| AMINO kernel | `amino_n`, `amino_bins`, `amino_kde_bandwidth`, `amino_from_file` | 100 max order parameters (may select fewer); 50 bins; 0.02 bandwidth; file-parse path off |
| Correlation pruning | `ignore_correlated_feats`, `corr_threshold` | Off; drop when \|ρ\| ≥ 0.9 |

Note that `amino_kde_bandwidth` is accepted by the driver but the vendored kernel is the histogram-based estimator — `_compute_pair` builds a `np.histogram2d` joint probability with `amino_bins` bins, so bins, not bandwidth, control the MI resolution in this build.

Sources: [amino.default.yaml](learning_thermodynamics/config/amino.default.yaml#L1-L45), [CONFIG.md](CONFIG.md#L147-L178), [amino.py](learning_thermodynamics/amino/amino/amino.py#L109-L127)

## Running the Stage: Inline, SLURM, and Performance Levers

`run_amino.sh <run.yaml> [--run-id ID] [--submit]` resolves the system name, run id, and per-run paths through `helper.py run-spec` / `resolve-run-id`, requires the run to have been initialized (it fails fast if `config/amino.yaml` or `multitemp_aamd/` is missing), snapshots the config, and then either runs `run_amino.py` inline or renders the `__MM__`/`__AMINO_ENV__`/`__MT_DIR__`/`__OUT_DIR__`/`__CFG__`/`__AMINO_PY__` placeholders of `amino.sl` into the output directory and `sbatch`s it from there (logs land in `$OUT/slurm.out`). Unlike SPIB, AMINO runs inline by default; the SLURM profile requests 8 cores and 64 GB on the `medium` QOS with a 12-hour wallclock, and the README notes the `default` QOS caps at 4 cores. Everything in this stage is CPU-bound — trajectory I/O, the CV pass, the distortion matrix, and the MI estimates all run in the shared `idp-env` built by `learning_thermodynamics/install.sh` (mdtraj/scikit-learn stack); no GPU is touched until SPIB and TM training.

```mermaid
flowchart LR
    R["run_amino.sh system.yaml"] --> RES["helper.py: run-spec + resolve-run-id<br/>→ runs/sys/rid/"]
    RES --> CHK{"config/amino.yaml<br/>and multitemp_aamd/ exist?"}
    CHK -- no --> ERR["ERROR: init_run.sh first / run module 3 first"]
    CHK -- yes --> SNAP["record_config → amino.used.yaml"]
    SNAP --> MODE{"--submit?"}
    MODE -- inline --> PY["micromamba run idp-env python run_amino.py"]
    MODE -- submit --> SL["render amino.sl placeholders → sbatch from OUT"]
```

Two performance levers dominate. First, **trajectory caching**: the driver makes five passes over the same trajectories (CV filter, COLVAR write, correlation pruning, SPIB scaling, SPIB colvars), and `cache_trajs: true` (default) holds them in memory — roughly 2 GB for 60 trajectories of 4000 frames — so the disk is read once; set it to `false` when memory is tight and accept re-reads. Second, **DM parallelism**: the README identifies the dissimilarity matrix as the bulk of AMINO's runtime and confirms it is sized from the job's CPU allocation, which is why the SLURM template asks for 8 cores. The kernel's own O(N²·M) cost also explains the CV filter's design: cutting the feature count to ~500 before the kernel runs, and the CV pass itself to ~2000 strided frames per trajectory, keeps the quadratic term tractable.

Sources: [run_amino.sh](learning_thermodynamics/amino/run_amino.sh#L10-L55), [amino.sl](learning_thermodynamics/amino/amino.sl#L1-L28), [README.md](learning_thermodynamics/README.md#L41-L63), [install.sh](learning_thermodynamics/install.sh#L1-L12)

## Where to Go Next

AMINO's output is the input contract of the next stage: `spib_inputs/` scaling arrays, the `amino_selected_features.pkl` name→pair map, and per-trajectory scaled colvars feed directly into SPIB, which learns the reaction coordinate and metastable states from these order parameters (see [SPIB Reaction Coordinates and Metastable States](14-spib-reaction-coordinates-and-metastable-states)). For the data-layout expectations that `discover()` encodes — how module 3's `rep_i/T_temp/traj_train.nc` tree and the training-window joins are produced — see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow) and [Restart-Safe Production and MD Engines](12-restart-safe-production-and-md-engines). The full key-by-key configuration surface, including the default/working-copy/`used.yaml` snapshot protocol, is consolidated in [Configuration Reference](18-configuration-reference), and the SLURM mechanics (`--submit`, QOS sizing, per-job micromamba caches) in [HPC Deployment with SLURM](19-hpc-deployment-with-slurm).
