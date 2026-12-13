

This page documents the three post-production utilities in the `scripts/` directory that operate on **finished HyRes trajectories**: `backmap_traj.py` reconstructs all-atom resolution from coarse-grained output, while `clustering_mda_v3.py` and `clustering_centering_density_v2.py` quantify LLPS condensate behavior via aggregation statistics and radial density profiles. These scripts consume the `conf.psf` / `conf.pdb` / `system.xtc` artifacts produced by the simulation runners (see [Running Production MD](20-running-production-md)), and are distinct from the trajectory *production* machinery, the PMF computation chain ([WHAM PMF Computation](26-wham-pmf-computation)), and the initial condensate packing step ([LLPS Condensate Packing](28-llps-condensate-packing)).

Sources: [backmap_traj.py](scripts/backmap_traj.py#L1-L141), [clustering_mda_v3.py](scripts/clustering_mda_v3.py#L1-L87), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L1-L462)

## Position in the Simulation Lifecycle

To understand where these scripts sit, it helps to see the full lifecycle: the HyRes builder produces a CG system ([System Setup Pipeline](19-system-setup-pipeline)), a runner script such as `scripts/run_latest.py` generates the production trajectory with a default write frequency of 25,000 steps (`traj_freq = 25000`, [run_latest.py](scripts/run_latest.py#L38-L86)), and only then do the scripts on this page take over. The analysis scripts read the CG trajectory directly; the backmapping script is the bridge to atomistic refinement, producing files suitable for downstream tools outside this repository.

The following diagram shows the data flow — solid arrows are files produced inside the repo's workflow, and the dashed arrow is the neural-network backmapping performed by the external `convert_cg2all` package:

```mermaid
flowchart TD
    A["HyresBuilder setup<br/>conf.psf + conf.pdb"] --> B["run_latest.py<br/>production MD"]
    B --> C["system.xtc<br/>CG trajectory"]
    C --> D["clustering_mda_v3.py"]
    C --> E["clustering_centering_density_v2.py"]
    D --> F["aggr.dat<br/>(monomer / cluster / max)"]
    E --> G["aggr.dat<br/>recentered.xtc<br/>density_profile.dat"]
    C --> H["backmap_traj.py"]
    H -.->|convert_cg2all<br/>neural backmapper| I["aa.xtc + conf_aa.psf<br/>all-atom trajectory"]
```

The three scripts divide responsibilities as follows:

| Script | Input | Core Function | Primary Output |
|---|---|---|---|
| `backmap_traj.py` | CG `conf.psf`, `conf.pdb`, `system.xtc` | Chunked, Slurm-parallel CG→all-atom reconstruction | `aa.xtc`, `conf_aa.psf`, `conf_aa.pdb` |
| `clustering_mda_v3.py` | `conf.psf`, `system.xtc` | Frame-parallel hierarchical clustering of chains | `aggr.dat` |
| `clustering_centering_density_v2.py` | `conf.psf`, `system.xtc` | Clustering + PBC recentering + radial density (mM) | `aggr.dat`, `recentered.xtc`, `density_profile.dat` |

Sources: [run_latest.py](scripts/run_latest.py#L38-L92), [backmap_traj.py](scripts/backmap_traj.py#L9-L17), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L424-L428)

## The CG→All-Atom Backmapping Pipeline

`backmap_traj.py` is a self-contained workflow script that converts a coarse-grained HyRes trajectory into an all-atom one using the **`convert_cg2all`** command-line tool (the `cg2all` machine-learning backmapper), orchestrated through MDAnalysis and `psfgen`. The script hardcodes its configuration block at the top: `top = "../conf.psf"`, `pdb0 = "../conf.pdb"`, `traj = "../system.xtc"`, `num = 10` chunks, and `nframe = 100` frames per chunk ([backmap_traj.py](scripts/backmap_traj.py#L12-L17)). All six stages run sequentially in one process, with the GPU-heavy backmapping steps delegated to Slurm via `srun` invocations on a `gpu-preempt` partition ([backmap_traj.py](scripts/backmap_traj.py#L46-L48)).

The complete pipeline proceeds through the stages below. The chunk-decimation stage is the performance keystone: rather than backmapping every frame of a long CG trajectory, the script computes a stride `step = int(total_frames/(num * nframe))` and slices each chunk as `u.trajectory[start:stop:step]`, so each of the 10 workers receives ~100 evenly decimated frames ([backmap_traj.py](scripts/backmap_traj.py#L29-L41)).

```mermaid
flowchart TD
    S0["Rename chain IDs<br/>cycling A, B across segments"] --> S1["Split trajectory into 10 chunks<br/>stride = total / (10 × 100)"]
    S1 --> S2["Backmap reference structures<br/>conf_aa.pdb (CG=BB)<br/>monomer_aa.pdb (CG=MC)"]
    S2 --> S3["Build conf_aa.psf via psfgen<br/>CHARMM36 topology, NTER/CTER"]
    S3 --> S4["Launch 10 parallel srun jobs<br/>convert_cg2all per chunk"]
    S4 --> S5["Recombine chunks → aa.xtc"]
    S5 --> S6["Delete intermediate chunk files"]
```

**Chain ID normalization.** Before any backmapping, the script loads `conf.pdb`, assigns chain IDs by cycling through `["A", "B"]` per segment, and rewrites the file as `conf.pdb` in the working directory — a prerequisite because `convert_cg2all` relies on chain identifiers to delimit molecules ([backmap_traj.py](scripts/backmap_traj.py#L19-L24)).

**Reference structure and PSF construction.** The script backmaps the full configuration with `--cg BB` and separately backmaps a `monomer.pdb` template with `--cg MC` ([backmap_traj.py](scripts/backmap_traj.py#L46-L70)). It then builds the all-atom PSF by reading a CHARMM36 protein topology (`top_all36_prot.rtf`), aliasing `HSE → HIS`, and adding one psfgen segment per CG segment of the original universe — each seeded from the same `monomer_aa.pdb` template with `NTER`/`CTER` termini and bond inference disabled ([backmap_traj.py](scripts/backmap_traj.py#L77-L83)). This approach assumes all segments are identical copies of the monomer, which holds for homomeric condensate systems built with the tooling described in [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids).

**Parallel chunk backmapping and recombination.** Ten `convert_cg2all` processes are launched with `subprocess.Popen` (each requesting 4 CPUs and 1 GPU), polled to completion with explicit error reporting per chunk, and finally concatenated frame-by-frame into `aa.xtc` using the all-atom PSF as topology ([backmap_traj.py](scripts/backmap_traj.py#L88-L130)). Intermediate `chunk_*.xtc` files are removed at the end ([backmap_traj.py](scripts/backmap_traj.py#L135-L138)).

The tunable parameters concentrate in the configuration block and the two `convert_cg2all` invocations:

| Parameter | Value | Role |
|---|---|---|
| `num` | 10 | Number of trajectory chunks / parallel GPU jobs |
| `nframe` | 100 | Target frames per chunk after decimation |
| `--cg BB` / `--cg MC` | per call | CG bead naming scheme passed to the backmapper |
| `--chain-break-cutoff` | 4 Å | Distance threshold for detecting chain discontinuities |
| `srun -c 4 -G 1` | per job | 4 CPU cores, 1 GPU per backmapping task |
| `first`/`last` termini | `NTER`/`CTER` | Charged termini applied to every AA segment |

> [!TIP]
> Notice the deliberate asymmetry in CG representations: the full reference structure is backmapped with `--cg BB` while the monomer template and trajectory chunks use `--cg MC` ([backmap_traj.py](scripts/backmap_traj.py#L52-L66), [backmap_traj.py](scripts/backmap_traj.py#L96-L102)). If you adapt this script to a different CG model, the `--cg` value must match your bead naming scheme, or the neural encoder will mis-map residues. Also note the hardcoded cluster path for `top_all36_prot.rtf` at [backmap_traj.py](scripts/backmap_traj.py#L78) — this must be repointed to your local CHARMM36 topology before the psfgen stage can run.

Sources: [backmap_traj.py](scripts/backmap_traj.py#L12-L41), [backmap_traj.py](scripts/backmap_traj.py#L46-L83), [backmap_traj.py](scripts/backmap_traj.py#L88-L141)

## Aggregation Statistics via Hierarchical Clustering

`clustering_mda_v3.py` answers the core LLPS question — *how many chains are in each condensate?* — with a frame-wise **single-linkage hierarchical clustering** on chain proximity. For each analyzed frame, the algorithm treats every PSF segment (i.e., every chain, as assigned during PSF generation, see [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids)) as an initial singleton group, then walks all pairs `(i, j)`: if the minimum inter-chain atom distance from `distances.distance_array` is ≤ `r_criterion`, group `j`'s members are relabeled into group `i` via `grps = np.where(grps == grp_j, grp_i, grps)` ([clustering_mda_v3.py](scripts/clustering_mda_v3.py#L18-L33)). This label-propagation pattern is functionally a union-find merge: by the end of the pairwise sweep, transitively connected chains share a common group label.

Three statistics are extracted per frame — monomer count, count of multi-chain clusters, and the largest cluster size — and written to `aggr.dat` as `frame  monomers  clusters  largest` ([clustering_mda_v3.py](scripts/clustering_mda_v3.py#L36-L48), [clustering_mda_v3.py](scripts/clustering_mda_v3.py#L80-L84)). Frames are sampled at interval `freq` and distributed across a `multiprocessing.Pool` of `n_jobs = 20` workers, making the analysis embarrassingly parallel over frames ([clustering_mda_v3.py](scripts/clustering_mda_v3.py#L69-L78)).

```mermaid
flowchart LR
    A["conf.psf + system.xtc"] --> B["Select atoms per segid<br/>one AtomGroup per chain"]
    B --> C["Per frame: init all chains<br/>as singleton groups"]
    C --> D{"min distance<br/>≤ r_criterion = 6 Å?"}
    D -->|yes| E["Merge labels<br/>np.where(grps == grp_j, grp_i, ...)"]
    D -->|no| F["skip pair"]
    E --> G["Count: monomers,<br/>clusters, max size"]
    F --> G
    G --> H["aggr.dat"]
```

The three user-adjustable constants encode the physics of the time axis:

| Parameter | Default | Meaning |
|---|---|---|
| `r_criterion` | 6.0 Å | Minimum inter-chain atom distance below which two chains count as aggregated |
| `freq` | 100 | Analyze every 100th frame |
| `time_step` | 0.04 ns | Comment-documented conversion: 5000 steps × 0.008 ps, matching `dt_prod = 0.008 ps` in [run_latest.py](scripts/run_latest.py#L34) |
| `n_jobs` | 20 | Multiprocessing worker count for frame-level parallelism |

Sources: [clustering_mda_v3.py](scripts/clustering_mda_v3.py#L18-L48), [clustering_mda_v3.py](scripts/clustering_mda_v3.py#L51-L87), [run_latest.py](scripts/run_latest.py#L34)

## Combined Clustering, Recentering, and Radial Density

`clustering_centering_density_v2.py` (dated Nov-2025, the newest of the three) supersedes simple aggregation counting with a **complete condensate characterization stack**: it clusters chains, unwraps the dominant cluster across periodic boundaries, recenters the droplet at the box center, and computes a radial monomer concentration profile in physical units (mM) ([clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L3-L8)). The workflow is modular — four composable functions plus an orchestrator — and its two boolean switches (`recenter`, `calc_density`) let you trade cost for output richness.

**Contact detection.** Clustering uses `scipy.spatial.cKDTree` pair trees with `query_ball_tree(r=r_cutoff)` rather than full distance matrices, and subsamples each chain to CA atoms (optionally strided via `grp_init(u, step=...)`) before the pairwise sweep ([clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L21-L32), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L55-L74)). The same label-propagation merge from v3 is applied, but the function additionally returns the **cluster membership lists** — the prerequisite for geometric post-processing.

**PBC unwrapping and recentering.** Because a condensate may straddle the periodic boundary, `unwrap_cluster` performs a **breadth-first search** from a seed segment: for each unvisited chain in the cluster, its center-of-mass offset from the reference chain is reduced to the minimum image, and per-chain shift vectors are accumulated transitively ([clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L94-L146)). `recenter_frame` then translates the unwrapped cluster's COM to the box center, applies the global shift to *all* atoms (solvent included), and re-wraps coordinates into `[0, L)` ([clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L149-L197)). This yields a trajectory where the droplet never drifts — the standard prerequisite for computing local structure.

**Radial density in physical units.** Once recentered, `calculate_radial_density` histograms CA-atom distances from the box center, converts raw counts to per-chain counts by dividing by a precomputed `ca_per_segment`, computes spherical-shell volumes `4/3·π(r₂³−r₁³)`, and converts number density to millimolar via `1 molecule/Å³ × (1e30 / 6.022e23) mM` ([clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L229-L255)). Profiles from the last `n_frames_avg` frames are averaged, with per-bin standard deviation, into `density_profile.dat` ([clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L399-L412)). The saturation plateau of this profile is the standard operational readout of the condensate concentration used to benchmark LLPS models.

```mermaid
flowchart TD
    A["Load conf.psf + system.xtc"] --> B["grp_init: CA AtomGroups<br/>per segment"]
    B --> C["Per frame: seg.wrap()"]
    C --> D["find_clusters_and_stats<br/>cKDTree contact sweep"]
    D --> E{recenter?}
    E -->|no| H["aggr.dat only"]
    E -->|yes| F["Pick largest cluster →<br/>BFS unwrap → shift COM<br/>to box center → rewrap"]
    F --> G["Write recentered.xtc"]
    G --> I{calc_density and<br/>frame ≥ n − n_frames_avg?}
    I -->|yes| J["Radial profile histogram<br/>→ mM"]
    I -->|no| H
    J --> K["density_profile.dat<br/>(mean ± std over last 50 frames)"]
```

The `__main__` block exposes the operating point of the script:

| Parameter | Default | Notes |
|---|---|---|
| `r_cutoff` | 8.0 Å | Cluster contact cutoff (cKDTree ball query) |
| `step` | 1 | CA-atom subsampling stride for clustering |
| `recenter` | `False` | Set `True` to emit `recentered.xtc` |
| `calc_density` | `False` | Requires `recenter=True`; enforced with a warning otherwise |
| `dr` | 2.0 Å | Radial bin width |
| `n_frames_avg` | 50 | Tail frames averaged for the density profile |
| `stride` | 100 | Frame processing stride |

> [!TIP]
> The two clustering scripts are **not interchangeable in output**: v3 uses `r_criterion = 6.0 Å` while v2 uses `r_cutoff = 8.0 Å` ([clustering_mda_v3.py](scripts/clustering_mda_v3.py#L52), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L431)), so absolute aggregation numbers will differ between the two. Additionally, v3 parallelizes *across frames* with a `Pool` while v2 processes frames sequentially in a single process ([clustering_mda_v3.py](scripts/clustering_mda_v3.py#L70-L78), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L336-L386)) — for very long trajectories where you only need statistics, v3 remains the faster option, whereas v2 is mandatory when you need recentered coordinates or density profiles.

Sources: [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L21-L91), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L94-L197), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L229-L255), [clustering_centering_density_v2.py](scripts/clustering_centering_density_v2.py#L420-L462)

## Outputs and Where They Lead

The scripts emit four artifact types that integrate with the rest of the documentation set. `aggr.dat` (frame, monomer count, cluster count, largest-cluster size) is the time-resolved condensate record used to judge equilibration and phase separation onset. `density_profile.dat` (radius in Å, concentration in mM, std) quantifies the condensate's saturation concentration. `recentered.xtc` provides drift-free CG coordinates for visualization or for conditioned analyses such as radial restraint construction (see [Positional & Domain Restraints](22-positional-and-domain-restraints)). Finally, the backmapped `aa.xtc` + `conf_aa.psf` pair exits the HyRes ecosystem entirely, feeding atomistic refinement pipelines that begin from the CG equilibrated state built here.

| Output | Producer | Consumer / Next Step |
|---|---|---|
| `aggr.dat` | Either clustering script | Equilibration diagnostics, aggregation kinetics |
| `density_profile.dat` | `clustering_centering_density_v2.py` | Condensate concentration vs. benchmarks |
| `recentered.xtc` | `clustering_centering_density_v2.py` | Visualization, radial analyses |
| `aa.xtc`, `conf_aa.psf`, `conf_aa.pdb` | `backmap_traj.py` | External all-atom refinement chains |

For the adjacent stages of the enhanced-sampling and analysis track, continue with [Umbrella Sampling Workflow](25-umbrella-sampling-workflow) and [WHAM PMF Computation](26-wham-pmf-computation) — which cover how interaction-restricted trajectories for PMF curves are produced — or proceed to [LLPS Condensate Packing](28-llps-condensate-packing) to see how the multi-chain condensate systems these scripts analyze are initially constructed.
