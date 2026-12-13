

This page covers the complete lifecycle of preparing, simulating, and analyzing liquid–liquid phase separation (LLPS) condensate systems in HyresBuilder: packing hundreds of coarse-grained chains into a dense starting configuration with PACKMOL, assigning unique per-chain topology, running a periodic condensate simulation, and quantifying aggregation with the bundled clustering scripts.

## Where Packing Sits in the LLPS Workflow

A condensate simulation requires a dense, multi-copy starting configuration rather than a single dilute chain. HyresBuilder treats this as a four-stage pipeline: **monomer construction → coordinate packing → topology assignment → periodic simulation**, with a fifth post-processing stage for aggregation analysis. The repository provides two complementary packing paths — a hand-authored PACKMOL template for multi-copy droplets and a Python CLI for centering a single molecule — plus two generations of clustering/analysis scripts that consume the resulting trajectories.

```mermaid
flowchart TD
    A["Sequence / all-atom PDB"] --> B["CG monomer PDB<br/>pepbuilder / convert2cg"]
    B --> C{"Packing mode"}
    C -->|"Multi-copy droplet"| D["PACKMOL<br/>packmol.inp<br/>changechains + pbc"]
    C -->|"Single centered chain"| E["quick_pack.py<br/>fixed center + CRYST1"]
    D --> F["conf.pdb<br/>100 uniquely-chained copies"]
    E --> G["conf.pdb<br/>CRYST1 box line injected"]
    F --> H["genpsf<br/>segIDs P001...P100"]
    G --> H
    H --> I["run_latest.py<br/>-e NVT -b Lx Ly Lz"]
    I --> J["system.dcd trajectory"]
    J --> K["clustering_mda_v3.py<br/>aggr.dat"]
    J --> L["clustering_centering_density_v2.py<br/>recentered.xtc + aggr.dat<br/>+ density_profile.dat"]
```

Sources: [README.md](/README.md#L102-L107), [quick_pack.py](/scripts/quick_pack.py#L1-L12), [packmol.inp](/examples/packmol.inp#L1-L11)

## Prerequisites: A Condensate-Ready Monomer

Packing operates on a single coarse-grained monomer PDB, so the first step is always monomer preparation. For proteins this means building from sequence via `pepbuilder` (or `scripts/build.py`, which chains `Geometry.geometry` → `HyresBuilder.add_residue` calls and saves through Bio.PDB), or converting an all-atom structure via `convert2cg`. The critical constraint at this stage is **chain-ID hygiene**: the README explicitly warns to avoid duplicated chain IDs for adjacent chains, because psfgen-based PSF construction and downstream segment-based analysis assume each copy is independently addressable.

Sources: [build.py](/scripts/build.py#L1-L30), [README.md](/README.md#L28-L47), [README.md](/README.md#L102-L107)

## Path 1: Multi-Copy Droplet Packing with PACKMOL

The canonical condensate setup is `examples/packmol.inp`, a minimal PACKMOL deck that replicates one CG monomer into a dense cubic configuration. It packs **100 copies** of `monomer.pdb` inside a 1000 Å cube under periodic boundary conditions, and relies on the `changechains` directive — flagged in the README as specifically "useful when preparing phase separation simulation" — to assign a distinct chain ID to every copy. This is the recommended route for spherical-droplet and slab LLPS setups.

```text
tolerance 3.0                      # minimum inter-molecular atom distance (Å)
filetype pdb
output conf.pdb
pbc 1000.0 1000.0 1000.0           # periodic box: copies may straddle box edges

structure monomer.pdb
  number 100                       # 100 monomer copies
  changechains                     # unique chain ID per copy
  inside cube 0. 0. 0. 1000.       # placement region
end structure
```

| Directive | Value | Role in condensate packing |
|---|---|---|
| `tolerance` | 3.0 Å | Steric floor between atoms of different copies; lower it for denser packing |
| `pbc` | 1000×1000×1000 Å | Declares periodic geometry so PACKMOL allows copies to cross box faces |
| `number` | 100 | Copy count — the primary concentration-control knob |
| `changechains` | — | Prevents chain-ID collisions across copies (prerequisite for per-chain PSF segids) |
| `inside cube` | 0 0 0 → 1000 | Placement region; shrink for faster convergence |

Sources: [packmol.inp](/examples/packmol.inp#L1-L11), [README.md](/README.md#L102-L107)

## Path 2: Single-Molecule Centered Packing with quick_pack.py

`scripts/quick_pack.py` automates a different, narrower use case: placing **one** molecule at the geometric center of a periodic box. It generates a `pack.inp` on the fly (tolerance 2.0 Å, fixed random seed `1234567`, `randominitialpoint`), invokes `packmol < pack.inp` via `subprocess`, then post-processes `conf.pdb` by inserting a `CRYST1` record before the first `ATOM` line — encoding the orthorhombic cell so visualization and simulation tools inherit the box dimensions.

```bash
# box dimensions are given in NANOMETERS on the command line
python scripts/quick_pack.py conf.pdb 15 15 50
```

| Component | Behavior | Location |
|---|---|---|
| CLI arguments `x y z` | Nanometers, converted internally by `×10` to Ångströms | [quick_pack.py](/scripts/quick_pack.py#L48-L62) |
| `box_size = (args.x*10, ...)` | Unit conversion boundary (nm → Å) | [quick_pack.py](/scripts/quick_pack.py#L68-L69) |
| `center` + `fixed x/2 y/2 z/2 0. 0. 0.` | Rigid placement at box center, number = 1 | [quick_pack.py](/scripts/quick_pack.py#L24-L28) |
| `CRYST1` injection | Scans to first `ATOM` record, inserts cell line with 90° angles, `P 1` group | [quick_pack.py](/scripts/quick_pack.py#L74-L86) |

The key distinction between the two paths: PACKMOL multi-copy packing solves the *many-body steric* problem (copies must not overlap), while `quick_pack.py` solves the *centering* problem (a single chain positioned for a periodic box). Neither replaces the other.

Sources: [quick_pack.py](/scripts/quick_pack.py#L9-L30), [quick_pack.py](/scripts/quick_pack.py#L33-L45), [quick_pack.py](/scripts/quick_pack.py#L68-L89)

## Topology Assignment: genpsf and the Segment-ID Contract

A packed `conf.pdb` with 100 chains becomes analyzable only after `GenPsf.genpsf` assigns each copy a unique PSF segment ID following the convention `<type-prefix><hybrid-36 counter>`: protein chains receive `P001, P002, …`, RNA `R001…`, DNA `D001…`, ions `I001…`, metabolites `M001…`. Hybrid-36 encoding caps a single molecule type at **68,391 chains** before overflow — far above typical condensate sizes, but worth knowing for extreme systems. For replicated copies, the module also provides a fast in-memory PSF replication engine (`replicate_segment`) that clones a template segment's bonds/angles/dihedrals with per-copy atom-index offsets and fresh segids.

> [!TIP]
> **Segments are the molecular unit of all condensate analysis.** Every downstream script iterates `u.segments` to enumerate chains — the P###/R### segid contract produced here is precisely what lets the clustering scripts treat each packed copy as one aggregation unit. A PSF with duplicated segids silently corrupts every aggregation statistic.

Sources: [GenPsf.py](/HyresBuilder/GenPsf.py#L1-L60), [GenPsf.py](/HyresBuilder/GenPsf.py#L182-L200)

## From Packed Coordinates to a Periodic Simulation

Condensates are run as fixed-volume periodic systems: `python run_latest.py -e NVT -b 15 15 50 -s 150` sets up a slab condensate in a 15×15×50 nm orthorhombic box (the README's third example). Inside `utils.setup`, stage 2 of the seven-stage pipeline converts the `--box` argument into OpenMM box vectors — one value yields a cube, three values an orthorhombic cell — then applies them via `psf.setBox`, `top.setPeriodicBoxVectors`, and `system.setDefaultPeriodicBoxVectors` with `CutoffPeriodic` nonbonded handling (1.2 nm cutoff, 1.1 nm switch). Ensemble `non` selects `CutoffNonPeriodic` instead, and is rejected outright when Mg²⁺ charge scaling is requested, since Debye–Hückel electrostatics require a defined ionic solution under PBC.

| Setting | NPT | NVT (condensate default) | non |
|---|---|---|---|
| PBC box vectors | From `-b` (barostat rescales) | From `-b`, fixed | None |
| Nonbonded method | `CutoffPeriodic` | `CutoffPeriodic` | `CutoffNonPeriodic` |
| Barostat | `MonteCarloBarostat(1 atm, T, 25)` | Absent | Absent |
| Mg²⁺ allowed | Yes | Yes | No (hard error) |

Sources: [run_latest.py](/scripts/run_latest.py#L19-L30), [utils.py](/HyresBuilder/utils.py#L284-L304), [utils.py](/HyresBuilder/utils.py#L339-L349), [utils.py](/HyresBuilder/utils.py#L360-L378), [README.md](/README.md#L151-L158)

## Post-Run Analysis: Aggregation, Recentering, and Density

Two bundled scripts quantify condensate formation from the production trajectory (`conf.psf` + `system.xtc` inputs). They share the same algorithmic core — union-merge clustering of segments by contact — but differ sharply in PBC handling, parallelism, and output surface.

| Aspect | `clustering_mda_v3.py` | `clustering_centering_density_v2.py` |
|---|---|---|
| Clustering criterion | Minimum pairwise inter-segment distance (`distance_array`, min-image), **r = 6.0 Å** | cKDTree ball-tree CA-atom contacts, **r_cutoff = 8.0 Å** |
| CA subsampling | Full segments | Every `step`-th CA (default `step=1` in `__main__`) |
| PBC treatment | Minimum-image only | BFS unwrapping of clusters split across boundaries |
| Parallelism | `multiprocessing.Pool`, 20 jobs, per-frame map | Single-process, vectorized NumPy |
| Outputs | `aggr.dat` (frame, monomers, clusters, max size) | `aggr.dat` + `recentered.xtc` + `density_profile.dat` |
| Frame selection | Every `freq=100` frames | `start/stop/stride` slice (default stride 100) |

Sources: [clustering_mda_v3.py](/scripts/clustering_mda_v3.py#L1-L16), [clustering_centering_density_v2.py](/scripts/clustering_centering_density_v2.py#L1-L18)

### Aggregation Statistics (v3)

`aggr_cal` is the per-frame kernel: for every segment pair it computes the full cross distance array with `box=box` (minimum-image convention), merges groups when the minimum distance falls under `r_criterion = 6.0 Å`, then tallies monomers, distinct clusters, and the largest cluster size. Frames are distributed across a `Pool(20)` and results stream to `aggr.dat`. Because each worker re-seeds from the same initial `grps` array, the script is embarrassingly parallel — a good template for custom trajectory metrics.

Sources: [clustering_mda_v3.py](/scripts/clustering_mda_v3.py#L18-L48), [clustering_mda_v3.py](/scripts/clustering_mda_v3.py#L51-L78), [clustering_mda_v3.py](/scripts/clustering_mda_v3.py#L80-L86)

### Recentering and Radial Density (v2)

The v2 script implements a three-phase per-frame pipeline: **(1) contact clustering** via `cKDTree.query_ball_tree` with union-merge of group assignments; **(2) PBC-aware recentering**, where `unwrap_cluster` runs a BFS from a reference segment, accumulating minimum-image shift vectors so a droplet split across a box face is made contiguous, after which `recenter_frame` translates the unwrapped cluster's COM to the box center and wraps all atoms back inside; **(3) radial density**, histogramming all CA distances from the (now-centered) droplet center into `dr`-wide shells, converting counts to monomer concentrations in **millimolar** via shell volumes and Avogadro's number, and averaging over the last `n_frames_avg` frames. `r_max` is automatically capped at half the minimum box dimension.

```mermaid
flowchart LR
    A["Frame (wrapped)"] --> B["seg.wrap<br/>per segment"]
    B --> C["cKDTree contact merge<br/>r_cutoff 8 A"]
    C --> D["largest cluster"]
    D --> E["BFS unwrap<br/>accumulate shifts"]
    E --> F["COM to box center<br/>wrap into box"]
    F --> G["recentered.xtc"]
    F --> H["CA radial histogram<br/>mM shell concentrations"]
    H --> I["density_profile.dat<br/>avg over last 50 frames"]
    C --> J["aggr.dat<br/>frame, monomers,<br/>clusters, max size"]
```

> [!TIP]
> `calc_density` is **silently disabled** when `recenter=False` — a guard in `process_trajectory` downgrades the flag with a printed warning, because radial density is measured from the recentered droplet. If your `density_profile.dat` never appears, the `recenter` switch in the `__main__` block is the first thing to check.

Sources: [clustering_centering_density_v2.py](/scripts/clustering_centering_density_v2.py#L21-L92), [clustering_centering_density_v2.py](/scripts/clustering_centering_density_v2.py#L95-L198), [clustering_centering_density_v2.py](/scripts/clustering_centering_density_v2.py#L200-L255), [clustering_centering_density_v2.py](/scripts/clustering_centering_density_v2.py#L319-L321), [clustering_centering_density_v2.py](/scripts/clustering_centering_density_v2.py#L420-L461)

## Benchmark Condensate Systems

The repository ships PSF-only topology snapshots of two production LLPS systems used for performance benchmarking, plus the monomer reference: **GY23** (LLPS2, 29K beads) and **LAF1-RGG** (LLPS1, 105K beads). These serve as realistic sizing references when choosing copy counts and box dimensions for new condensate setups.

| System | Path | Beads | Throughput (OpenMM 8.2, GTX 2080Ti) |
|---|---|---|---|
| Monomer reference | `examples/benchmark_system/monomer/` | 800 | 13 µs/day |
| GY23 LLPS | `examples/benchmark_system/LLPS2/` | 29K | 1.5 µs/day |
| LAF1-RGG LLPS | `examples/benchmark_system/LLPS1/` | 105K | 550 ns/day |

The ~5× bead-count jump from GY23 to LAF1-RGG costs ~2.7× throughput — sub-linear scaling consistent with the neighbor-list-bounded nonbonded kernel — so box volume and copy count should be sized to the science (droplet vs. slab geometry) rather than maximized.

Sources: [README.md](/README.md#L160-L169), [benchmark_system](/examples/benchmark_system)

## Troubleshooting Guide

| Symptom | Root cause | Fix |
|---|---|---|
| PSF chains merged / clustering wrong | Adjacent chains share a chain ID in the packed PDB | Add `changechains` to the PACKMOL `structure` block; re-run genpsf |
| `aggr.dat` reports one giant cluster | PSF has duplicated segids so all copies count as one segment | Regenerate PSF with `genpsf`; verify `P###`/`R###` per copy |
| `density_profile.dat` missing | `calc_density=True` auto-downgraded when `recenter=False` | Set `recenter = True` in the v2 script's `__main__` block |
| `Error: Mg ion cannot be run in non-periodic system.` | `-m` combined with `-e non` | Use `NVT`/`NPT` (Debye–Hückel requires PBC) |
| `Error: You must provide either one or three values for box` | `--box` arity ≠ 1 or 3 | Pass one cubic value or three orthorhombic values (nm) |
| SegID overflow at extreme copy counts | hybrid-36 counter caps at 68,391 chains per molecule type | Reduce copies per type or split across molecule types |
| `packmol` command not found | PACKMOL not installed or not on `PATH` | Install PACKMOL; `quick_pack.py` shells out via `subprocess.run("packmol < pack.inp", shell=True)` |

Sources: [README.md](/README.md#L102-L107), [clustering_centering_density_v2.py](/scripts/clustering_centering_density_v2.py#L319-L321), [utils.py](/HyresBuilder/utils.py#L284-L298), [GenPsf.py](/HyresBuilder/GenPsf.py#L1-L60), [quick_pack.py](/scripts/quick_pack.py#L33-L45)

## Where to Go Next

The packing workflow connects to several adjacent capabilities in this documentation set:

- **Upstream**: build the CG monomer with [Peptide Building from Sequence](9-peptide-building-from-sequence) or convert an existing structure via [All-Atom to CG Conversion](11-all-atom-to-cg-conversion); understand segid assignment in depth in [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids).
- **Simulation stage**: the seven-stage construction invoked by `run_latest.py` is detailed in [System Setup Pipeline](19-system-setup-pipeline) and [Running Production MD](20-running-production-md); for dense packed configurations that minimize poorly, precede production with [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation).
- **Downstream analysis**: convert trajectories back toward atomistic detail with [Backmapping & Analysis Scripts](27-backmapping-and-analysis-scripts), or extract binding thermodynamics from condensed-phase simulations via [Umbrella Sampling Workflow](25-umbrella-sampling-workflow).
