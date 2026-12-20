

This page explains how TOPO packs **many non-interacting copies of one chain** into a single OpenMM simulation — the mechanism behind `n_copies` in `md.ini`. It covers why the technique exists (GPU utilization and ensemble statistics), the exact physics-preserving guarantees that make the copies independent, the library primitives that implement replication and trajectory splitting, how the shared engine integrates them, and how to choose `n_copies` for your hardware. This is the explanation behind the hands-on Tutorial A.4; for run mechanics shared with single-chain runs see [Simulation Engine Internals](7-simulation-engine-internals).

## Why Replicate: Filling an Idle GPU

A coarse-grained protein is a tiny workload. The tutorial's demo system, `P0CX28`, is only **106 CA beads**; a modern GPU can integrate tens of thousands of particles per step at nearly the same wall-clock cost as a few hundred, so a single-chain run leaves the device almost idle. Packing `n_copies` independent chains into one `System` fills the device and turns one run into `n_copies` trajectories — exactly what studies that rely on many independent trajectories (folding rates, free-energy estimates, error bars) need.

The design deliberately contrasts with two other strategies:

| Strategy | Parallel units | Independence mechanism | Inter-copy physics | Typical use |
|---|---|---|---|---|
| **Multi-copy (this page)** | N chains in *one* OpenMM `System` | Suppressed inter-copy forces (`addInteractionGroup`) | None — truly separate ensembles | Ensemble statistics on one small GPU |
| One process per copy | N processes, N contexts | OS/process isolation | None | CPU clusters, embarrassingly parallel sweeps |
| Replica exchange (REMD) | N replicas with swaps | Temperature ladder + Monte Carlo swaps | None, but replicas *communicate* | Enhanced sampling of rugged landscapes |

Multi-copy wins when the per-step cost is dominated by GPU launch overhead rather than particle count: aggregate throughput rises until the device saturates, with **zero change to the physics** of any individual chain. The replica-exchange variants in the examples folder ([Replica Exchange Examples](28-replica-exchange-examples)) solve a different problem — they *exchange* information between copies.

Sources: [README.md](tutorials/A4_multicopy/README.md#L14-L21), [multichain.py](topo/utils/multichain.py#L1-L8), [parallel_tempering_scratch](examples/parallel_tempering_scratch/remd.py)

## The Independence Contract

"Non-interacting" is enforced structurally, not by hope. The replication code guarantees that copy *i* never feels copy *j* through two mechanisms: **(1)** bonded terms — bonds, angles, torsions — and constraints are duplicated per copy with atom-index offsets, so every copy carries its own internal force-field terms; and **(2)** every `CustomNonbondedForce` (the Yukawa electrostatics and the structure-based contact potential) is restricted to **intra-copy interactions** via OpenMM's `addInteractionGroup(group_k, group_k)`.

```mermaid
flowchart LR
    subgraph T["Template (single chain, n atoms)"]
        F1["HarmonicBondForce"] 
        F2["CustomAngleForce"]
        F3["Periodic/CustomTorsionForce"]
        F4["CustomNonbondedForce<br/>(contacts, Yukawa)"]
    end
    T -->|"duplicate per copy<br/>with index offset + c·n"| R["Replicated System<br/>n_copies × n atoms"]
    R --> B["copy k: bonded terms<br/>only among atoms k·n … (k+1)·n"]
    R --> NB["copy k: interaction group<br/>{k·n … (k+1)·n} × itself"]
    B & NB --> Z["Total energy = Σ per-copy energies<br/>(inter-copy coupling = 0)"]
```

One subtlety deserves precision: a direct verification evaluates the **freshly replicated starting configuration** (every copy an identical translate of the single chain) and checks that total potential energy equals exactly `N ×` the single-chain energy. This is a property of the *initial state* only — it certifies that no inter-copy term leaked in. Once dynamics start, each copy receives independent Langevin random forces and diverges, so the total energy is no longer `N ×` any single chain's energy. What *is* preserved at all times is strict force isolation, not energy proportionality.

> [!TIP]
> Copy *k* always occupies the **contiguous atom block `[k·n : (k+1)·n]`**. This invariant is what makes the combined trajectory trivially splittable later — the split code needs only arithmetic, not topology searches, to find each copy's atoms.

Sources: [README.md](tutorials/A4_multicopy/README.md#L23-L34), [multichain.py](topo/utils/multichain.py#L9-L25), [multichain.py](topo/utils/multichain.py#L160-L173)

## Core Primitives in `topo.utils.multichain`

All replication and splitting logic lives in one module, and every function is re-exported at package level so the public API is simply `topo.make_noninteracting_copies`, `topo.split_chains`, and friends. The composition is deliberate: one high-level convenience wrapper fans out to three focused functions, one per OpenMM object that must be replicated.

| Primitive | Signature (essentials) | Role |
|---|---|---|
| `make_noninteracting_copies` | `(system, topology, positions, n_copies, shift=5.0 nm)` | One-call wrapper returning `(full_system, full_topology, full_positions)` |
| `replicate_system_intra_only` | `(template_system, n_copies)` → `mm.System` | Duplicates particles, constraints, and every supported force with per-copy offsets |
| `replicate_topology` | `(template_topology, n_copies)` → `mm.app.Topology` | Rebuilds the topology N times → N chains |
| `replicate_positions` | `(template_positions, n_copies, shift)` | Stacks N coordinate blocks, translating copy *c* along **x** by `c × shift` |
| `split_indices` | `(n_atoms_single, n_copies)` | Returns the `[(k·n, (k+1)·n)]` block ranges |
| `split_chains` | `(combined_dcd, output_paths, chunk_size=1000, center=True)` | Inverse operation: streams the combined DCD into one DCD per copy |

```mermaid
flowchart TD
    A["topo.make_noninteracting_copies<br/>(system, topology, positions, N, shift)"] --> B["replicate_system_intra_only"]
    A --> C["replicate_topology"]
    A --> D["replicate_positions"]
    B --> E["mm.System with N copies,<br/>intra-copy-only forces"]
    C --> F["mm.app.Topology with N chains"]
    D --> G["positions: copy c shifted<br/>x += c · shift nm"]
    E & F & G --> H["(full_system, full_topology, full_positions)<br/>→ mm.app.Simulation"]
```

The `shift` (default 5.0 nm, configurable as `copy_shift` in `md.ini`) has **no physical effect** — since chains never interact, its value changes nothing about the ensemble. It exists purely to keep the initial structure tidy and easy to visualize: each copy starts in its own spatial region along x.

Sources: [multichain.py](topo/utils/multichain.py#L239-L253), [multichain.py](topo/utils/multichain.py#L215-L231), [multichain.py](topo/utils/multichain.py#L234-L236), [\_\_init\_\_.py](topo/__init__.py#L47-L51), [README.md](tutorials/A4_multicopy/README.md#L65-L68)

## How Each Force Type Is Replicated

`replicate_system_intra_only` rebuilds each force object from scratch rather than deep-copying the template system. For every supported force type it re-opens a fresh force, re-attaches metadata (name, force group, periodic flag), then replays every term with atom indices shifted by `off = c·n` for copy `c`:

| Force type | Replication behavior | Notes |
|---|---|---|
| `HarmonicBondForce` | Every bond re-added per copy with offset indices | Covers covalent CA–CA bonds |
| `CustomAngleForce` | Energy function + per-angle/global parameters replayed, angles offset | Gaussian angle potential |
| `PeriodicTorsionForce` | Torsions replayed per copy | Periodic backbone terms |
| `CustomTorsionForce` | Energy function + parameters replayed, torsions offset | Gaussian torsion potential |
| `CustomNonbondedForce` | Full fidelity: energy function, global & per-particle parameters, **deep-copied tabulated functions**, cutoff/switching/long-range-correction settings, per-particle parameter blocks, exclusions, then interaction groups | Contacts + electrostatics |
| `CMMotionRemover` | **Skipped** — it is global by nature; the caller re-adds one to the full system if wanted | See configuration section below |
| Anything else | Raises `NotImplementedError` naming the force type | Fail loudly rather than silently drop physics |

The `CustomNonbondedForce` branch is the correctness-critical one, and its interaction-group handling has two cases:

1. **Unclaimed force** (no interaction groups): the replicator assigns each copy a blanket group `{copy_k} × {copy_k}`, so copy interactions are restricted to self.
2. **Claimed force** (groups already set by the model builder — e.g., the contact force restricted to `{folded} × {folded}`, or the Ashbaugh-Hatch force confined to IDR-involving pairs): the replicator reproduces *those exact groups* per copy with the index offset, preserving the builder's partition.

> [!TIP]
> The two-case logic prevents a silent physics bug: asserting a blanket `{copy}×{copy}` group over an already-partitioned force would take the *union* of pair sets and re-admit exactly the pairs each force was designed to exclude — double-counting them across two forces with **no error raised**. The blanket fallback is correct only for forces nobody has claimed.

Sources: [multichain.py](topo/utils/multichain.py#L33-L49), [multichain.py](topo/utils/multichain.py#L57-L101), [multichain.py](topo/utils/multichain.py#L132-L188), [multichain.py](topo/utils/multichain.py#L160-L180)

## Integration with the Simulation Engine

Multi-copy support is **not** a separate runner. Tutorials A.1–A.3 and A.4 all call the same packaged runner (`topo-mdrun -f md.ini` or `python -m topo.mdrun`); the only difference is one config key. The replication hook is a single conditional inside `topo.engine.build_system`, inserted right after the single-chain model is built:

```python
cgModel = topo.models.buildCoarseGrainModel(cfg.pdb_file, **cfg.build_kwargs())

if cfg.n_copies > 1:
    system, topology, positions = topo.make_noninteracting_copies(
        cgModel.system, cgModel.topology, cgModel.positions,
        n_copies=cfg.n_copies, shift=cfg.copy_shift * unit.nanometer)
else:
    system, topology, positions = cgModel.system, cgModel.topology, cgModel.positions
# ... everything downstream runs on (system, topology, positions) unchanged ...
```

```mermaid
flowchart TD
    A["read_simulation_config(md.ini)<br/>n_copies, copy_shift parsed"] --> B["engine.build_system(cfg)"]
    B --> C["buildCoarseGrainModel(pdb, ...)"]
    C --> D{"cfg.n_copies > 1?"}
    D -- "yes (default 1 = no)" --> E["make_noninteracting_copies<br/>shift = copy_shift · nm"]
    D -- "no" --> F["use single-chain objects"]
    E & F --> G["dump traj.psf (single-chain topology)"]
    G --> H{"n_copies > 1?"}
    H -- "yes" --> I["parmed → traj_multi.psf<br/>(matches combined DCD)"]
    H -- "no" --> J
    I --> J["add CMMotionRemover<br/>only if nstcomm explicitly set"]
    J --> K["engine.setup_simulation → protocol → traj.dcd (all copies)"]
```

The engine also respects two multi-copy-specific details during setup. First, output naming: the **single-chain** PSF is always written as `<outname>.psf`; a multi-copy run additionally writes `<outname>_multi.psf` describing the full replicated system, which matches the combined DCD's atom count. Second, starting coordinates are used **as-is** — `setup_simulation` deliberately performs no automatic translation into the positive octant, because such a shift would corrupt carefully placed layouts, explicitly including multi-copy arrangements (and ribosome/translation geometries).

Sources: [engine.py](topo/engine.py#L50-L91), [engine.py](topo/engine.py#L61-L67), [engine.py](topo/engine.py#L81-L89), [engine.py](topo/engine.py#L149-L156), [mdrun.py](topo/mdrun/mdrun.py#L10-L13), [README.md](tutorials/A4_multicopy/README.md#L48-L63)

## Configuration: `md.ini` Keys

Everything is controlled from the flat INI file parsed by `read_simulation_config` into `SimulationConfig` (full key reference: [md.ini Configuration Reference](11-md-ini-configuration-reference)). Defaults live on the dataclass: `n_copies = 1` (single chain), `copy_shift = 5.0` nm.

| Key | Default | Effect |
|---|---|---|
| `n_copies` | `1` | Number of independent, non-interacting chains replicated into one run. `> 1` triggers the engine's replication branch |
| `copy_shift` | `5.0` nm | x-translation between consecutive copies at t=0. Cosmetics only — no effect on physics |
| `device` / `ppn` | `CPU` / `1` | GPU runs go through the CUDA platform (mixed precision, device 0); CPU runs use `ppn` threads |
| `nstcomm` | unset → **off** | COM-motion removal frequency. Must stay unset for multi-copy runs (see below) |
| `pbc` | `no` | With `pbc = no`, shifted copies occupy distinct spatial regions. If enabled, size the box to hold all shifted copies |

The `nstcomm` default deserves its own explanation. Center-of-mass motion removal is a *global* force spanning the entire system — applying it to a multi-copy system would couple the drift of otherwise independent chains into one shared constraint, breaking exactly the independence the design establishes. Hence the engine adds `CMMotionRemover` **only** when `nstcomm` is explicitly set, and the tutorial config deliberately leaves it unset with a comment explaining why.

```ini
# ---- multi-copy replication ----
n_copies = 10          ; number of independent, non-interacting chains in one run
copy_shift = 5.0       ; nm, x-translation between copies at the start

device = GPU           ; the point of the tutorial: fill the device
ppn = 4
```

Sources: [config.py](topo/utils/config.py#L121-L125), [config.py](topo/utils/config.py#L57-L61), [config.py](topo/utils/config.py#L204-L218), [engine.py](topo/engine.py#L85-L89), [md.ini](tutorials/A4_multicopy/md.ini#L26-L29), [md.ini](tutorials/A4_multicopy/md.ini#L36-L48), [README.md](tutorials/A4_multicopy/README.md#L115-L119)

## Splitting the Combined Trajectory

The run writes **one** combined `traj/traj.dcd` containing all `n_copies` chains. Because copy *k* is the contiguous block `[k·n : (k+1)·n]`, splitting is a pure slicing operation — implemented in `topo.split_chains` and exposed as the CLI `python -m topo.utils.multichain`:

```mermaid
flowchart LR
    subgraph F["One frame of traj.dcd (n_copies · n atoms)"]
        direction LR
        A0["copy 0<br/>atoms 0 … n−1"]
        A1["copy 1<br/>atoms n … 2n−1"]
        AD["…"]
        AK["copy N−1<br/>atoms (N−1)·n … N·n−1"]
    end
    A0 --> S0["traj_0.dcd"]
    A1 --> S1["traj_1.dcd"]
    AK --> SK["traj_N−1.dcd"]
```

```bash
python -m topo.utils.multichain -f traj/traj.dcd -tp traj/traj.psf -o traj --outname traj
```

Three design points make this robust at scale:

- **Memory-bounded streaming.** The combined DCD is read in chunks (`chunk_size = 1000` frames by default) and each chunk is written straight to the per-copy files, so peak memory is `chunk_size × n_atoms × 3` floats *regardless of trajectory length*. A combined DCD far too large for RAM splits fine in a single pass.
- **Flexible copy-count inference.** Pass `-n 10` explicitly, or pass the single-chain PSF with `-tp` and let the tool infer `n_copies` from `total_atoms / atoms_per_copy` (validated for divisibility).
- **Per-frame recentering.** By default each copy is translated to its own center of geometry per frame, removing the cosmetic `copy_shift` offset; pass `--no-center` to keep raw coordinates.

The tutorial folder also ships `split_chains.py`, a thin wrapper that reads paths straight from the `md.ini` used for the run and calls the same `topo.split_chains` routine. Each output `traj_{k}.dcd` then loads as an ordinary single-chain trajectory against the single-chain PSF:

```python
import MDAnalysis as mda
u = mda.Universe("traj/traj.psf", "traj/traj_0.dcd")
# RMSD, Q, Rg, ... per independent trajectory
```

Sources: [multichain.py](topo/utils/multichain.py#L256-L331), [multichain.py](topo/utils/multichain.py#L334-L378), [split_chains.py](tutorials/A4_multicopy/split_chains.py#L1-L36), [README.md](tutorials/A4_multicopy/README.md#L93-L106)

## Performance: Choosing `n_copies`

The tutorial includes a benchmark sweeping `n_copies` from 1 to 2048 on a 360-residue chain across five GPU models (T4, P100, V100, A40, A100), three replicates per point:

![Single-GPU throughput vs n_copies across five GPU models](https://github.com/vuqv/topo/blob/main/tutorials/A4_multicopy/img/360_RES.png?raw=true)

Reading the four panels: **(a)** aggregate throughput (summed µs/day) climbs steeply as copies fill the device, then saturates — the plateau height and the copy count needed to reach it are card-dependent (A100 scales to ~260 µs/day near 512 copies; T4/P100 saturate near 50–70 µs/day by ~64 copies). **(b)** per-chain rate falls monotonically — each individual trajectory progresses more slowly as the fixed GPU is shared. **(c)** GPU-hours for a fixed sampling budget (128 µs total) drops by more than an order of magnitude, bottoming out around 128–512 copies. **(d)** efficiency vs 1 copy reaches ~35–58× more sampling per GPU-hour on data-center cards at their optimum.

The practical recipe: pick `n_copies` near the **knee of panels (c)/(d)** for your card. Start at 10–50 small chains and increase until per-step time stops being flat — that is device saturation; beyond it, extra copies slow every trajectory for no aggregate gain and eventually hit GPU memory limits. The demo itself (10 copies, 5000 steps) finishes in seconds on CPU precisely so it runs anywhere — the real payoff is with `device = GPU`:

![10 independent copies evolving in one run](https://github.com/vuqv/topo/blob/main/tutorials/A4_multicopy/img/process.gif?raw=true)

Sources: [README.md](tutorials/A4_multicopy/README.md#L121-L137), [README.md](tutorials/A4_multicopy/README.md#L110-L113), [README.md](tutorials/A4_multicopy/README.md#L1-L13)

## Pitfalls and Troubleshooting

| Symptom / risk | Cause | Correct practice |
|---|---|---|
| Chains' drift becomes correlated; independence silently broken | `nstcomm` set on a multi-copy run — COM removal is a global force spanning all copies | Leave `nstcomm` unset for multi-copy runs; set it only for single-chain runs |
| `NotImplementedError: replicate_system_intra_only does not handle force type ...` | A custom force type outside the five supported classes is present in the template system | Add a replication branch for that force, or strip it before replicating |
| Copies interact after enabling PBC | Periodic box smaller than the full spread of `copy_shift × (n_copies − 1)` along x | With `pbc = yes`, make the box large enough for all shifted copies (or keep `pbc = no`) |
| Total energy ≠ `N ×` single-chain energy mid-run | Expected, not a bug — the `N×` identity holds only for the initial replicated configuration | Verify separability at t=0; rely on force-group isolation thereafter |
| `n_copies` inferred wrong during split | Passing neither `-n` nor a valid `-tp` PSF, or a mismatched template | Pass `-n` explicitly, or a single-chain PSF whose atom count divides the DCD's |
| Individual trajectories slow down at very large `n_copies` | GPU already saturated (throughput plateau in panel (a)) while per-copy rate (panel (b)) keeps dropping | Stay near the optimum from panels (c)/(d); don't chase larger copy counts |

Sources: [md.ini](tutorials/A4_multicopy/md.ini#L36-L38), [multichain.py](topo/utils/multichain.py#L183-L188), [multichain.py](topo/utils/multichain.py#L316-L321), [README.md](tutorials/A4_multicopy/README.md#L108-L119), [engine.py](topo/engine.py#L85-L89)

> [!TIP]
> Restart and checkpointing work transparently with multi-copy runs: the OpenMM checkpoint stores the full replicated context, so resume semantics ([Restart & Checkpointing](12-restart-and-checkpointing)) are identical to single-chain — the only requirement is that the restarted config keeps the same `n_copies` and `copy_shift`, since positions are re-used exactly as placed.

## Where This Fits and What to Read Next

Multi-copy parallelism is orthogonal to every other simulation-control feature: it composes cleanly with the annealing/quench protocol ([Annealing & Quench Protocols](14-annealing-and-quench-protocols)), with restart semantics ([Restart & Checkpointing](12-restart-and-checkpointing)), and with multidomain systems built from `domain.yaml`. Once you have split per-chain trajectories, the natural analysis endpoints are native-contact folding metrics ([Native Contact Q Analysis](25-native-contact-q-analysis)) — each `traj_{k}.dcd` is an ordinary single-chain trajectory, so nothing downstream needs to know it came from a multi-copy run. Do not confuse this technique with the temperature-ladder workflows in the examples folder ([Replica Exchange Examples](28-replica-exchange-examples)), which trade independence for enhanced sampling.

Suggested reading path:

1. [Tutorial Roadmap](4-tutorial-roadmap) — where A.4 sits among the tutorials
2. [Simulation Engine Internals](7-simulation-engine-internals) — the `build_system` → `setup_simulation` → protocol machinery this page hooked into
3. [md.ini Configuration Reference](11-md-ini-configuration-reference) — every key surrounding `n_copies`
4. [Annealing & Quench Protocols](14-annealing-and-quench-protocols) — combine multi-copy with quench workflows
5. [Native Contact Q Analysis](25-native-contact-q-analysis) — analyze the split trajectories

To run the pattern yourself: set `n_copies` in `md.ini`, launch `topo-mdrun -f md.ini`, split with `python -m topo.utils.multichain`, and iterate `n_copies` upward against your GPU's saturation knee.
