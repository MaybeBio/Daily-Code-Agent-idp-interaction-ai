
This page documents `HyresBuilder.Relax`, the module that repairs *bad initial geometries* — particle overlaps left behind by Packmol packing, PDB merging, or CG conversion — before the first real energy minimization is attempted. It is an opt-in stage placed between `utils.setup()` and `sim.minimizeEnergy()`: the soft-core relaxation runs on a throwaway copy of the OpenMM System whose nonbonded physics is replaced by a finite-valued repulsion, so it can never produce the NaN forces that the real force field does when beads overlap. Everything documented here applies equally to HyRes protein, iConRNA/iConDNA, and all-atom systems.

Sources: [Relax.py](HyresBuilder/Relax.py#L1-L12)

## Why Overlaps Break Coarse-Grained Setups
Coarse-grained particles are point interaction sites with strong short-range repulsion; when a packed condensate or a manually assembled system places two non-bonded beads closer than their contact distance, the Lennard-Jones-like terms of the production force field evaluate to enormous (or infinite) energies. `LocalEnergyMinimizer` cannot descend from such a landscape and the simulation dies with NaN coordinates on the first integration step. This is a structural hazard of the LLPS workflow: Packmol packs many chains into a dense box with a finite tolerance, so residual overlaps between chains are the *expected* output, not an error.

Sources: [Relax.py](HyresBuilder/Relax.py#L8-L12), [quick_pack.py](scripts/quick_pack.py#L17-L19), [README.md](README.md#L97-L99)

The stock scripts shipped with the repository (`scripts/run_latest.py`, `scripts/run_demo.py`) go straight from setup to `sim.minimizeEnergy(maxIterations=500000, tolerance=0.01)` without a soft-core stage — a viable path only for well-behaved geometries. For overlapping configurations, the module docstring prescribes the three-line insertion shown in the usage section below, running `relax_simulation` before minimization.

Sources: [run_latest.py](scripts/run_latest.py#L74-L78), [Relax.py](HyresBuilder/Relax.py#L14-L20)

## How the Soft-Core System Works
The algorithm never touches the production System. Instead it builds a *parallel problem* with the same geometry but simplified physics, minimizes it, and copies the answer back:

```mermaid
flowchart TD
    A["Current positions in sim.context<br/>(from utils.setup)"] --> B["Read positions + PBC box vectors"]
    B --> C["Harvest exclusion pairs<br/>1-2 / 1-3 / 1-4 + FF exceptions"]
    C --> D["Diagnose: count non-excluded<br/>pairs &lt; 0.9·σ"]
    D --> E["Clone System via<br/>XML serialize / deserialize"]
    E --> F["Remove ALL nonbonded forces<br/>+ barostat / thermostat / COM remover"]
    F --> G["Add single CustomNonbondedForce<br/>k_rep·(σ − r)²·step(σ − r), cutoff = σ"]
    G --> H{"restrain requested?"}
    H -- "yes" --> I["Add CustomExternalForce<br/>anchors at start positions"]
    H -- "no" --> J["Open platform-matched Context<br/>(same GPU, CPU fallback)"]
    I --> J
    J --> K["LocalEnergyMinizer.minimize<br/>(tolerance=10, max_iter=20000)"]
    K --> L{"Coordinates finite?"}
    L -- "no" --> M["raise RuntimeError"]
    L -- "yes" --> N["ctx.setPositions(new)<br/>+ computeVirtualSites()"]
    N --> O["Re-diagnose overlaps,<br/>max particle shift"]
    O --> P["Return diagnostics dict"]
```

Three design decisions make this safe. First, the repulsion `k_rep*(s_rep - r)^2*step(s_rep - r)` is a *bounded quadratic*: at `r = 0` it evaluates to a finite `k_rep·σ²`, and it is exactly zero beyond the cutoff `σ` — so no divergence exists anywhere, and minimizer steps are always well-defined. Second, bonded terms, constraints, and virtual sites are preserved verbatim in the clone (via `XmlSerializer` round-trip), which means the minimizer can still relax geometry *along* bonded degrees of freedom while the soft repulsion inflates only true overlaps. Third, the original `simulation.context` receives only final coordinates through `setPositions()`; its System, forces, and integrator state are never modified, so no `reinitialize()` call is needed afterwards.

Sources: [Relax.py](HyresBuilder/Relax.py#L168-L188), [Relax.py](HyresBuilder/Relax.py#L209-L222)

The *soft* vs *hard* force inventory is decided by two module-level tuples: `_NONBONDED_TYPES` covers every pairwise/many-body force class OpenMM offers (including GB solvation, hydrogen-bond, and all Amoeba VdW/multipole variants), and `_DROP_TYPES` removes barostats, the Andersen thermostat, and the COM-motion remover — terms that either diverge at short range or only make sense with the full nonbonded model.

Sources: [Relax.py](HyresBuilder/Relax.py#L31-L43)

> [!TIP]
> The clone runs in its own Context created by `_context_like`, which replicates the platform *and* device properties (e.g. `DeviceIndex`) of your production context — so a CUDA run relaxes on the same GPU. If the platform refuses, it retries with device-only properties and finally falls back to `CPU` with a printed warning. This is why a GPU session shows no platform penalty for the pre-relaxation stage.

Sources: [Relax.py](HyresBuilder/Relax.py#L110-L127)

The following concept map summarizes how data flows between the two Systems:

```mermaid
flowchart LR
    subgraph Prod["Production System — untouched"]
        NB["NonbondedForce / CustomNonbondedForce<br/>GB, Hbond, ManyParticle, Amoeba"]
        B["Bonded terms, constraints,<br/>virtual sites"]
        BAR["Barostat, thermostat, COM remover"]
    end
    subgraph Soft["Soft-core clone — used for minimization only"]
        B2["Bonded terms — cloned verbatim"]
        SR["One CustomNonbondedForce<br/>k_rep·(σ−r)²·step(σ−r)"]
        EX["Exclusion list from 1-2/1-3/1-4<br/>+ FF exceptions"]
        RST["Optional positional anchors"]
    end
    NB -- "removed" --> SR
    B -- "XML clone" --> B2
    NB -- "exclusions harvested" --> EX
    BAR -- "dropped" -.-> Soft
    Soft -- "LocalEnergyMinizer" --> POS["Relaxed positions"]
    POS -- "setPositions write-back" --> CTX["Original sim.context"]
```

Sources: [Relax.py](HyresBuilder/Relax.py#L164-L188)

## The `relax_simulation` API
The single public function is `relax_simulation(simulation, system=None, sigma=RELAX_SIGMA, k_rep=1.0e4, restrain=None, k_restrain=1000.0, max_iter=20000, tolerance=10.0, verbose=True)`. It returns a diagnostics dictionary and mutates only the simulation's positions.

Sources: [Relax.py](HyresBuilder/Relax.py#L134-L153)

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `simulation` | `openmm.app.Simulation` | required | Positions are read from and written back to its context |
| `system` | `openmm.System` | `None` → `simulation.system` | Source of exclusions, bonded terms, constraints; only its clone is minimized |
| `sigma` | `float`, **nm** | `0.18` (`RELAX_SIGMA`) | Soft-core radius; non-excluded pairs closer than this are pushed apart |
| `k_rep` | kJ/mol/nm² | `1.0e4` | Repulsion strength: E = k_rep·(σ−r)² |
| `restrain` | `None` / list of indices / `callable(Atom)→bool` | `None` | Particles held at their start positions (e.g. deposited structure) |
| `k_restrain` | kJ/mol/nm² | `1000.0` | Restraint force constant |
| `max_iter` | int | `20000` | `LocalEnergyMinimizer` iteration cap for the soft stage |
| `tolerance` | kJ/mol | `10.0` | Soft-stage minimizer tolerance (looser than production's 0.01) |
| `verbose` | bool | `True` | Print a before/after overlap summary |

Sources: [Relax.py](HyresBuilder/Relax.py#L130-L131), [Relax.py](HyresBuilder/Relax.py#L134-L153)

`sigma` is guarded by an explicit validation that raises `ValueError` unless `0 < sigma <= MAX_SIGMA` (0.5 nm), and the error message itself performs the most common repair: reminding you that if you passed an Ångström value you must divide by 10. The `MAX_SIGMA` guard exists because soft cores wider than normal contact distances would push apart *legitimate* interactions, not just overlaps.

Sources: [Relax.py](HyresBuilder/Relax.py#L130-L131), [Relax.py](HyresBuilder/Relax.py#L154-L156)

> [!TIP]
> Restraint targets use `periodicdistance` when the system is periodic and plain Euclidean distance otherwise, and virtual-site particles are silently skipped when collecting restrained indices — so passing `restrain=range(n_particles)` on a system with virtual sites is safe. Anchors are seeded from the *pre-relaxation* positions read at function entry.

Sources: [Relax.py](HyresBuilder/Relax.py#L190-L207)

## Exclusion Logic: Protecting Bonded Neighborhoods
The soft repulsion must only act on pairs that the real force field also considers non-bonded; otherwise it would fight covalent geometry. `_exclusions(system, topology)` harvests every pair the soft core must skip and encodes each as a sorted int64 key `i*N + j` (`i < j`) for O(1) filtering inside the KD-tree pair search. It reads exclusions *directly from the System's force objects*, which makes it robust even when the System keeps no explicit nonbonded exclusion list — bonded neighbors are additionally reconstructed from bonded force terms.

Sources: [Relax.py](HyresBuilder/Relax.py#L46-L51), [Relax.py](HyresBuilder/Relax.py#L73-L78)

| Pair class | Harvested from | Bond order covered |
|---|---|---|
| Excluded / exception pairs | `NonbondedForce` exceptions; `CustomNonbondedForce` exclusions | As declared by the force field |
| 1-2 (bonded) | `HarmonicBondForce` bonds; `System` constraints; `Topology` bonds | Direct neighbors |
| 1-3 (angle ends) | `HarmonicAngleForce`; `CustomAngleForce` (first & third atoms) | Next-nearest |
| 1-4 (torsion ends) | `PeriodicTorsionForce`; `RBTorsionForce`; `CustomTorsion` (first & fourth atoms) | Dihedral termini |

Sources: [Relax.py](HyresBuilder/Relax.py#L54-L72)

The exclusion keys are consumed in two places: as `addExclusion()` entries on the soft `CustomNonbondedForce` (so the OpenMM kernel itself skips them) and as a NumPy mask inside `_close_pairs`, which uses a `scipy.spatial.cKDTree` with minimum-image wrapping to count genuine overlaps for the diagnostics report. Periodicity is honored for orthorhombic boxes; for triclinic or non-periodic systems contacts across the boundary are simply not counted.

Sources: [Relax.py](HyresBuilder/Relax.py#L85-L107), [Relax.py](HyresBuilder/Relax.py#L186-L187)

## Step-by-Step: Adding Pre-Relaxation to a Run Script
The insertion point is immediately after `utils.setup()` and before the first `minimizeEnergy` call:

```mermaid
flowchart LR
    A["utils.setup(params)"] --> B["Relax.relax_simulation(sim, system)"]
    B --> C["sim.minimizeEnergy(500000, 0.01)"]
    C --> D["Langevin equilibration"]
    D --> E["Production MD"]
```

Sources: [Relax.py](HyresBuilder/Relax.py#L14-L20)

| Stock script (`scripts/run_latest.py`) | With soft-core pre-relaxation |
|---|---|
| `system, sim = utils.setup(params)` | `system, sim = utils.setup(params)` |
| *(no relaxation stage)* | `from HyresBuilder import Relax`<br>`Relax.relax_simulation(sim, system)` |
| `sim.minimizeEnergy(maxIterations=500000, tolerance=0.01)` — **may diverge on packed geometries** | `sim.minimizeEnergy(maxIterations=500000, tolerance=0.01)` — **starts from overlap-free coordinates** |

Sources: [run_latest.py](scripts/run_latest.py#L59-L78), [Relax.py](HyresBuilder/Relax.py#L14-L20)

A minimal working snippet, exactly as prescribed by the module docstring:

```python
from HyresBuilder import utils, Relax
system, sim = utils.setup(params)
Relax.relax_simulation(sim, system)
sim.minimizeEnergy(maxIterations=500000, tolerance=0.01)
```

Sources: [Relax.py](HyresBuilder/Relax.py#L14-L19)

With `verbose=True` (default) the function prints a one-line audit on the relaxation platform, for example:

```text
# Soft-core pre-relaxation (CUDA, sigma 1.80 A, replaced: NonbondedForce; 0 restrained particles)
    pairs closer than 1.62 A: 1423 -> 0   (closest: 0.41 A -> 2.13 A)
    soft energy 8.421e+05 -> 0.2437 kJ/mol; max particle shift 3.87 A; 12.3 s
```

Sources: [Relax.py](HyresBuilder/Relax.py#L227-L233)

## Reading the Diagnostics Report
The returned dictionary quantifies whether the overlaps were actually eliminated — treat `pairs_after > 0` as a signal to tune, not to proceed blindly.

| Key | Meaning |
|---|---|
| `pairs_before` / `pairs_after` | Non-excluded pairs closer than 0.9·σ before / after relaxation |
| `min_before_nm` / `min_after_nm` | Closest non-excluded pair distance in nm (`None` if no pairs exist) |
| `max_shift_nm` | Largest single-particle displacement during relaxation |
| `energy_before` / `energy_after` | Soft-core potential energy of the clone (kJ/mol) |

Sources: [Relax.py](HyresBuilder/Relax.py#L223-L226)

The detection radius is deliberately `0.9 * sigma`, not `sigma`: local minimization routinely settles pairs a fraction of an Ångström inside the cutoff, and counting those as failures would produce noisy reports. Only pairs meaningfully interior to the soft core are flagged as residual overlaps.

Sources: [Relax.py](HyresBuilder/Relax.py#L164-L165)

## Tuning σ, k_rep, and Restraints
The default `sigma = 0.18 nm` is calibrated for HyRes: it sits below hydrogen-bond and bead-contact distances of the model, so removing overlaps does not distort legitimate contacts. Denser CG packings can tolerate up to ~0.3 nm, while anything approaching the 0.5 nm ceiling risks inflating normal interactions.

| Scenario | σ (nm) | Rationale |
|---|---|---|
| HyRes protein / iConRNA, default | `0.18` | Below H-bond and bead-contact distances |
| Densely packed CG condensates | up to `~0.3` | Wider soft spheres for stubborn packing overlaps |
| Hard ceiling (`MAX_SIGMA`) | `0.5` | Larger values push apart *normal* contacts |

Sources: [Relax.py](HyresBuilder/Relax.py#L130-L131), [Relax.py](HyresBuilder/Relax.py#L142-L147)

| Symptom | Likely cause | Remedy |
|---|---|---|
| `ValueError: sigma ... must be in (0, 0.5]` | Ångström value passed | Divide by 10 (message states the conversion) |
| `pairs_after` still > 0 | σ too small for overlap scale, or overlaps sit inside the bonded network | Raise σ toward 0.3 nm; check whether pairs are protected exclusions |
| `WARNING: could not open a CUDA context ... using CPU` | Relaxation context could not match the GPU | Informational — relaxation is a one-off stage; CPU fallback is acceptable |
| `RuntimeError: soft-core relaxation produced non-finite coordinates` | Pathological geometry or extreme k_rep | Reduce `k_rep`, or `restrain` a well-formed reference region |

Sources: [Relax.py](HyresBuilder/Relax.py#L122-L127), [Relax.py](HyresBuilder/Relax.py#L154-L156), [Relax.py](HyresBuilder/Relax.py#L218-L219)

The `restrain` option is the tool for asymmetric repairs: pass a list of particle indices or an atom predicate (`atom -> bool` evaluated on `simulation.topology.atoms()`), and those particles are pinned to their start coordinates with `k_restrain` while everything else relaxes around them. The typical use case is holding a deposited/reference structure fixed while pushing packing partners out of its volume — the same anchoring philosophy documented in [Positional & Domain Restraints](22-positional-and-domain-restraints), but applied to the throwaway soft-core clone instead of the production System.

Sources: [Relax.py](HyresBuilder/Relax.py#L147-L153), [Relax.py](HyresBuilder/Relax.py#L190-L207)

## Where This Fits in the Simulation Workflow
Soft-core pre-relaxation is the first stage of the simulation workflow, upstream of minimization, equilibration, and production. Read it in sequence with these pages: [System Setup Pipeline](19-system-setup-pipeline) explains the `utils.setup()` call that produces the `(system, sim)` pair consumed here; [Running Production MD](20-running-production-md) covers the stages that follow; [LLPS Condensate Packing](28-llps-condensate-packing) is where the overlapping geometries that motivate this module originate. For a deeper understanding of which nonbonded force classes get replaced here, see [Custom OpenMM Force Construction](14-custom-openmm-force-construction), and for force-field-level aging effects on fibril cores, [Amyloid Aging Protocol](24-amyloid-aging-protocol).
