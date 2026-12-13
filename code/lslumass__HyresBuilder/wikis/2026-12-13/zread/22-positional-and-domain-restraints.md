

In coarse-grained biomolecular simulation, the molecules you build are rarely the molecules you want to *simulate as-is*: fibril cores must not melt, folded domains must not unravel during equilibration, and condensate components must not drift across the periodic box. HyresBuilder addresses this with a dedicated restraint subsystem spanning three modules — a general-purpose toolkit (`Restraints.py`), amyloid-aware and COM utilities (`addRestraints.py`), and true rigid-body conversion (`Rigid.py`) — all wired into the pre-relaxation workflow through a single keyword argument. This page documents the full restraint API, the physics of each mechanism, and the decision criteria for choosing among them.

## Architecture: A Three-Module Restraint Stack

The restraint subsystem is deliberately split by *abstraction level* rather than by physics. `Restraints.py` provides selection-aware, MDAnalysis/MDTraj-style building blocks; `addRestraints.py` provides task-specific wrappers (amyloid cores, plane-restrained COM groups); and `Rigid.py` sits at the far end of the spectrum, converting atoms into virtual sites so that entire domains behave as single rigid objects. Every function in the first two modules mutates an existing `openmm.System` in place (or returns it), meaning restraints are *additive forces* — they compose freely and can be layered onto any system you built with the [System Setup Pipeline](19-system-setup-pipeline).

```mermaid
graph TD
    subgraph Built["Your built system"]
        SYS["openmm.System<br/>(HyRes / iConRNA forces)"]
    end
    subgraph L1["Restraints.py — general toolkit"]
        SEL["Selection helpers<br/>get_atom_indices_coordinates · get_COM"]
        PR["positional_restraint<br/>bb_positional_restraint<br/>CA_positional_restraint"]
        CR["COM_positional_restraint<br/>COM_relative_restraint"]
        DR["domain_3D_restraint<br/>segment_3D_restraint"]
        DSSP["identify_folded_CA_idx<br/>(DSSP H/E detection)"]
    end
    subgraph L2["addRestraints.py — task-specific"]
        PA["posres_CAs · posres<br/>posre_amyloid · freeze_amyloid"]
        CO["comres_xyz · comres_2d"]
    end
    subgraph L3["Rigid.py — absolute rigidity"]
        RB["createRigidSegments<br/>resolveBodiesToIndices<br/>createRigidBodies"]
    end
    SEL --> PR
    DSSP --> DR
    SYS -->|addForce| L1
    SYS -->|addForce / setParticleMass| L2
    SYS -->|constraints + virtual sites| L3
    L1 --> WF["Relax.relax_simulation(restrain=...)<br/>→ minimization → production MD"]
    L2 --> WF
    L3 --> WF
```

The only module with *shared* logic is `Restraints.py`: its DSSP-based folded-residue detector (`identify_folded_CA_idx`) is reused by both domain restraint functions, so secondary-structure semantics are defined once.

Sources: [Restraints.py](HyresBuilder/Restraints.py#L1-L55), [addRestraints.py](HyresBuilder/addRestraints.py#L1-L31), [Rigid.py](HyresBuilder/Rigid.py#L1-L61)

## The Restraint Spectrum: From Soft Springs to Absolute Constraint

The most important conceptual anchor on this page is that HyresBuilder's restraints form a **gradient of constraint stiffness**, not a binary on/off switch. At the soft end, harmonic springs *bias* atoms toward reference positions but still permit thermal fluctuation; at the hard end, zero-mass freezing and virtual sites make motion *geometrically impossible*. Each rung trades physical realism for guaranteed structural integrity, and each has a distinct computational cost profile.

| Mechanism | OpenMM primitive | Physics | Internal structure preserved? | Cost |
|---|---|---|---|---|
| Per-atom spring | `CustomExternalForce` | Harmonic bias, atom fluctuates | No (soft) | Negligible |
| COM spring / distance | `CustomCentroidBondForce` | Harmonic bias on group COM | No (soft) | Negligible |
| Native CA–CA bonds | `HarmonicBondForce` | Pairwise network resists distortion | Partially (domain shape) | Negligible |
| Mass freezing | `setParticleMass(i, 0)` | No integration at all | Exactly | Zero dynamics cost |
| Rigid body | Constraints + `OutOfPlaneSite` | 4 real particles carry the body; rest follow analytically | Exactly, *with rotation* | Fewer DOFs, larger timestep possible |

Freezing eliminates drift *exactly* but forbids any motion — appropriate for static scaffolds like fibril cores. Rigid bodies preserve the ability of a domain to translate and rotate as a whole, which matters when, e.g., fibril chains should diffuse but never bend. The intermediate mechanisms are preferred during equilibration precisely because they let the force field relax contacts while a soft tether prevents catastrophic unfolding.

Sources: [addRestraints.py](HyresBuilder/addRestraints.py#L197-L251), [Rigid.py](HyresBuilder/Rigid.py#L2-L31)

## Selection Layer: Chain IDs, Segments, and PDB Numbering

Before any restraint can be applied, the relevant atoms must be identified, and HyresBuilder offers two parallel identifier systems that mirror how structures are labeled at build time: **PDB chain IDs** (alphabetic: `'A'`, `'B'`, …) and **PSF segment IDs** (e.g., `'PROA'`, `'P001'` — see [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids)). The chain-ID path has one non-obvious subtlety: MDTraj internally renumbers chains as sequential integers (0, 1, 2, …), so a naive `'chainid A'` selection would fail or silently select the wrong chain. Both selection helpers in `Restraints.py` remap alphabetic IDs to MDTraj's internal numbering before evaluation, letting you write selections exactly as they appear in your PDB file.

Domain ranges are specified as `(chain_id, (start_resid, end_resid))` tuples in the chain-ID functions and `(segid, (start_resid, end_resid))` tuples in the segment-based functions, with residue numbers matching PDB author numbering and both endpoints inclusive.

Sources: [Restraints.py](HyresBuilder/Restraints.py#L11-L45), [Restraints.py](HyresBuilder/Restraints.py#L64-L109)

## Per-Atom Positional Restraints

Positional restraints are harmonic springs of the form `U = k·(r − r₀)²` that pin selected atoms to reference coordinates taken from a PDB file. `Restraints.py` provides three variants with different selection semantics, while `addRestraints.py` provides two index-oriented variants with a shared force expression.

| Function | Module | Selection basis | Force constant | PBC distance | Unit handling |
|---|---|---|---|---|---|
| `positional_restraint` | Restraints | Explicit `(idx, pos, k)` tuples, per-particle *k* | Per-atom | `periodicdistance` | Per-atom units attached |
| `bb_positional_restraint` | Restraints | All CA/N/C/O backbone atoms in a reference PDB | Global, default 400 | `periodicdistance` | Global parameter |
| `CA_positional_restraint` | Restraints | DSSP-folded CA atoms within a domain | Hardcoded 400 | Cartesian | Global parameter |
| `posres_CAs` | addRestraints | Residue-ID list + optional atom-index window | Global, default 200 | Cartesian | Global parameter |
| `posres` | addRestraints | Explicit atom-index list | Global, default 200 | Cartesian | Global parameter |

The most consequential difference in this table is the distance function. `periodicdistance` computes the *minimum-image* distance under periodic boundary conditions, so the restraint remains well-defined even when a particle crosses the box edge; the Cartesian `(x−x0)²` variants do not. For bulk solution systems both behave identically, but for membrane boxes or large condensates where a restrained molecule sits near a boundary, the Cartesian form can generate a spurious force pulling the molecule back across the box. The two backbone/bulk functions in `Restraints.py` were written PBC-aware for exactly this reason.

A minimal application using the tuple-based API illustrates the calling convention — indices are 0-based OpenMM atom indices, positions in nanometers, force constants in kJ/mol/nm²:

```python
from HyresBuilder import Restraints

restraints = [
    (0,  (1.0, 1.2, 1.3), 400),   # restrain atom 0 to (1.0, 1.2, 1.3) nm
    (10, (2.0, 2.3, 0.5), 400),   # restrain atom 10 to (2.0, 2.3, 0.5) nm
]
system = Restraints.positional_restraint(system, restraints)
```

Because every function only appends a force to the `System`, restraints can also be added *mid-run*: build the force, call `sim.context.reinitialize(preserveState=True)`, and continue integrating — the pattern demonstrated in the bundled example script.

> [!TIP]
> Mixing restraint styles on one system is safe (each call creates an independent force object), but be aware that the "force constant" parameter in `addRestraints.posres*` is registered as a **global** parameter while `Restraints.positional_restraint` attaches a **per-particle** `kp`. You cannot vary stiffness atom-by-atom through `posres*`; use `positional_restraint` when heterogeneous stiffness is required (e.g., 400 kJ/mol/nm² for a folded core, 100 for flexible tails).

Sources: [Restraints.py](HyresBuilder/Restraints.py#L152-L269), [addRestraints.py](HyresBuilder/addRestraints.py#L38-L134), [examples/add_positional_restraints.py](examples/add_positional_restraints.py#L14-L25)

## Center-of-Mass Restraints

Pinning every atom of a group is over-constrained when you only care about *where the group sits*, not its internal fluctuations. COM restraints solve this by attaching a single spring to the mass-weighted centroid of an atom group via OpenMM's `CustomCentroidBondForce`, leaving all internal degrees of freedom untouched. Three variants exist across the two modules:

**Full 3D pinning.** `COM_positional_restraint` (Restraints.py) accepts a list of `(group_indices, ref_pos, k)` tuples and restrains each group's COM to an explicit reference position using the PBC-safe `periodicdistance`. `comres_xyz` (addRestraints.py) is the convenience single-group version: it computes the mass-weighted COM of the group from the PDB's own coordinates and pins it there with a fixed k of 500 kJ/mol/nm², with periodic boundaries explicitly enabled. This is the standard anti-drift measure for, e.g., a protein in a box of water.

**Constrained-plane pinning.** `comres_2d` restrains the COM to only two of the three Cartesian axes, leaving the third free — ideal for membrane systems where a protein should stay at a fixed z-coordinate but diffuse laterally, or for pulling-geometry setups. The plane is selected by the `dimension` argument (`'xy'`, `'xz'`, or `'yz'`), and the implementation is notable: instead of simply omitting the free coordinate from the potential, it constructs a `pointdistance` expression that substitutes the *fixed* reference coordinate for the restrained axes (e.g., for `'yz'`: `k2d * pointdistance(x1, y1, z1, x1, cy, cz)²`), so deviation is measured only along the restrained plane. Default stiffness is 1000 kJ/mol/nm².

**Relative distance control.** `COM_relative_restraint` does not reference absolute space at all; it applies `U = 0.5·kp·(d − d₀)²` to the distance *between* the COMs of two groups. Because only a relative distance is constrained, the pair can translate and rotate freely through space while their separation is maintained — the workhorse for holding two domains or two chains at a contact distance. It is also the foundation of the umbrella-sampling geometry (a moving restraint center is layered on top; see [Umbrella Sampling Workflow](25-umbrella-sampling-workflow)).

Sources: [Restraints.py](HyresBuilder/Restraints.py#L271-L349), [addRestraints.py](HyresBuilder/addRestraints.py#L256-L364)

## Domain 3D Restraints: Preserving Native Geometry

Per-atom springs freeze a structure *rigidly*; the domain 3D restraints take a smarter approach. Instead of pinning atoms in absolute space, they reconstruct the **internal contact network** of a folded region as a set of harmonic bonds between CA pairs, so the domain retains its native shape but is free to translate and rotate as a unit. The algorithm, shared by both variants, has three stages:

1. **Folded-residue detection.** `identify_folded_CA_idx` runs MDTraj's DSSP (simplified scheme) on the domain slice and keeps only residues assigned helix (`'H'`) or strand (`'E'`); coil (`'C'`) residues — loops, termini, disordered tails — are excluded from restraint entirely.
2. **Pair generation.** All CA pairs among folded residues are enumerated via `itertools.combinations`.
3. **Cutoff filtering.** Only pairs whose CA–CA distance in the *reference* structure is below the cutoff (default 1.2 nm) become `HarmonicBondForce` bonds with equilibrium length `r₀` equal to the native distance — i.e., a native-contact network, not a full N² mesh.

The two entry points differ only in how domains are addressed:

| Function | Domain addressing | Topology source | Use when |
|---|---|---|---|
| `domain_3D_restraint` | `(chain_id, (start, end))` | PDB file loaded by MDTraj | Structures identified by PDB chain letters |
| `segment_3D_restraint` | `(segid, (start, end))` | PDB coordinates + PSF topology | PSF-based workflows with CHARMM-style segment IDs |

Each applied bond's pair count per domain is printed to stdout, giving a quick sanity check that the DSSP classification found the secondary structure you expected — a domain reported as "0 internal pairs" almost always means the chain/residue identifiers did not match the reference file.

> [!TIP]
> The `cutoff` keyword of `domain_3D_restraint` is currently **not wired into its distance test** — the comparison at the pair-filtering step uses a literal `1.2` regardless of the argument's value (the `segment_3D_restraint` variant correctly uses `cutoff`). If you need a different contact cutoff with chain-ID addressing, either use the segment-based function or rely on this behavior being fixed in a future release; do not pass `cutoff` to `domain_3D_restraint` expecting it to take effect.

Sources: [Restraints.py](HyresBuilder/Restraints.py#L399-L457), [Restraints.py](HyresBuilder/Restraints.py#L459-L551)

## Absolute Constraints: Freezing and Rigid Bodies

When soft springs are insufficient — the scaffold must *never* move — two hard mechanisms are available.

**Mass freezing.** `freeze_amyloid` sets the mass of every atom in the amyloid fibril core to zero. Particles with zero mass are skipped by the integrator entirely: no forces act, no drift accumulates, and the cost is a reduction in degrees of freedom rather than an added force. The core residues are identified from a MODELLER `alignment.ali` file (residues whose alignment position is not `'-'`), with the file's chain blocks validated against the PDB's chain count. Its softer sibling `posre_amyloid` applies the same core detection but attaches conventional 200 kJ/mol/nm² CA springs instead, permitting slight fluctuation of the core. Both are consumed by the [Amyloid Aging Protocol](24-amyloid-aging-protocol).

**Rigid bodies.** `Rigid.py` implements true rigid-body dynamics: a body of *N* atoms is reduced to **four "real" particles** connected by distance constraints, with every remaining atom converted to a massless `OutOfPlaneSite` virtual site whose position is recomputed analytically from the four real ones at every step. The design is exacting about physical fidelity:

- The four real particles are chosen (via a linear solve rejecting any candidate with negative weights) so that the body's **total mass and center of mass match the original atom set exactly**; the moment of inertia is close but not identical.
- Bodies with fewer than five atoms keep all atoms as real particles.
- The three particles defining the virtual-site frame are selected to *maximize the norm of their cross product*, guaranteeing a well-conditioned out-of-plane basis.
- Any pre-existing constraints coupling two atoms *within* the same body are automatically removed to avoid conflicts.

```mermaid
graph LR
    subgraph Body["One rigid body (N atoms)"]
        A1["real particle 1"] ---|constraint| A2["real particle 2"]
        A2 ---|constraint| A3["real particle 3"]
        A3 ---|constraint| A4["real particle 4"]
        A1 ---|constraint| A4
        A1 ---|constraint| A3
        A2 ---|constraint| A4
        V1["virtual site (OutOfPlaneSite)"] -.->|"analytic position<br/>from 3 frame atoms"| A1
        V2["virtual site"] -.-> A1
        V3["virtual site"] -.-> A4
    end
    Note["Masses redistributed so that<br/>Σm and COM match the original atoms"]
```

The high-level entry point `createRigidSegments` accepts PSF/PDB paths (or pre-loaded objects) and a list of `(segid, residue_list)` tuples, where `residue_list` may be a single inclusive range `(27, 95)`, a list of ranges `[(10, 39), (51, 100)]` (to exclude a loop from a body), or an explicit list `[30, 31, 32]`. `resolveBodiesToIndices` performs just the resolution step, and `createRigidBodies` just the mutation step — a clean three-tier interface. The documented limitation matters at scale: virtual sites are massless and **cannot participate in constraints with atoms outside their own body**, so any cross-body constraint in the input system must be removed before `Context` creation or an exception will be raised.

Sources: [addRestraints.py](HyresBuilder/addRestraints.py#L136-L251), [Rigid.py](HyresBuilder/Rigid.py#L73-L154), [Rigid.py](HyresBuilder/Rigid.py#L195-L320)

## Workflow Integration: Where Restraints Enter the Pipeline

Restraints in HyresBuilder are not a separate build step — they attach to the same `System` object that flows through minimization and production dynamics, so insertion points are chosen by *when* the constraint should be active:

```mermaid
flowchart TD
    B["Build system<br/>([System Setup Pipeline](19-system-setup-pipeline))"] --> R{"Restrain?"}
    R -->|soft-core pre-relaxation| RR["Relax.relax_simulation(...,<br/>restrain=<atoms>, k_restrain=...)"]
    R -->|before minimization| ADD["Call restraint functions<br/>on system, then minimizeEnergy"]
    R -->|before production| CTX["Add force →<br/>context.reinitialize(preserveState=True)"]
    RR --> MIN["Energy minimization"]
    ADD --> MIN
    CTX --> PROD["Production MD"]
    MIN --> PROD
```

The pre-relaxation path deserves particular attention because it makes restraint a *built-in option*: `Relax.relax_simulation` accepts a `restrain` argument that is either a list of particle indices or a **predicate function** `atom -> bool` evaluated over the topology (e.g., `restrain=lambda a: a.name == 'CA'`), plus a `k_restrain` strength (default 1000 kJ/mol/nm²). The function builds a temporary `CustomExternalForce` on its internal copy of the system, automatically choosing `periodicdistance` or the Cartesian form depending on whether the system uses PBC, and skips virtual-site particles. Because restraints hold particles at their *start* positions during soft-core overlap removal, the deposited structure stays put while clashes are resolved — the recommended sequence is covered in [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation).

For the mid-run path, the bundled example demonstrates the canonical pattern: identify structured CA atoms with DSSP, construct a `CustomExternalForce`, add it to the system, then call `sim.context.reinitialize(preserveState=True)` so the running simulation picks up the new force without losing state.

Sources: [Relax.py](HyresBuilder/Relax.py#L134-L207), [examples/add_positional_restraints.py](examples/add_positional_restraints.py#L1-L26)

## Choosing the Right Restraint: A Decision Matrix

With five mechanisms and two modules, selection is the main cognitive burden. The table below compresses the decision to four questions: *what must stay fixed*, *how much fluctuation is acceptable*, *which identifiers your structure uses*, and *whether rotation must be preserved*.

| Scenario | Recommended tool | Why |
|---|---|---|
| Hold entire backbone during equilibration | `bb_positional_restraint` (k = 200–400) | One call, PBC-safe, covers CA/N/C/O |
| Keep folded domains folded, loops free | `domain_3D_restraint` / `segment_3D_restraint` | DSSP-driven native-contact network; disordered regions untouched |
| Prevent a solute drifting in solvent | `comres_xyz` | Single soft spring on COM; internal motion unaffected |
| Protein in a membrane bilayer | `comres_2d(dimension='xz')` | Lateral freedom preserved, z position pinned |
| Hold two chains/domains at contact distance | `COM_relative_restraint` | Relative-only constraint; no absolute-space coupling |
| Amyloid fibril core that must never move | `freeze_amyloid` | Exact zero-drift at zero force-field cost |
| Fibril core allowed to fluctuate slightly | `posre_amyloid` | Same core detection, soft springs |
| Domain must diffuse/rotate but never bend | `createRigidSegments` | Exact rigidity with translation + rotation; fewer DOFs |
| Heterogeneous per-atom stiffness | `positional_restraint` | Per-particle force constants |
| Holding atoms during soft-core pre-relaxation | `relax_simulation(restrain=...)` | Automatic PBC handling; predicate-based selection |

Two force-constant conventions recur across the codebase and are worth internalizing: **200 kJ/mol/nm²** is the "soft tether" default (`posres*`, `posre_amyloid`), suitable for equilibration; **400–1000 kJ/mol/nm²** is the "firm anchor" range (`bb_positional_restraint`, `CA_positional_restraint`, `comres*`). Production runs typically reduce or remove restraints — a softer tether biases conformational ensembles, which matters for any property you measure downstream.

Sources: [Restraints.py](HyresBuilder/Restraints.py#L195-L349), [addRestraints.py](HyresBuilder/addRestraints.py#L38-L364), [Relax.py](HyresBuilder/Relax.py#L134-L153)

## Pitfalls and Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `AssertionError: chain ID 'X' ... does not exist!` | Domain chain letter not in PDB (or lowercase/whitespace mismatch) | Check `chainid_dict` printed names; chain IDs must match the PDB exactly |
| Domain restraint reports 0 internal pairs | Residue range selects no H/E residues, or wrong chain/segid | Print the DSSP assignment for the slice; verify `resSeq` numbering |
| `ValueError: Segment 'X' not found in PSF` | segid typo; PSF segment IDs differ from PDB chain IDs | List available segments from the error message; see [PSF Generation & Segment IDs](12-psf-generation-and-segment-id) |
| Restrained molecule pulled across periodic box | Cartesian `(x−x0)²` force with molecule near a box edge | Use the `periodicdistance`-based functions (`bb_positional_restraint`, `positional_restraint`, `comres_xyz`) for PBC systems |
| Exception at `Context` creation after `createRigidSegments` | Constraint coupling a rigid-body atom to an atom outside the body | Remove or relax the cross-body constraint before rigidification |
| Restraint not affecting a running simulation | Force added after `Context` creation without reinitialization | Call `sim.context.reinitialize(preserveState=True)` after `system.addForce` |
| Fibril core drifts despite `posre_amyloid` | k = 200 too soft for the equilibration protocol | Switch to `freeze_amyloid` (exact), or raise k to 400+ |
| `Unconsistent chain number!` in amyloid functions | Chain count in PDB ≠ sequence blocks in `alignment.ali` | Regenerate the alignment or fix the PDB chain count before restraint |

Sources: [Restraints.py](HyresBuilder/Restraints.py#L380-L397), [Rigid.py](HyresBuilder/Rigid.py#L12-L49), [addRestraints.py](HyresBuilder/addRestraints.py#L176-L179)

## Where to Go Next

Positional and domain restraints are a *control layer* over the simulation you already know how to set up. To see them in the full sequence — setup, soft-core relaxation with `restrain=`, minimization, and production — continue to [System Setup Pipeline](19-system-setup-pipeline), [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation), and [Running Production MD](20-running-production-md). For the amyloid-specific application of `posre_amyloid`/`freeze_amyloid`, see [Amyloid Aging Protocol](24-amyloid-aging-protocol); for COM-distance restraints extended into a moving-window potential, see [Umbrella Sampling Workflow](25-umbrella-sampling-workflow).