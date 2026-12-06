

SOURSOP classifies secondary structure in an ensemble through two complementary mechanisms exposed as methods on the `SSProtein` class: `get_secondary_structure_DSSP`, a hydrogen-bond-pattern assignment, and `get_secondary_structure_BBSEG`, a backbone-torsion-space segmentation. This page explains how both paths work, what each one requires from your topology, and the guard rails that keep them from silently mis-reporting on coarse-grained chains — a failure mode that specifically bit versions prior to 2.0.6.

Everything here lives in one place architecturally: both methods are members of `SSProtein` (one instance per protein chain, obtained from `SSTrajectory.proteinTrajectoryList`), and both consume the same underlying mdtraj trajectory and topology that `SSProtein` wraps at construction time.

Sources: [ssprotein.rst](docs/modules/ssprotein.rst#L17-L30), [ssprotein.py](soursop/ssprotein.py#L167-L183)

## Two Complementary Definitions of Secondary Structure

The reason SOURSOP ships two methods rather than one is that "secondary structure" can be defined two fundamentally different ways. **DSSP** (the Kabsch–Sander scheme) infers helices and sheets from the *pattern of backbone hydrogen bonds* — an emergent, three-dimensional property. **BBSEG** instead bins each residue's backbone torsions (φ/ψ) into one of nine pre-computed regions of Ramachandran space — a purely *local, geometric* property. For intrinsically disordered protein ensembles, where hydrogen bonds are transient and stable helices are rare, the torsion-based definition is often the more informative of the two; for folded systems, DSSP remains the canonical vocabulary.

The API surface is deliberately minimal — two public methods, listed in the class documentation alongside the rest of the analysis catalogue:

| Method | Assignment basis | Input requirement | Granularity | One-bead CG behavior |
|---|---|---|---|---|
| `get_secondary_structure_DSSP` | Backbone hydrogen-bond pattern | Full backbone (N/C/O atoms) | Per-frame assignments | Raises `SSException` |
| `get_secondary_structure_BBSEG` | φ/ψ torsions binned at 10° resolution | Backbone dihedral atoms (N-CA-C) | Per-frame, per-residue segment codes | Requires backbone torsions |

```mermaid
flowchart TD
    A["SSTrajectory<br/>(mdtraj Trajectory + topology)"] --> B["SSProtein<br/>(one per chain)"]
    B --> C["get_secondary_structure_DSSP()"]
    B --> D["get_secondary_structure_BBSEG()"]
    C --> E{"Backbone atoms present?"}
    E -- "all-atom chain" --> F["H-bond-pattern DSSP<br/>per-frame assignments"]
    E -- "one-bead CG chain" --> G["SSException<br/>refuses to report all-coil"]
    E -- "two-bead swan model" --> H["CA/CB idealized-helix<br/>and idealized-beta geometry"]
    D --> I["φ/ψ per residue, per frame"] --> J["BBSEG2 lookup table<br/>10° bins → codes 0–8"] --> K["per-residue<br/>segment codes"]
```

Sources: [ssprotein.rst](docs/modules/ssprotein.rst#L131-L133), [ssprotein.rst](docs/modules/ssprotein.rst#L17-L30), [ssprotein.py](soursop/ssprotein.py#L152-L164)

## The DSSP Path: Hydrogen-Bond-Pattern Assignment

`get_secondary_structure_DSSP` produces per-frame secondary-structure assignments using the DSSP convention: a residue is classified as helix, sheet, bridge, turn, bend, and so on according to the hydrogen-bonding pattern its backbone participates in within that frame. Because the classification depends on *which atoms exist*, the method carries an explicit structural prerequisite — the documentation is direct that "there is no backbone for DSSP to classify" on one-bead-per-residue chains, and that running it anyway "would otherwise silently report 100% coil". The method therefore raises an `SSException` on such chains instead of returning a confidently wrong answer.

This guard matters more than it might appear. One-bead-per-residue coarse-grained models (Mpipi, HPS, KH and friends) write every residue out as a single `CA` atom, and mdtraj's DSSP machinery — given a topology with no N, C, or O atoms — has nothing to hydrogen-bond, so every residue would land in the coil category on every frame. A downstream analysis averaging helix content would then read 0% without any error signal.

```python
from soursop.sstrajectory import SSTrajectory

TrajOb = SSTrajectory('traj.xtc', 'start.pdb')
ProtObj = TrajOb.proteinTrajectoryList[0]

# per-frame DSSP assignments (all-atom chain required)
ss = ProtObj.get_secondary_structure_DSSP()
```

Sources: [ssprotein.rst](docs/modules/ssprotein.rst#L44-L50), [ssprotein.rst](docs/modules/ssprotein.rst#L27-L36)

## The BBSEG Path: Torsion-Space Segmentation

`get_secondary_structure_BBSEG` replaces hydrogen-bond geometry with a direct lookup: each residue's backbone dihedral angles are located in (φ, ψ) space and mapped to one of nine segment codes (0–8). The classification table is not computed at runtime — it is a static, pre-computed segmentation of Ramachandran space shipped with the package and consumed by `SSProtein` via a module-level import.

The runtime authority is the `BBSEG2` dictionary in `soursop/_internal_data.py`. Its structure encodes the entire scheme: the outer key is φ and the inner key is ψ, both enumerated from −180 to +170 in steps of 10° (36 bins per axis, 1,296 lookup entries total), with integer values 0–8 as the segment codes. Reading the first rows makes the geometry concrete — at φ = −180, ψ bins from −80 to −40 resolve to code 7, the ψ bins from +120 to +170 resolve to code 1, and the rest of the row resolves to 0. Code 0 dominates the table: it labels the torsion-space regions *not* assigned to a named segment, which in practice is the bulk of the Ramachandran plane.

A companion grid file, `soursop/data/bbseg2.dat`, ships the same style of segmentation as a plain-text matrix — 37 rows × 36 columns of integer codes at the same 10° resolution — serving as the human-readable data asset for the scheme.

| Property | Value |
|---|---|
| Lookup axes | φ (outer key), ψ (inner key) |
| Bin resolution | 10° per axis |
| Axis range | −180° → +170° (36 bins) |
| Output codes | Integers 0–8 (0 = unassigned region) |
| Storage | `BBSEG2` dict in `_internal_data.py`; grid in `data/bbseg2.dat` |
| Consumed by | `SSProtein.get_secondary_structure_BBSEG` |

```mermaid
flowchart LR
    A["frame coordinates"] --> B["backbone φ/ψ<br/>per residue"] --> C["snap to 10° bins"] --> D["BBSEG2[φ][ψ]"] --> E["segment code 0–8<br/>per residue"]
```

> [!TIP]
> The `BBSEG2` axes run from −180° to +170°, not +180° — the two representations of 180° collapse into a single bin, so the grid is effectively half-open. If you ever extend or re-derive the table, a naive `np.linspace(-180, 180, 36)` indexing will silently mis-align every bin against the shipped dictionary.

Sources: [_internal_data.py](soursop/_internal_data.py#L16-L60), [_internal_data.py](soursop/_internal_data.py#L16-L1409), [bbseg2.dat](soursop/data/bbseg2.dat#L1-L37), [ssprotein.py](soursop/ssprotein.py#L13-L40), [ssprotein.rst](docs/modules/ssprotein.rst#L131-L133)

## Coarse-Grained and Two-Bead Guard Rails

Both paths are protected by topology-aware dispatch that was hardened in the 2.0.6 release cycle. Three chain types are handled distinctly:

1. **All-atom chains** — both methods operate normally; DSSP has its N/C/O backbone, and φ/ψ dihedrals are directly computable.
2. **One-bead-per-residue chains** — `get_secondary_structure_DSSP` raises an `SSException` (no backbone exists to classify), and torsion-based BBSEG classification equally has no backbone dihedrals to read.
3. **Two-bead (CA/CB "swan") models** — `SSProtein` auto-detects the model type (via `SSTrajectory.swan_trajectory` or `ssutils.is_swan_topology`) and switches secondary-structure analysis to CA/CB **idealized-helix and idealized-beta geometry**, since these models lack the N/C/O backbone atoms that DSSP and backbone dihedrals require.

The history behind this design is instructive. Prior to 2.0.6, the swan flag defaulted to `False`, so an `SSProtein` constructed directly on a two-bead model would silently run DSSP on a chain with no backbone and report it as 100% coil — a numerically plausible, semantically meaningless result that no exception would ever surface.

> [!TIP]
> If you maintain analysis pipelines written against pre-2.0.6 SOURSOP and feed them coarse-grained trajectories, treat a sudden helix/coil "change" in results after upgrading as a signal that the old run was silently reporting all-coil garbage — not that the physics changed.

Sources: [ssprotein.py](soursop/ssprotein.py#L144-L164), [ssprotein.rst](docs/modules/ssprotein.rst#L44-L50)

## Choosing the Right Tool

The two methods answer different questions, and the choice is about what your ensemble actually is:

| Dimension | DSSP | BBSEG |
|---|---|---|
| Detects | Emergent hydrogen-bond structure (helices, sheets, turns) | Local conformational basins (torsion-space sectors) |
| Vocabulary | Standard 8-state DSSP convention | 9 integer segment codes (0 = unassigned) |
| Sensitivity | Requires persistent H-bond geometry to register structure | Registers conformational tendency even when H-bonds are transient |
| Best suited for | Folded / partially folded ensembles | Disordered ensembles, torsion-distribution analysis |
| Failure mode on CG input | Guarded — raises or switches to idealized geometry | Requires backbone dihedrals |

For intrinsically disordered protein ensembles — the population SOURSOP is primarily built around — BBSEG's torsion-local definition is the more robust probe: a residue populating the α-region 40% of the time is reportable even if no frame contains a DSSP-recognizable helix. For characterizing actual persistent secondary structure in folded domains, DSSP remains the standard. The two are complementary readings of the same trajectory, and both return NumPy-native per-frame arrays that compose directly with the weighting and stride conventions used across the `SSProtein` API.

Sources: [ssprotein.rst](docs/modules/ssprotein.rst#L17-L30), [_internal_data.py](soursop/_internal_data.py#L16-L1409)

## Where to Go Next

Secondary-structure assignment sits inside a broader analysis stack, and the adjacent pages cover its most natural companions. For how `SSProtein` layers on top of mdtraj and why topology awareness (the guard rails above) is a package-wide design principle rather than a special case, read [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj). For the distance-based structural descriptors that pair naturally with secondary-structure content, see [Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor) and [Contact and Distance Maps](8-contact-and-distance-maps). If your downstream interest is forward-model prediction — chemical shifts in particular are strongly sensitive to local conformation — continue to [NMR Observables and Chemical Shifts](10-nmr-observables-and-chemical-shifts), and for the foundational object model underlying every method on this page, start with [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein).
