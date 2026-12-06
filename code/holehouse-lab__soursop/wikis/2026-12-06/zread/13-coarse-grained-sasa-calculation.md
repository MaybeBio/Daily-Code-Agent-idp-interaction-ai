

This page explains how SOURSOP computes solvent-accessible surface area (SASA) for **one-bead-per-residue coarse-grained (CG) models**. Standard all-atom SASA tooling breaks silently on CG trajectories because every residue is written as a single carbon `CA` bead — so SOURSOP replaces element-based radii with **force-field-specific bead diameters** loaded from bundled sigma tables. The page covers the data layer (`ssdata`), the calculation path on `SSProtein.get_all_SASA`, the validation guard rails, and the analytic tests that pin the mechanism.

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L1-L15)

## Why Coarse-Grained SASA Needs Its Own Path

mdtraj's Shrake-Rupley algorithm assigns per-atom radii from an element-based dictionary. In a CG trajectory every residue is a single **carbon** `CA` atom, so a glycine bead and a tryptophan bead receive the identical 1.7 Å radius — and therefore the identical SASA. The failure is particularly insidious because of how mdtraj handles radius overrides: `change_radii` is keyed on `atom.element.symbol`, and a dictionary keyed by **atom name is silently ignored rather than rejected**. A naive fix that swaps in name-keyed radii produces plausible-looking but wrong numbers for every bead.

SOURSOP instead computes CG SASA against the force field's own bead sizes, using **radius = σ/2**, where σ is the model's diagonal (i,i) pair sigma — i.e. the bead *diameter* from the model's LAMMPS parameter file. The `test_carbon_default_would_have_been_wrong` test pins this: the computed areas must *not* match the carbon fallback area `4π(1.7 + 1.4)²` for any residue.

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L1-L15), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L289-L301)

## The Data Layer: Bundled Sigma Tables and the Force-Field Registry

Bead sizes live in flat CSV files under `soursop/data/cg/<slug>-sigma.csv`, one per supported model. Every model in this family shares the same bead typing: types **1–20** are the solvent-exposed amino acids, types **21–40** are the "buried" copies these models define for residues sequestered inside folded domains, and types **41–44** are RNA nucleotides in the Mpipi variants. A model is therefore fully described by its per-residue-type sigma.

The CSV schema has five columns — `type`, `residue`, `one_letter`, `sigma_angstrom` (solvent-exposed), and `sigma_buried_angstrom`. In the Mpipi table, glycine is the smallest bead at σ ≈ 4.70 Å, tryptophan the largest amino acid at σ ≈ 7.07 Å, and the four RNA beads (RPA/RPC/RPG/RPU) sit around 8.2–8.5 Å.

Sources: [ssdata.py](soursop/ssdata.py#L281-L298), [mpipi-sigma.csv](soursop/data/cg/mpipi-sigma.csv#L1-L25)

The registry itself is **derived, not hard-coded**: `_discover_cg_forcefields()` lists `CG_SIGMA_DIR` and strips the `-sigma.csv` suffix, so dropping a new table into the directory registers the model automatically and the set of supported models cannot drift from the files actually shipped. The resulting `CG_FORCEFIELDS` tuple is the single source of truth for validation everywhere downstream.

Sources: [ssdata.py](soursop/ssdata.py#L294-L327)

The loader `get_cg_bead_sigmas(forcefield, buried=False)` reads the CSV into a `{residue_name: sigma_angstrom}` dict. Passing `buried=True` switches to the `sigma_buried_angstrom` column — the ~30% weaker bead types for buried residues — and rows without a buried value (RNA) are simply omitted. Results are memoised in a module-level cache keyed by `(forcefield, buried)`, and unknown slugs raise an `SSException` listing the valid options.

> [!TIP]
> The loader returns a fresh **copy** of the cached dict on every call. Mutating a returned sigma table cannot poison the module-level `_CG_SIGMA_CACHE` — and hence every subsequent CG-SASA radius — for the rest of the process. If you extend this pattern elsewhere, copy-on-return is the load-bearing detail.

Sources: [ssdata.py](soursop/ssdata.py#L329-L399), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L176-L186)

## The Computation Pipeline

To read the diagram below: it traces one call to `SSProtein.get_all_SASA()` on a coarse-grained chain, from resolution detection through the radii handoff to mdtraj, to the returned array. The key architectural decision is that the radii modification happens on a **throwaway topology**, never the protein's own.

```mermaid
flowchart TD
    A["get_all_SASA(...)"] --> B{"is_coarse_grained?"}
    B -- "no + forcefield given" --> X1["SSException"]
    B -- "yes" --> C{"forcefield resolved?"}
    C -- "explicit arg" --> E["arg overrides property"]
    C -- "cg_forcefield property" --> E
    C -- "neither" --> X2["SSException"]
    E --> F{"slug in CG_FORCEFIELDS?"}
    F -- "no" --> X3["SSException"]
    F -- "yes" --> G["get_cg_bead_sigmas(ff)\n(memoised, defensive copy)"]
    G --> H{"every residue\nhas a sigma?"}
    H -- "no (e.g. XXX)" --> X4["SSException"]
    H -- "yes" --> I["build throwaway topology,\nset element-keyed radii = sigma/2"]
    I --> J["mdtraj Shrake-Rupley\nprobe radius (default 1.4 A)"]
    J --> K["(n_frames x n_residues)\narray in A^2"]
```

Three behaviors in this pipeline are pinned by tests rather than documented by assertion alone. First, **mode collapse**: with one bead per residue, `mode="atom"` and `mode="residue"` return identical arrays, while the decomposed modes (`sidechain`, `backbone`) correctly raise because no backbone/sidechain split exists. Second, **isolation**: after a call, the protein's underlying topology still reports every atom as element `C` named `CA` — the radii-modified topology handed to mdtraj never leaks back. Third, **memoisation**: repeated calls with the same force field return cached results, but the cache is keyed on the force-field slug, so switching between `mpipi` and `hps-urry` mid-session yields genuinely different arrays.

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L240-L248), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L317-L339), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L325-L331)

## The API Surface

| API element | Type | Purpose |
|---|---|---|
| `SSProtein.is_coarse_grained` | property | `True` for one-bead-per-residue topologies; drives all guard rails |
| `SSProtein.cg_forcefield` | settable property | Declares the model for the protein; enables bare `get_all_SASA()` calls |
| `SSProtein.get_all_SASA(stride, forcefield, probe_radius, mode)` | method | Returns `(n_frames, n_residues)` SASA in Å² |
| `ssdata.get_cg_bead_sigmas(forcefield, buried=False)` | function | `{resname: sigma}` dict in Å; memoised |
| `ssdata.CG_FORCEFIELDS` | tuple | Valid slugs, auto-discovered from the data directory |
| `ssdata.CG_SIGMA_DIR` | path | Directory holding the `-sigma.csv` tables |

The `cg_forcefield` property implements **three-level precedence**: an explicit `forcefield=` argument wins over the property, the property (when set) enables bare calls, and setting the property to `None` restores the guard so a bare call raises again. The setting is user configuration rather than a cached result, so it survives `reset_cache()`.

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L193-L195), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L369-L394), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L397-L399), [ssdata.py](soursop/ssdata.py#L326-L327)

## Guard Rails: The Validation Matrix

The design philosophy is that **silent wrong answers are the worst outcome** — every ambiguous combination raises rather than guessing.

| Scenario | Behavior | Why |
|---|---|---|
| CG chain, no forcefield (arg or property) | `SSException` | No bead-size table is inferable |
| All-atom chain + `forcefield=` arg | `SSException` | A bead-diameter table is meaningless for all-atom radii |
| All-atom chain with `cg_forcefield` set | `SSException` | Same reasoning, via the property path |
| Unknown force-field slug | `SSException` | Lists valid options in the message |
| `mode="sidechain"/"backbone"/"all"` on CG | `SSException` | One bead *is* the whole residue |
| Residue with no table entry (e.g. `XXX`) | `SSException` | Refuses to fall back to a default radius |
| RNA beads on a protein-only model | `SSException` | Table lacks those rows |

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L198-L232), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L342-L361)

## Bundled Force Fields

Nine models ship with the package, in two families with distinct bead-size provenance.

| Slug | Family | Bead coverage | Sigma provenance |
|---|---|---|---|
| `mpipi`, `mpipi-gg` | Mpipi | 20 aa + 4 RNA | Mpipi-specific diameters |
| `mpipi-recharged` | Mpipi | 20 aa + poly-U RNA only | Mpipi-specific diameters |
| `kh`, `hps-kr`, `hps-urry`, `fb-hps`, `cation-pi-1`, `cation-pi-2` | HPS | 20 aa only | Shared Kim–Hummer van der Waals diameters |

Two consequences are worth internalizing. The HPS-family models are **byte-identical** in bead size, so their SASA outputs are `np.allclose` — a property the test suite exploits both as a physics check and as proof that the memoisation key is not collapsing distinct force fields onto one another. And every table covers all twenty canonical amino acids, with sigmas sanity-bounded to 3–12 Å and the buried/exposed variants agreeing within 5% relative tolerance.

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L33-L43), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L122-L168), [ssdata.py](soursop/ssdata.py#L283-L292)

## Correctness by Construction: The Analytic Invariant

The strongest guarantee in this subsystem is `test_isolated_bead_areas_are_analytic`. It builds an in-memory CG chain of beads spaced 100 Å apart — far beyond occlusion range — and asserts each bead's SASA equals the closed-form **4π(σ/2 + r_probe)²** with the default 1.4 Å probe. Because a glycine, alanine, and tryptophan bead must then produce three *distinct* areas in sigma order, this single test catches every plausible failure mode: radii never reaching mdtraj (element-keyed dict ignored), radii keyed on name instead of element, and sigma-table lookup returning zeros.

> [!TIP]
> When extending this subsystem to new force fields or new bead types, add the new residues to the analytic test rather than only a smoke test. The isolated-sphere invariant is the only check that distinguishes "correct per-residue radii" from "plausible aggregate output" — per-frame statistical checks on real trajectories cannot.

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L251-L286), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L304-L314)

## Worked Example

The typical session for a CG ensemble stored as `sigA_CG.xtc` looks like this:

```python
from soursop.sstrajectory import SSTrajectory

traj = SSTrajectory("sigA_CG.xtc", "sigA_CG.pdb")
protein = traj.proteinTrajectoryList[0]

protein.is_coarse_grained        # True

# Option A: per-call force field
sasa = protein.get_all_SASA(stride=1, forcefield="mpipi")
# -> np.ndarray, shape (n_frames, n_residues), units Angstrom^2

# Option B: declare once, call bare
protein.cg_forcefield = "mpipi-gg"
sasa = protein.get_all_SASA(stride=1)

# Data-layer access to the bead sizes themselves
from soursop.ssdata import get_cg_bead_sigmas, CG_FORCEFIELDS
sigmas = get_cg_bead_sigmas("mpipi")   # {"GLY": 4.695, ...}
```

Because a disordered CG chain never fully buries a bead, the mean SASA of every column of the result is strictly positive — a cheap sanity check on real ensembles.

Sources: [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L61-L78), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L240-L248), [test_cg_sasa.py](soursop/tests/test_cg_sasa.py#L369-L379)

## Where This Fits in SOURSOP

Coarse-grained SASA sits at the intersection of three other subsystems. The **throwaway-topology pattern** is a direct application of the read-only layering philosophy described in [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj), and the `SSProtein` surface it extends is introduced in [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein). Downstream, per-frame SASA arrays feed naturally into the re-weighting machinery — combine them with the weighted-mean reductions from [Frame Weights System](14-frame-weights-system) or use them as observables in [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting). For the all-atom SASA decomposition (backbone/sidechain, per-site accessibility) that the CG path deliberately refuses to emulate, see [PRE Profiles and Spin-Label Cloud Model](11-pre-profiles-and-spin-label-cloud-model).
