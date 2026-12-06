

Every polymer physics question begins with a deceptively simple one: *how big is this chain?* SOURSOP answers it with a family of whole-chain, per-frame observables — radius of gyration, end-to-end distance, the gyration tensor and its derived shape measures (asphericity, acylindricity, prolateness, the *t*-parameter), hydrodynamic radius, molecular volume, and the overlap concentration. This page explains where these live in the architecture, how they relate to one another mathematically, and what engineering guarantees SOURSOP wraps around them.

All of these quantities are methods on the **`SSProtein`** class — the core analysis object in soursop — and each one operates per-frame over a trajectory, returning NumPy arrays of shape `(n_frames,)` so that standard NumPy aggregation (`np.mean`, `np.std`, histogramming) applies directly [ssprotein.rst](docs/modules/ssprotein.rst#L12-L24).

## The Global Dimensions API Surface

The canonical, authoritative inventory of "global structural" observables is captured in the repository's own reference builder, `build_references.py`, which defines a `_global_structural` function enumerating every public observable meaningful at whole-chain level. This function doubles as ground truth for what the API offers [build_references.py](soursop/tests/build_reference/build_references.py#L139-L172):

| Method | Key parameters | Returns | Notes |
|---|---|---|---|
| `get_radius_of_gyration()` | `stride`, `weights`, `verbose` | `(n_frames,)` array | Rg per frame, in Å |
| `get_gyration_tensor()` | `verbose` | per-frame tensor data | Full 3×3-derived tensor analysis |
| `get_asphericity()` | `verbose` | `(n_frames,)` array | Shape anisotropy from tensor eigenvalues |
| `get_end_to_end_distance()` | `mode="CA"` or `"COM"` | `(n_frames,)` array | Terminal residue distance, two anchor modes |
| `get_hydrodynamic_radius()` | `mode="nygaard"` or `mode="kr"`; `distance_mode="CA"/"COM"` | `(n_frames,)` array | Two empirical models, two distance anchors |
| `get_t()` | — | `(n_frames,)` array | The *t*-parameter (relative shape anisotropy) |
| `get_molecular_volume()` | — | `(n_frames,)` array | Whole-chain volume estimate |
| `get_center_of_mass()` | `stride` | `(n_frames, 3)` array | Chain COM trajectory |
| `get_overlap_concentration()` | — | scalar | c* derived from mean Rg |
| `get_end_to_end_vs_rg_correlation()` | `mode="CA"/"COM"` | scalar | Correlation coefficient across frames |

Sources: [build_references.py](soursop/tests/build_reference/build_references.py#L139-L172), [ssprotein.rst](docs/modules/ssprotein.rst#L16-L16)

Two conventions hold across this entire family. First, **argument order is standardized**: methods accept `stride`, then `weights`, then `verbose`, in that order — a deliberate API contract declared at the top of `ssprotein.py` [ssprotein.py](soursop/ssprotein.py#L87-L90). Second, **distances are always reported in Ångströms**: where mdtraj stores nanometres, soursop multiplies by 10 at the boundary (the `unitcell` property documents this convention explicitly) [ssprotein.py](soursop/ssprotein.py#L523-L543).

## Obtaining an SSProtein Object

`SSProtein` objects are not constructed directly. You load a trajectory through `SSTrajectory`, which parses the system, splits it into individual protein chains, and exposes each as an `SSProtein` in `proteinTrajectoryList`. Each chain is then indexed from residue 0 — importantly, this index will not necessarily match residue numbers in the source PDB file [ssprotein.rst](docs/modules/ssprotein.rst#L8-L39).

```python
from soursop.sstrajectory import SSTrajectory
import numpy as np

# read in a trajectory
TrajObj = SSTrajectory('traj.xtc', 'start.pdb')

# get the first protein chain (this is an SSProtein object)
ProtObj = TrajObj.proteinTrajectoryList[0]

# mean end-to-end distance across all frames
mean_e2e = np.mean(ProtObj.get_end_to_end_distance())
```

This exact pattern — load, index the chain, call an observable, aggregate with NumPy — is the shape of essentially every global-dimension analysis in the repository's documentation [ssprotein.rst](docs/modules/ssprotein.rst#L26-L39). The constructor internally accepts either an `SSTrajectory` or a raw mdtraj trajectory and routes to the correct topology/coordinate access path, raising a `RuntimeError` for anything else [ssprotein.py](soursop/ssprotein.py#L174-L187).

## Radius of Gyration: The Workhorse Observable

The radius of gyration is the most-trajectory-consumed global observable in the repository, and its usage pattern is illustrated end-to-end in the ACTR analysis demo notebook. The workflow is deliberately thin: call `get_radius_of_gyration()` to get the per-frame array, then hand it to your own histogram/KDE machinery to build the ensemble distribution *p*(R<sub>g</sub>) [rg_analysis_of_actr.ipynb](demo_examples/actr_analysis/rg_analysis_of_actr.ipynb#L161-L184):

```python
CT = SSTrajectory(trajectory_file, topology_file)
CP = CT.proteinTrajectoryList[0]

# compute per-frame Rg
all_rg = CP.get_radius_of_gyration()
bins = np.arange(0, 55, 1)
```

The notebook then normalizes the histogram to obtain *p*(R<sub>g</sub>) and overlays a Gaussian kernel-density estimate for a smoothed curve — a standard ensemble-level summary of compaction heterogeneity [rg_analysis_of_actr.ipynb](demo_examples/actr_analysis/rg_analysis_of_actr.ipynb#L52-L104). Because Rg is a *whole-chain* property anchored only on atomic coordinates, it remains meaningful even on topologies where per-residue analyses fail — a distinction SOURSOP makes explicit when warning users about CA-less chains (see the coarse-grained section below) [ssprotein.py](soursop/ssprotein.py#L229-L236).

## The Gyration Tensor and Its Derived Shape Measures

Rg compresses a chain's shape into a single number; the **gyration tensor** preserves the directional information. The documentation positions the whole family — "radius of gyration, hydrodynamic radius, end-to-end distance, asphericity, acylindricity, prolateness, gyration tensor, and the *t*-parameter" — under a single category, *Global size and shape*, because they are not independent observables: the tensor is the parent quantity from which the shape measures derive [ssprotein.rst](docs/modules/ssprotein.rst#L16-L16).

The conceptual derivation chain works as follows. The gyration tensor is the covariance matrix of atomic (or residue) positions about the chain's center of mass. Diagonalizing it yields three principal eigenvalues λ₁ ≥ λ₂ ≥ λ₃, ordered from the longest to the shortest principal axis of the chain's cloud. Rg² is the sum of those eigenvalues (i.e., the trace), while the *ratios* between eigenvalues encode ellipsoidal anisotropy: asphericity measures deviation from spherical symmetry, acylindricity measures departure from a symmetric-top (cylindrical) shape, and the *t*-parameter normalizes anisotropy by overall size so that chains of different length can be compared [ssprotein.rst](docs/modules/ssprotein.rst#L16-L24).

```mermaid
flowchart TD
    A["Per-frame atomic coordinates<br/>(mdtraj trajectory)"] --> B["Chain center of mass<br/>get_center_of_mass()"]
    A --> C["Position vectors about COM"]
    B --> C
    C --> D["Gyration tensor T<br/>get_gyration_tensor()"]
    D --> E["Eigen-decomposition<br/>λ1 ≥ λ2 ≥ λ3"]
    E --> F["Rg² = λ1 + λ2 + λ3<br/>get_radius_of_gyration()"]
    E --> G["Asphericity<br/>get_asphericity()"]
    E --> H["t-parameter<br/>get_t()"]
    F --> I["Overlap concentration c*<br/>get_overlap_concentration()"]
```

The reference builder confirms that tensor, asphericity, and *t* are all computed independently and stored side by side in the regression pickles, with the tensor analysis invoked as `p.get_gyration_tensor(verbose=False)` and shape measures as `p.get_asphericity(verbose=False)` [build_references.py](soursop/tests/build_reference/build_references.py#L141-L157). Because all of these are per-frame arrays, ensemble analysis is a pure NumPy exercise — no additional soursop machinery required [ssprotein.rst](docs/modules/ssprotein.rst#L24-L24).

> [!TIP]
> The derived-quantity hierarchy has a practical consequence: if you need Rg *and* shape descriptors for the same ensemble, computing them from a single `get_gyration_tensor()` call is the architecturally consistent route — all scalar shape measures are, by definition, functions of the same eigen-decomposition, guaranteeing they describe mutually consistent per-frame geometry.

## End-to-End Distance: Two Anchoring Modes

`get_end_to_end_distance()` offers a `mode` switch between `"CA"` and `"COM"` — measuring the distance between either the terminal alpha-carbons or the terminal residues' centers of mass. Both variants are treated as first-class observables and stored separately in the regression references, so the choice of anchor is a documented, numerically tracked behavior rather than an incidental detail [build_references.py](soursop/tests/build_reference/build_references.py#L159-L164).

The two modes answer slightly different questions, and the repository goes further by providing `get_end_to_end_vs_rg_correlation()` — again in both CA and COM flavors — which quantifies how coupled the chain's longitudinal extension is to its overall compaction across the ensemble [build_references.py](soursop/tests/build_reference/build_references.py#L166-L171):

| Aspect | `mode="CA"` | `mode="COM"` |
|---|---|---|
| Anchor atoms | Terminal C-alpha atoms | Terminal residue centers of mass |
| Sensitivity | Single-atom positional noise | Averaged over all terminal-residue atoms |
| Typical use | All-atom trajectories | Coarse-grained or flexible termini |
| Regression coverage | Stored as `get_end_to_end_distance__CA` | Stored as `get_end_to_end_distance__COM` |

Sources: [build_references.py](soursop/tests/build_reference/build_references.py#L159-L171)

## Hydrodynamic Radius and Molecular Volume

Two empirical routes to the hydrodynamic radius coexist in the API, and the reference builder exercises all three meaningful parameter combinations: the Nygaard model (`mode="nygaard"`), and the KR model (`mode="kr"`) with a further `distance_mode` choice between CA positions and residue centers of mass [build_references.py](soursop/tests/build_reference/build_references.py#L145-L156). This combinatorial coverage — three distinct hydrodynamic-radius variants stored as three distinct reference keys — signals that the mode selection is not cosmetic: the models yield systematically different values, and any change to their numerics is caught by regression testing. Molecular volume, computed by `get_molecular_volume()`, rounds out the size family with a volumetric complement to the linear Rg and Re measures [build_references.py](soursop/tests/build_reference/build_references.py#L157-L158).

## Overlap Concentration: From Size to Concentration Scale

The overlap concentration c* marks where chains begin to collide in trans — the concentration at which polymer solutions transition from dilute to semi-dilute behavior. Its implementation lives in the dedicated polymer-physics micro-module `sspolymer.py`: the function takes Rg in Ångströms, converts to meters, computes the spherical excluded volume (4/3)πr³, converts to litres, and inverts per Avogadro's number to yield molar units [sspolymer.py](soursop/sspolymer.py#L17-L54).

> [!TIP]
> The code carries a subtle but consequential detail: the Avogadro constant used is the *exact* 2019 SI redefinition value, 6.02214076×10²³ — the comment notes the previous truncated value (6.023×10²³) introduced a 0.014% systematic error in every returned c*. If you are comparing soursop's overlap concentrations against legacy literature values or older package versions, this calibration difference is the likely explanation.

On the `SSProtein` API, `get_overlap_concentration()` wraps this module function and is stored in the regression references as a single scalar per trajectory — a reminder that c* is an ensemble-level property derived from the mean Rg, not a per-frame series [build_references.py](soursop/tests/build_reference/build_references.py#L165-L165).

## The Engineering Substrate: Caching and Safety

None of these observables is a naive pass-through to mdtraj. `SSProtein` wraps them in a memoization architecture whose invariants directly affect numerical reliability. Three verified mechanisms matter for users of the global-dimensions API:

**Memoized atom lookups.** mdtraj's `topology.select()` is, in the maintainers' words, "*really* expensive" — so soursop converts atom/residue lookup into a dynamic O(1) operation via an internal cache, "greatly improving the performance of a number of different methods in the process." Sequence lists, per-residue centers of mass, CA index tables, and SASA results are all initialized on demand and cached [ssprotein.py](soursop/ssprotein.py#L1086-L1159), [ssprotein.py](soursop/ssprotein.py#L287-L298).

**Read-only cached arrays.** A historical bug motivated a defensive layer: cached NumPy arrays handed back by reference were corrupted by callers mutating them in place (e.g., `com -= com.mean(axis=0)`), silently poisoning every later analysis on the object. All cached arrays now pass through a `_readonly()` helper that sets `flags.writeable = False`, converting that failure mode into an immediate, loud `ValueError` [ssprotein.py](soursop/ssprotein.py#L65-L74).

**Cache reset.** `reset_cache()` discards every memoized value and re-derives the topology tables — the documented use cases are in-place trajectory mutation and cold-vs-warm performance profiling, with the docstring's own example being a cold-cache `get_radius_of_gyration()` call [ssprotein.py](soursop/ssprotein.py#L241-L263).

```mermaid
flowchart LR
    U["User code"] --> ST["SSTrajectory<br/>(I/O, chain splitting)"]
    ST --> SP["SSProtein<br/>(per-chain analysis API)"]
    SP --> MT["mdtraj trajectory + topology<br/>(coordinates, selections)"]
    SP --> PY["sspolymer<br/>(overlap concentration)"]
    SP --> TL["sstools / ssutils<br/>(validation, models)"]
    MT --> SP
    PY --> SP
    TL --> SP
```

A final coarse-grained consideration: one-bead-per-residue chains (Mpipi, HPS, KH-style models) are auto-detected at construction and get a specialized fast-path initialization where each residue *is* its own CA bead [ssprotein.py](soursop/ssprotein.py#L300-L312), [ssprotein.py](soursop/ssprotein.py#L1065-L1082). If a topology has no CA atoms at all, construction proceeds with a warning that "only whole-chain properties such as the radius of gyration are meaningful" — making the global-dimensions family the uniquely reliable subset of the API on unconventional topologies [ssprotein.py](soursop/ssprotein.py#L229-L236).

## Numerical Regression Protection

Every observable in this family is pinned by committed reference pickles. The builder computes each observable over the full trajectory but saves only ten evenly-spaced snapshot frames per trajectory (the save stride is recorded in the pickle's metadata), across a suite of five trajectories spanning all-atom (ctl9, ntl9, gs6) and coarse-grained (sigA, synth_1) resolutions [build_references.py](soursop/tests/build_reference/build_references.py#L23-L43), [build_references.py](soursop/tests/build_reference/build_references.py#L91-L97).

The companion test harness reloads each pickle, recomputes the observables live, and walks every leaf of the dictionary tree with tolerances of `RTOL = 1e-5` and `ATOL = 1e-8` — calibrated, per the test comments, to absorb floating-point drift across mdtraj/numpy/BLAS versions while still flagging any real behavioural regression, with special care for small-magnitude observables [test_reference_observables.py](soursop/tests/test_reference_observables.py#L36-L44). The practical guarantee for you as a consumer: the Rg, tensor, asphericity, hydrodynamic radius, and end-to-end values you compute today are bit-for-bit comparable to those computed by any future soursop version that passes CI.

## Where to Go Next

The global-dimensions family answers *how big and how anisotropic*; the natural next questions in soursop's polymer-physics stack are about *scaling behaviour with sequence separation* — internal scaling profiles and the exponent ν — covered in [Polymer Scaling and Exponent Estimation](7-polymer-scaling-and-exponent-estimation), and *local vs. long-range structure* via [Contact and Distance Maps](8-contact-and-distance-maps). If your starting point is the trajectory-loading layer itself, begin with [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein), and if you plan to reweight ensembles against experimental Rg data, the `weights` argument pervasive in this API is documented in [Frame Weights System](14-frame-weights-system).
