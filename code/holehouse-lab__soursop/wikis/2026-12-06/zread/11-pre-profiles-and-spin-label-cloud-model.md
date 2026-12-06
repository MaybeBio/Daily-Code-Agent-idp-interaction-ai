

The `soursop.sspre` module computes synthetic paramagnetic relaxation enhancement (PRE) observables from simulated ensembles, making trajectory predictions directly comparable to solution NMR spin-label experiments. This page documents the module's architecture: the `SSPRE` wrapper class, the Solomon–Bloembergen relaxation physics, the two paramagnetic-center models (the classic point model and the coarse-grained spin-label cloud that is the default since SOURSOP 2.0.2), and the steric-exclusion machinery that keeps the synthetic label out of the protein interior. All calculation logic lives in a single file, `soursop/sspre.py` (882 lines), with a single public class.

Prerequisite: you should be comfortable with the [SSProtein/SSTrajectory](3-core-concepts-sstrajectory-and-ssprotein) core objects and the [layering-on-MDTraj architecture](5-architecture-overview-layering-on-mdtraj).

Sources: [sspre.py](soursop/sspre.py#L17-L23), [sspre.rst](docs/modules/sspre.rst#L8-L15)

## Physical Model and the Two Observables

In a PRE experiment, a nitroxide spin label (typically MTSL attached to a cysteine) is introduced at a chosen sequence position; the unpaired electron accelerates transverse relaxation of nearby backbone amide protons, attenuating their HSQC peak intensities. `SSPRE` returns two observables per residue, computed from the same intermediate quantity: the **intensity ratio** `I_para/I_dia`, which lies in `[0, 1]` (near 0 → residue close to the label; near 1 → relaxation dominated by non-label mechanisms), and **gamma** (Γ₂), the spin-label-induced amide-proton relaxation rate in s⁻¹, which is an experimentally comparable observable in its own right.

Sources: [sspre.py](soursop/sspre.py#L146-L163), [sspre.py](soursop/sspre.py#L330-L353), [sspre.rst](docs/modules/sspre.rst#L10-L15)

The physics follows the Solomon–Bloembergen framework as applied by Meng, Lyle, Luan, Raleigh & Pappu (PNAS 2013), Das, Huang, Phillips, Kriwacki & Pappu (PNAS 2016), and Peran, Holehouse, Carrico, Pappu, Bilsel & Raleigh (PNAS 2019). For a residue at distance *r* from the paramagnetic center, the relaxation contribution is `PREFACTOR / r⁶` where

```
PREFACTOR = (4·τ_c + 3·τ_c / (1 + ω_H²·τ_c²)) · K_IN_NM6
```

with `K_IN_NM6 = 1.23e-32 × 1e42` being the dipolar constant expressed in nm⁶·s⁻² and τ_c in seconds. This prefactor is computed **once** in the constructor and reused for every residue and every frame.

Sources: [sspre.py](soursop/sspre.py#L25-L29), [sspre.py](soursop/sspre.py#L283-L292)

The intensity ratio is then derived from gamma via the standard pulse-sequence expression `(R_2D·exp(−Γ₂·t_delay)) / (R_2D + Γ₂)`, where `t_delay` is converted from ms to seconds before use.

Sources: [sspre.py](soursop/sspre.py#L557-L567)

> [!TIP]
> **Averaging order is load-bearing.** The `r⁻⁶` mapping is non-linear, so `⟨PREFACTOR/r⁶⟩` ≠ `PREFACTOR/⟨r⟩⁶`. The code averages the relaxation rate *per frame* (and, in the cloud model, *per cloud bead*) and only then averages — averaging distances first would systematically bias profiles toward the label. The docstring flags this explicitly as the reason the loop structure matters.

Sources: [sspre.py](soursop/sspre.py#L533-L555), [sspre.py](soursop/sspre.py#L354-L357)

## Constructor and Experimental Parameters

`SSPRE(SSProteinObject, tau_c, t_delay, R_2D, W_H)` binds a **read-only** `SSProtein` (enforced by type check raising `SSException`; the class deliberately never mutates the bound protein) and four experimental parameters. The constructor runs non-blocking sanity checks — each emits an `SSWarning` when a value falls far outside its physiological range, but analysis proceeds:

| Parameter | Unit | Typical value | Warning band | Role in physics |
|---|---|---|---|---|
| `tau_c` | ns | ~5 | 0.01–100 | Effective rotational correlation time in spectral density |
| `t_delay` | ms | ~15 | 0.01–100 | Total INEPT delay in the HSQC pulse sequence |
| `R_2D` | Hz | ~10 | 0.01–100 | Diamagnetic transverse relaxation rate of backbone amides |
| `W_H` | rad/s | `2π·600e6` ≈ 3.77e9 | 1.5e9–1e12 | Proton Larmor frequency, **angular** |

Sources: [sspre.py](soursop/sspre.py#L174-L266), [sspre.rst](docs/modules/sspre.rst#L21-L34)

The `W_H` check deserves attention: the spectral-density term evaluates `J(ω_H) = 3τ_c/(1 + ω_H²τ_c²)`, so the value passed is used directly as an *angular* frequency. Passing the linear frequency (e.g. `600e6` instead of `2π·600e6`) makes the dispersive term a factor of `(2π)² ≈ 39.5` too small, overestimating γ by roughly 7% at τ_c = 5 ns. The warning band's lower bound of 1.5e9 is deliberately set below the smallest plausible angular frequency yet above the largest plausible linear frequency, so 1.0–1.2 GHz magnets passed as linear values are still caught.

Sources: [sspre.py](soursop/sspre.py#L201-L218), [sspre.py](soursop/sspre.py#L268-L281), [sspre.rst](docs/modules/sspre.rst#L36-L46)

> [!TIP]
> The historical 2019 reference profiles in the test suite were generated with `W_H = 850000000` — a linear-looking value. `SSPRE` now warns on exactly this input; the tests silence the warning module-wide via a `pytestmark` filter purely to reproduce the committed reference CSVs. Do not copy `850000000` into new analyses.

Sources: [test_sspre.py](soursop/tests/test_sspre.py#L13-L17), [test_sspre.py](soursop/tests/test_sspre.py#L27-L45)

## Architecture: Two Models, One Code Path

`SSPRE` exposes one public method, `generate_PRE_profile`, which dispatches between two paramagnetic-center models. Since SOURSOP **2.0.2** the label-cloud model is the default (`use_label=True`); `use_label=False` reproduces the pre-2.0.2 point-at-CB behavior exactly — a documented breaking change because the two models produce measurably different profiles.

```mermaid
flowchart LR
    subgraph INPUT["Input layer (read-only)"]
        T["SSTrajectory"] --> P["SSProtein"]
    end
    P --> S["SSPRE __init__"]
    S --> PF["PREFACTOR precomputed<br/>from tau_c, W_H"]
    S --> G["generate_PRE_profile(label_position, ...)"]
    G -->|"use_label=False"| PM["Point model:<br/>CB-to-N r^-6 per frame"]
    G -->|"use_label=True (default)"| LC["Label-cloud model:<br/>per-frame bead cloud + sterics"]
    PM --> GA["gamma list (s^-1 per residue)"]
    LC --> GA
    GA --> IR["Intensity ratio<br/>R2D*exp(-g*t)/(R2D+g)"]
    IR --> OUT["(profile, gamma) tuple"]
```

Sources: [sspre.py](soursop/sspre.py#L315-L329), [sspre.py](soursop/sspre.py#L359-L367), [sspre.rst](docs/modules/sspre.rst#L17-L19)

The point model path is a thin loop: for each CA-containing residue (from the public `resid_with_CA` property, which also works for coarse-grained one-bead chains), it fetches the label-position-to-target distance trajectory via `get_inter_residue_atomic_distance`, converts Å→nm, and accumulates `mean(PREFACTOR / r⁶_nm)`. A degenerate zero distance (e.g. coincident CA/CA on a coarse-grained chain) yields `nan` rather than an infinite rate.

Sources: [sspre.py](soursop/sspre.py#L499-L555)

## The Spin-Label Cloud Model (Default Since 2.0.2)

The cloud model replaces the point paramagnetic center with a **coarse-grained cloud of `n_label_conformers` beads** (default 100) placed a fixed `label_distance` (default 7.0 Å) from the anchor atom, mimicking MTSL nitroxide geometry without requiring an all-atom rotamer library. The defaults are not heuristic guesses: they were measured from the MTSSL 175K X1X2 rotamer library shipped with DEER-PREdict — across 46 rotamers the Boltzmann-weighted CB→nitroxide-electron distance is 7.0 ± 1.0 Å and the CA→CB vs. CB→electron angle is 84 ± 25° (range 34–134°). A bead at ~7 Å in a wide cone that excludes the backward (toward-backbone) direction reproduces this geometry at negligible cost.

Sources: [sspre.py](soursop/sspre.py#L30-L64), [sspre.py](soursop/sspre.py#L389-L417)

Cloud generation is fully deterministic — there is no RNG anywhere. Two module-level helpers make this work:

| Helper | Mechanism | Purpose |
|---|---|---|
| `_fibonacci_cap_directions(n, half_angle)` | Fibonacci lattice with z uniform in `[cos(half_angle), 1]` (uniform in *solid angle*) | Deterministic, near-uniform bead directions on a spherical cap about +z; `half_angle=180` gives the full sphere |
| `_rotation_from_z(axis)` | Rodrigues-style construction with degenerate parallel/antiparallel handling | Maps +z onto the instantaneous CA→CB axis for each frame |

Sources: [sspre.py](soursop/sspre.py#L86-L143), [test_sspre.py](soursop/tests/test_sspre.py#L62-L92)

The per-frame pipeline in `__generate_label_cloud_gamma` is where geometry, sterics, and averaging meet:

```mermaid
flowchart TD
    A["anchor_xyz frame f"] --> B{"oriented?<br/>anchor ≠ CA and CA exists"}
    B -->|"yes"| C["axis = anchor - CA"]
    C --> D["R = rotation_from_z(axis)"]
    D --> E["dirs = base_dirs @ R.T"]
    B -->|"no"| F["dirs = base_dirs<br/>(isotropic sphere)"]
    E --> G["beads = anchor + 0.7nm * dirs"]
    F --> G
    G --> H["d_ij: bead-to-CA distances<br/>(n_conf, n_ca)"]
    H --> I{"label_steric"}
    I -->|"soft (default)"| J["w_i = exp(-clip(sum (r_b/d_ij)^k))<br/>WCA-like repulsive wall"]
    I -->|"hard"| K["w_i = 1 if min_j d_ij >= r_b else 0"]
    J --> L["weighted avg of PREFACTOR/r^6<br/>across beads, per residue"]
    K --> L
    L --> M["uniform mean over frames -> gamma"]
```

Sources: [sspre.py](soursop/sspre.py#L646-L706), [sspre.py](soursop/sspre.py#L800-L861)

Key implementation details verified in the loop:

- **Orientation fallback**: if the anchor *is* CA (coarse-grained bead) or no distinct CB exists, the cone argument is ignored and the cloud becomes an isotropic sphere.
- **Vectorized prefetch**: target-atom coordinates for *all* residues are fetched once before the frame loop, and CA coordinates of every non-label residue are stacked into a `(n_frames, n_ca, 3)` array — bead-to-CA sterics then cost one vectorized norm per frame.
- **O(1) atom lookup**: coordinates come from SOURSOP's memoized `__residue_atom_lookup` rather than a fresh `topology.select()` per call; the comment notes that per-call topology selects would dominate runtime on large proteins.
- **Fully-excluded frames** (total weight ≤ 1e-12) are dropped from the frame count; if *every* frame is fully excluded, an `SSException` is raised rather than silently returning NaNs.
- **Residues lacking the target atom** (e.g. a proline queried for an amide atom) are reported as `nan` in both outputs.

Sources: [sspre.py](soursop/sspre.py#L601-L629), [sspre.py](soursop/sspre.py#L750-L798), [sspre.py](soursop/sspre.py#L829-L861), [sspre.py](soursop/sspre.py#L863-L881)

## Steric Exclusion: Soft Wall vs. Hard Cutoff

Steric exclusion is **always** applied under the cloud model — this mimics the rotamer-pruning DEER-PREdict applies and prevents the label cloud from being placed through the protein interior (critical for folded/compact chains). Two modes are supported:

| Aspect | `'soft'` (default) | `'hard'` |
|---|---|---|
| Weighting rule | `w_i = exp(−Σ_j (r_bead/d_ij)^stiffness)` — smooth WCA-like wall against CA atoms | Binary 0/1: bead kept only if it clears *every* non-label CA by `r_bead` |
| Limiting behavior | Reduces to hard cutoff as `stiffness → ∞` (verified numerically: stiffness 120 matches hard within 0.02) | — |
| Sensitivity to `label_bead_radius` | ~3× less sensitive; one radius works across folded and disordered chains | Requires regime-dependent radius (folded ≈ 6 Å, IDPs smaller) |
| Calibration | Marginally more accurate on a dataset-balanced basis against DEER-PREdict across 85 disordered + ~2700 folded label sites | — |
| Default parameters | `label_bead_radius=5.5` Å, `stiffness=6.0` | Radius chosen per regime |

Sources: [sspre.py](soursop/sspre.py#L44-L83), [sspre.py](soursop/sspre.py#L450-L468), [test_sspre.py](soursop/tests/test_sspre.py#L145-L181)

The exponent is clipped at 700 in `np.exp` to avoid overflow, and frame weights are normalized *within* each frame — matching DEER-PREdict's convention of normalizing rotamer weights per frame before averaging gamma over frames.

Sources: [sspre.py](soursop/sspre.py#L834-L861)

## Parameter Reference for `generate_PRE_profile`

| Parameter | Default | Constraint (SSException if violated) | Notes |
|---|---|---|---|
| `label_position` | required | Must be a residue of the chain | Should contain a CB unless `spin_label_atom` is changed |
| `spin_label_atom` | `'CB'` | Must exist on the labelled residue | Anchor atom for the cloud |
| `target_relaxation_atom` | `'N'` | Must exist in ≥1 residue; NaN elsewhere | Change strongly discouraged |
| `use_label` | `True` | — | `False` = legacy point model |
| `label_distance` | 7.0 Å | Finite and > 0 | Mean CB→electron distance of MTSSL library |
| `label_cone_angle` | 130° | ∈ [0, 180] | Half-angle about CA→CB; ignored for isotropic fallback |
| `n_label_conformers` | 100 | ≥ 1 | Cloud size; deterministic |
| `label_bead_radius` | 5.5 Å | ≥ 0 | Steric scale, not a CA-CA contact distance |
| `label_steric` | `'soft'` | ∈ {'hard', 'soft'} | Invalid strings rejected |
| `label_wall_stiffness` | 6.0 | > 0 (soft only) | Larger = sharper wall |

Sources: [sspre.py](soursop/sspre.py#L369-L468), [sspre.py](soursop/sspre.py#L708-L736), [sspre.py](soursop/sspre.py#L480-L497)

## Coarse-Grained Trajectory Support

`__coarse_grained_atoms` transparently remaps all-atom defaults so the same API works across resolutions:

| Chain type | Anchor (`'CB'` →) | Target (`'N'` →) | Cloud geometry |
|---|---|---|---|
| All-atom | `'CB'` | `'N'` | Cone about CA→CB |
| One-bead CG (CA only) | `'CA'` | `'CA'` | Isotropic sphere about the bead |
| Two-bead CG (CA/CB) | `'CB'` (kept) | `'CA'` | Cone about CA→CB |
| SWAN | `'CB'` | `'CA'` | Cone about CA→CB |

Explicitly chosen atom names are left untouched, and a label/target coincidence in the point model yields `nan` for that residue rather than an infinite rate.

Sources: [sspre.py](soursop/sspre.py#L569-L599), [sspre.py](soursop/sspre.py#L398-L411), [sspre.py](soursop/sspre.py#L738-L747)

## Usage Workflow

The canonical workflow extracts an `SSProtein` from an `SSTrajectory`, binds it with experimental parameters, then generates profiles per label site:

```python
import numpy as np
from soursop.sstrajectory import SSTrajectory
from soursop.sspre import SSPRE

TrajOb = SSTrajectory('traj.xtc', 'start.pdb')
protein = TrajOb.proteinTrajectoryList[0]

# 600 MHz magnet: tau_c=5 ns, t_delay=16 ms, R_2D=10 Hz, ANGULAR Larmor frequency
pre = SSPRE(protein, tau_c=5, t_delay=16, R_2D=10, W_H=2*np.pi*600e6)

# spin label at residue 42 — calibrated cloud model by default
intensity_ratio, gamma2 = pre.generate_PRE_profile(label_position=42)

# legacy point-at-CB behavior (SOURSOP <= 2.0.1)
ratio_pt, gamma_pt = pre.generate_PRE_profile(label_position=42, use_label=False)
```

Both returned lists have one entry per CA-containing residue in ascending order, and `len(profile) == len(gamma)` holds by construction. Performance is strong enough for ensemble-scale use: sub-10 s on a ~6000-frame ensemble.

Sources: [sspre.py](soursop/sspre.py#L165-L170), [sspre.py](soursop/sspre.py#L225-L229), [sspre.py](soursop/sspre.py#L470-L497), [sspre.py](soursop/sspre.py#L354-L357), [sspre.rst](docs/modules/sspre.rst#L21-L34)

## Validation and Testing Discipline

The test suite pins three independent invariants: (1) **backward compatibility** — point-model profiles across six label positions of CTL9 are checked against committed 2019 reference CSVs with a 0.02 tolerance; (2) **mathematical correctness** of the geometry helpers (unit norms, cap angle bounds, proper-rotation determinants, determinism); and (3) **behavioral contracts** of the cloud model — default equality with explicit `use_label=True`, boundedness in `[0, 1]`, strong correlation (> 0.8) yet non-identity with the point model, monotonic steric sensitivity to `label_bead_radius`, soft→hard convergence at high stiffness, and `SSException` on invalid steric modes.

Sources: [test_sspre.py](soursop/tests/test_sspre.py#L23-L54), [test_sspre.py](soursop/tests/test_sspre.py#L95-L142), [test_sspre.py](soursop/tests/test_sspre.py#L145-L192)

## Relation to the Wider Package and Next Steps

`SSPRE` follows the same read-only-wrapper pattern as the other forward models: it consumes a bound `SSProtein` plus experimental parameters and emits synthetic observables for downstream comparison — the same contract as [NMR Observables and Chemical Shifts](10-nmr-observables-and-chemical-shifts) and [HDX Protection Factors](12-hdx-protection-factors). Its ensemble-averaging scheme composes naturally with the weighting machinery described in [Frame Weights System](14-frame-weights-system) if you need reweighted PRE predictions, and its coarse-grained atom substitution shares the CG-residue infrastructure used by [Coarse-Grained SASA Calculation](13-coarse-grained-sasa-calculation). For performance context on the memoized atom lookups the cloud model depends on, see [Lazy Loading and Performance Design](22-lazy-loading-and-performance-design); the numerical comparison of ensemble predictions against SAXS data follows the same reweighting patterns documented in [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting).
