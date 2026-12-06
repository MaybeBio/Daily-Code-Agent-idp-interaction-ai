

This page documents SOURSOP's hydrogen–deuterium exchange (HDX) forward model in `soursop/sshdx.py`. The module predicts **per-residue ln(protection factor)** — ln P — for backbone amide exchange directly from a structural ensemble, using the empirical **Best–Vendruscolo relation**. Unlike the sequence-based NMR chemical-shift predictors covered in [NMR Observables and Chemical Shifts](10-nmr-observables-and-chemical-shifts), HDX protection factors are *structure-derived*: they quantify burial (heavy-atom contacts) and hydrogen bonding around each exchangeable amide. The output shape is deliberately engineered — `(n_frames, n_residues)` per-frame arrays — so the result plugs straight into the BME and COPER reweighters described in [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) and [COPER Ensemble Reweighting](16-coper-ensemble-reweighting).

The module exposes exactly three public functions — `compute_Nc`, `compute_Nh`, and `compute_protection_factors` — plus a set of module-level constants encoding the published Best–Vendruscolo parameterisation. Everything else (backbone amide resolution, chain-aware exclusion logic, unit validation) is private machinery that enforces the conventions described below.

Sources: [sshdx.py](soursop/sshdx.py#L13-L89), [hdx.rst](docs/modules/hdx.rst#L8-L28)

## The Best–Vendruscolo Forward Model

The core equation is a linear combination of two per-residue structural descriptors plus an intercept:

```
ln P_i  =  beta_c · N_c(i)  +  beta_h · N_h(i)  +  beta_0
```

where, for each residue `i` carrying a genuine backbone amide N–H:

- **`N_c(i)`** — the number of *heavy atoms* in the protein within `contact_cutoff` (default **6.5 Å**) of the amide N of residue `i`, ignoring residues at sequence separation `|i − j| ≤ exclude_neighbours` (default 2). The paper defines `N_c` without a neighbour exclusion; the `|i−j| ≤ 2` exclusion is the convention of the Best lab's HDXer reference implementation.
- **`N_h(i)`** — the number of hydrogen bonds formed by the amide H of residue `i`. Best & Vendruscolo identify a hydrogen bond as "a cutoff of 2.4 Å between the donor hydrogen and the acceptor", and the default `'distance'` method counts **every protein oxygen** (backbone carbonyl, sidechain, carboxylate — any residue) within `hbond_cutoff` (default **2.4 Å**) of the amide H, with no sequence-separation exclusion.

Both counts are computed **per frame per residue**, so the descriptors propagate frame-level information through to the ensemble statistics rather than collapsing it at the source. The published coefficients — `beta_c = 0.35`, `beta_h = 2.0`, `beta_0 = 0.0` — were fitted by Best & Vendruscolo on globular proteins (*Structure* **14**, 97–106, 2006) and are encoded as module defaults:

| Constant | Value | Role |
|---|---|---|
| `DEFAULT_BETA_C` | `0.35` | Heavy-atom contact weight |
| `DEFAULT_BETA_H` | `2.0` | H-bond weight |
| `DEFAULT_BETA_0` | `0.0` | Intercept |
| `DEFAULT_CONTACT_CUTOFF_NM` | `0.65` (= 6.5 Å) | `N_c` distance cutoff |
| `DEFAULT_EXCLUDE_NEIGHBOURS` | `2` | Sequence-separation exclusion for `N_c` |
| `DEFAULT_HBOND_CUTOFF_NM` | `0.24` (= 2.4 Å) | `N_h` amide-H↔oxygen cutoff |

Sources: [sshdx.py](soursop/sshdx.py#L13-L52), [sshdx.py](soursop/sshdx.py#L104-L125)

## From Ensemble to ln(P): Data Flow

The pipeline is a strict linear composition: topology scanning resolves *which* atoms matter, geometry kernels count *how many* contacts/H-bonds per frame, and a linear combination produces ln(P). The final optional step collapses the frame axis only when the caller supplies weights. Prerequisites: the top layer is the public API you call; the middle layer is where all structural interpretation happens; the bottom layer is mdtraj geometry primitives operating on the loaded trajectory.

```mermaid
flowchart TD
    A["SSTrajectory / SSProtein<br/>(all-atom ensemble)"] --> B["compute_protection_factors"]
    B --> C["compute_Nc<br/>heavy-atom contacts per frame"]
    B --> D["compute_Nh<br/>amide-H H-bonds per frame"]
    C --> E["_backbone_nh_map<br/>exchangeable amide N+H indices"]
    D --> E
    C --> F["_heavy_atom_residue_map<br/>atomic_number > 1 atoms"]
    D --> G["_oxygen_atom_map / _backbone_carbonyl_o_map<br/>acceptor sets"]
    E --> H["md.compute_distances<br/>periodic=False, nm"]
    F --> H
    G --> H
    C --> I["Nc (n_frames, n_res)"]
    D --> J["Nh (n_frames, n_res)"]
    I --> K["lnP = βc·Nc + βh·Nh + β0"]
    J --> K
    K --> L{"weights supplied?"}
    L -->|No| M["per-frame (n_frames, n_res)"]
    L -->|Yes| N["weighted_mean → (n_res,)"]
    M --> O["BME / COPER reweighters"]
    N --> P["direct comparison to exp. ln(P)"]
```

Three implementation invariants hold across the whole pipeline. First, all geometry uses **plain Euclidean distances with `periodic=False`** — consistent with the rest of SOURSOP, which assumes non-periodic ensembles. Second, both `compute_Nc` and `compute_Nh` operate on the **same residue list** produced by `_backbone_nh_map`; `compute_protection_factors` explicitly cross-checks this with `np.array_equal` and raises `SSException` on any inconsistency. Third, hydrogens are identified by **atomic number (`<= 1`), not element symbol**, so deuterated topologies no longer count deuterons as heavy atoms.

Sources: [sshdx.py](soursop/sshdx.py#L300-L373), [sshdx.py](soursop/sshdx.py#L587-L615), [sshdx.py](soursop/sshdx.py#L239-L258)

## Public API Summary

All three functions return `(residue_indices, array)` pairs so the caller always knows the per-residue mapping — the residue list is *not* trivially `range(n_residues)` because ineligible residues are dropped. All three accept `stride` for frame subsampling.

| Function | Signature essentials | Returns | Purpose |
|---|---|---|---|
| `compute_Nc` | `(protein, contact_cutoff=0.65, exclude_neighbours=2, stride=1)` | `(res_idx, Nc)` with `Nc.shape == (n_frames, n_res)`, int | Per-frame heavy-atom contact count |
| `compute_Nh` | `(protein, exclude_neighbours=None, stride=1, hbond_method='distance', hbond_cutoff=0.24)` | `(res_idx, Nh)`, int | Per-frame amide-H H-bond count |
| `compute_protection_factors` | `(protein, beta_c=0.35, beta_h=2.0, beta_0=0.0, ..., weights=False, etol=1e-7, hbond_method, hbond_cutoff, hbond_exclude_neighbours)` | `(res_idx, lnP)` — `(n_frames, n_res)` or `(n_res,)` with weights | Full Best–Vendruscolo ln(P) |

`compute_protection_factors` composes the other two: it calls `compute_Nc` and `compute_Nh`, verifies their residue lists agree, evaluates the linear combination in float64, then applies the package-wide weights contract — `validate_weights(weights, n_frames, stride=stride, etol=etol)` — collapsing the frame axis via `weighted_mean` only when weights are supplied. Note the parameter decoupling: `exclude_neighbours` governs `N_c` only, while `hbond_exclude_neighbours` (default `None`, meaning "use the method's own convention") governs `N_h` only.

Sources: [sshdx.py](soursop/sshdx.py#L517-L615), [hdx.rst](docs/modules/hdx.rst#L21-L37)

## The Two H-Bond Definitions

`compute_Nh` is the only place where SOURSOP's HDX module makes a genuinely consequential modelling choice, and it offers two methods via the `hbond_method` keyword. The default changed in 2.0.6: prior releases implemented only the backbone-only geometric definition.

| | `'distance'` (default) | `'wernet-nilsson'` (legacy) |
|---|---|---|
| **Origin** | Best–Vendruscolo paper as implemented in HDXer | SOURSOP ≤ 2.0.5 definition |
| **Acceptors** | Every protein **oxygen** — backbone carbonyl, sidechain, carboxylate, any residue | Backbone carbonyl O only |
| **Geometry test** | Plain distance: H↔O < `hbond_cutoff` (2.4 Å) | `mdtraj.wernet_nilsson` cone criterion on D–H···A |
| **Sequence exclusion** | None (same-residue carbonyl counts — the C5 interaction of extended backbones) | `\|i − j\| > 2` enforced |
| **H-bonds per amide** | Unbounded (typically ≤ 3) | At most 1 |
| **Topology requirement** | None | Requires bond records (raises `SSException` otherwise) |
| **Count on folded NTL9 (10 frames)** | **119** | **21** |

The numbers in the last row come directly from the test suite and quantify the trap: `'distance'` finds roughly six times more H-bonds on a folded protein. Because `beta_h = 2.0` was **fitted to the `'distance'` definition**, computing `N_h` with `'wernet-nilsson'` while keeping the default coefficient biases ln P systematically low. The `exclude_neighbours=None` default exists precisely so each method applies its own convention — no exclusion for `'distance'`, 2 for `'wernet-nilsson'`.

Sources: [sshdx.py](soursop/sshdx.py#L376-L427), [sshdx.py](soursop/sshdx.py#L459-L513), [test_sshdx.py](soursop/tests/test_sshdx.py#L96-L130)

> [!TIP]
> Never mix definitions: `compute_protection_factors(protein, hbond_method='wernet-nilsson')` with the default `beta_h=2.0` under-protects every residue. If you must use the legacy geometry, treat `beta_h` as a refittable parameter or model the mismatch as forward-model uncertainty in BME/COPER.

## Residue Eligibility: Who Gets a Protection Factor

`_backbone_nh_map` performs the topology triage that determines the returned `residue_indices`. A residue is **dropped** (no amide, no exchange, no ln P) when any of these hold:

- **Proline** — no backbone amide H.
- **Capping groups** — `ACE`, `NME`, `NMA`, `NAC`, `NH2`, `NHE`, `FOR`, or *any* residue without a CA atom (the general rule: non-amino-acid groups carry no exchangeable backbone amide).
- **Free N-terminal residue** — its N is an NH3⁺ group, not an amide. The code detects this structurally: the N must be preceded (within the same chain) by a residue carrying a backbone C. Consequently, an N-terminal residue preceded by an ACE or FOR cap **is** a genuine amide and is retained.
- **No recognisable backbone H** — atom-name fallbacks are `H` and `HN` (CHARMM/AMBER conventions). Note `H1` was removed from the list in 2.0.6: on non-terminal residues it only ever matched a cap's hydrogen (e.g. AMBER's amidated `NHE` terminus).

Residues in different chains never exclude each other — the `|i−j| ≤ 2` rule applies **within a chain only** (see `_outside_exclusion`), so inter-chain contacts and H-bonds in a grouped multi-chain `SSProtein` are always counted. This fixed a 2.0.5-era bug where topology-wide residue indices caused the tail of chain A and the head of chain B to suppress each other's contacts.

Sources: [sshdx.py](soursop/sshdx.py#L127-L137), [sshdx.py](soursop/sshdx.py#L143-L208), [sshdx.py](soursop/sshdx.py#L261-L270)

## Computing ln(P) for an Ensemble

The minimal workflow loads an ensemble via [SSTrajectory](3-core-concepts-sstrajectory-and-ssprotein) and calls the top-level function:

```python
from soursop.sstrajectory import SSTrajectory
from soursop.sshdx import compute_protection_factors

traj    = SSTrajectory('traj.xtc', 'start.pdb')
protein = traj.proteinTrajectoryList[0]

# Per-frame, per-residue ln(P)
residues, lnP = compute_protection_factors(protein)
# lnP.shape == (n_frames, len(residues))

# Ensemble-averaged ln(P) per residue (uniform weights)
import numpy as np
w = np.full(protein.n_frames, 1.0 / protein.n_frames)
residues, lnP_mean = compute_protection_factors(protein, weights=w)
```

The weights contract is exact: uniform weights reproduce `lnP.mean(axis=0)` to numerical precision; a one-hot vector selects a single frame; anything not summing to 1 (within `etol=1e-7`) raises `SSException`. Coefficient reparameterisation is a direct keyword pass-through:

```python
residues, lnP = compute_protection_factors(
    protein, beta_c=0.5, beta_h=2.5, beta_0=-0.3)
```

This matters for IDRs and partially folded states: the default `(0.35, 2.0)` coefficients were fitted on globular proteins, so for disordered ensembles you either keep them as a baseline, refit them, or — the recommended route — absorb the forward-model uncertainty into the reweighting framework.

Sources: [hdx.rst](docs/modules/hdx.rst#L40-L64), [test_sshdx.py](soursop/tests/test_sshdx.py#L159-L215)

## Reweighting Against Experimental HDX Data

The `(n_frames, n_residues)` ln(P) matrix is the canonical input format for SOURSOP's reweighters — its columns map 1:1 onto per-residue `ExperimentalObservable` entries whose values are the experimental ln P with associated uncertainties. The full loop:

```python
from soursop.sshdx import compute_protection_factors
from soursop.ssbme import BME, ExperimentalObservable

residues, lnP_calc = compute_protection_factors(protein)
obs = [ExperimentalObservable(lnP_exp[k], uncertainty=sigma_lnP[k],
                              name=f"PF_res{residues[k]}")
       for k in range(len(residues))]

result = BME(obs, lnP_calc).fit(theta=2.0, auto_theta=False)
weights = result.weights
```

Two contract details are worth internalising. First, `BME` validates inputs strictly (`validate_reweighting_inputs`): `calculated_values` must be a 2D `(n_frames, n_observables)` array whose column count matches the observable list — which is exactly what `compute_protection_factors` returns. Second, the optimizer needs the ensemble mean of ln P (a weighted column average) to approach the experimental value, so the per-frame matrix — not a pre-averaged vector — is what you should hand over; the reweighter performs the averaging internally under the evolving weights. The recovered `weights` can then be reused for every other observable in the package, as described in [Frame Weights System](14-frame-weights-system).

Sources: [hdx.rst](docs/modules/hdx.rst#L66-L80), [ssutils.py](soursop/ssutils.py#L980-L1043), [ssbme.py](soursop/ssbme.py#L13-L57)

## Pitfalls and Conventions

These are the failure modes the module actively defends against or documents:

| Pitfall | Convention / Defence |
|---|---|
| **Units** | `contact_cutoff` and `hbond_cutoff` are in **nanometres** (mdtraj's convention) — unlike most SOURSOP functions, which take Ångströms. A cutoff > 1.5 nm triggers an `SSWarning` ("almost certainly given in Angstroms"); non-positive or non-finite values raise `SSException`. |
| **Multi-chain complexes** | An ordinary `SSProtein` holds one chain, so partner chains are invisible. Group chains with `protein_grouping` to include inter-chain contacts; exclusions then apply per-chain only. |
| **H-bond convention** | Default counts every protein oxygen within 2.4 Å, no sequence exclusion — the definition `beta_h = 2.0` was fitted to. Same-residue carbonyl (C5 interaction) counts. |
| **Termini and caps** | Free N-termini (NH3⁺) and caps are dropped; an N-terminal residue after an ACE/FOR cap is retained. |
| **Per-frame statistics** | The function collapses frames only when `weights` is given. When comparing to experiment directly, inspect `lnP.mean(axis=0)` yourself. |
| **Parameterisation** | Defaults are a globular-protein fit; for IDRs treat `beta_c`/`beta_h` as refittable or encode uncertainty in the reweighter. |
| **Coarse-grained / H-free topologies** | `compute_Nc` / `compute_Nh` raise `SSException` ("no residues with a backbone amide N+H") — this module is all-atom only. For CG systems see [Coarse-Grained SASA Calculation](13-coarse-grained-sasa-calculation). |
| **`wernet-nilsson` without bonds** | Topologies read without bond records make `md.wernet_nilsson` fail; the module converts this into `SSException` with a pointer to `'distance'`. |

Sources: [hdx.rst](docs/modules/hdx.rst#L84-L92), [sshdx.py](soursop/sshdx.py#L273-L297), [sshdx.py](soursop/sshdx.py#L488-L496), [test_sshdx.py](soursop/tests/test_sshdx.py#L148-L153)

## Verification: How the Module Is Tested

`soursop/tests/test_sshdx.py` exercises the module against three fixtures (GS6 — disordered hexapeptide, NTL9 — folded, CTL9 — folded) and encodes the invariants an advanced user should rely on:

- **Geometry correctness** — `compute_Nh` with the default method is verified against a brute-force NumPy reconstruction straight from coordinates (oxygens within cutoff of each amide H), frame-for-frame identical.
- **Monotonicity** — tighter cutoffs and larger exclusion radii can only *remove* contacts, never add them (`Nc_strict <= Nc_default` element-wise).
- **Formula exactness** — `lnP == beta_c·Nc + beta_h·Nh + beta_0` to `np.allclose`; `beta_0` shifts ln P by exactly its value.
- **Residue-list coherence** — `compute_Nc` and `compute_Nh` return strictly increasing, identical index arrays.
- **Weights contract** — uniform weights ≡ mean, one-hot ≡ single frame, non-normalised weights raise.
- **Physical sanity** — on folded CTL9 the minimum ln P is exactly 0 (fully exposed amide: no contacts, no H-bonds) and the maximum exceeds 5 (a well-protected core residue).

Sources: [test_sshdx.py](soursop/tests/test_sshdx.py#L1-L16), [test_sshdx.py](soursop/tests/test_sshdx.py#L28-L61), [test_sshdx.py](soursop/tests/test_sshdx.py#L159-L221)

## Where to Go Next

HDX is one node in SOURSOP's experimental forward-model layer. A natural progression: if you are comparing structure-derived observables, [Coarse-Grained SASA Calculation](13-coarse-grained-sasa-calculation) covers the other burial proxy; if you are feeding ln(P) matrices into refinement, start with [Frame Weights System](14-frame-weights-system) for the weights plumbing, then [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) (the `BME`/`iBME` classes used above) or [COPER Ensemble Reweighting](16-coper-ensemble-reweighting) for multi-observable-type constraints, and [SAXS Reweighting Workflow](17-saxs-reweighting-workflow) for the full end-to-end pattern. For the underlying trajectory container semantics, see [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj).

References: Best, R. B. & Vendruscolo, M., *Structure* **14**, 97–106 (2006), doi:[10.1016/j.str.2005.09.012](https://doi.org/10.1016/j.str.2005.09.012); Vendruscolo, M., Paci, E., Dobson, C. M. & Karplus, M., *J. Am. Chem. Soc.* **125**, 15686–15687 (2003).
