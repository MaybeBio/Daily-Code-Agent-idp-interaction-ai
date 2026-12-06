

This page documents `soursop.ssnmr` — the module that turns ensembles and sequences into NMR observables. Unlike the other forward models in soursop (PRE, HDX, coarse-grained SASA), which are exclusively structure-based, `ssnmr` spans **two regimes**: a purely sequence-based predictor (random-coil chemical shifts, no structure required) and two structure-based predictors (Karplus J-couplings and NOE distances, computed per MD frame). All three are designed with one architectural goal: emit matrices in the exact shape that the reweighting stack (`ssbme`, `sscoper`) consumes. The module is ~2,400 lines, of which the bulk is empirical correction tables ported from the Kjaergaard/Poulsen random-coil literature; the logic layer is compact and deliberately thin.

Sources: [ssnmr.py](soursop/ssnmr.py#L15-L51), [ssnmr.rst](docs/modules/ssnmr.rst#L8-L13)

## Module Architecture: Three Forward Models, One Contract

The module organizes itself around three public entry points, each with a distinct input regime and output shape. The architectural invariant is that the two structure-based predictors return `(n_frames, n_observables)` matrices — the canonical "calculated values" convention shared by soursop's reweighters and by MDTraj itself — while the sequence-based predictor returns a stateless, frame-independent data structure. Authorship is split: chemical shifts were written by Alex Keeley; J-couplings by Alex Holehouse, ported from the `biceps` package (Voelz lab), which itself adapts MDTraj's `scalar_couplings.py`.

To read the diagram below: solid arrows are data dependencies, and the note on each forward model names its physics. The key structural point is that `karplus` is a **generic, reusable evaluator** decoupled from protein objects — `compute_J3_HN_HA` is merely the SSProtein-aware adapter that extracts φ dihedrals and applies one of six coefficient sets.

```mermaid
flowchart LR
    subgraph INPUTS["Inputs"]
        SEQ["Sequence string<br/>(+ temperature, pH,<br/>perdeuteration flags)"]
        PROT["SSProtein<br/>(MDTraj backend)"]
        PAIRS["Atom-pair index array<br/>shape (n_pairs, 2)"]
    end
    subgraph SSNMR["soursop/ssnmr.py"]
        RC["compute_random_coil_chemical_shifts<br/>sequence statistics"]
        KP["compute_J3_HN_HA<br/>Karplus relation on phi"]
        GEN["karplus(angle, A, B, C, phi0)<br/>generic vectorized evaluator"]
        NOE["compute_NOE_distances<br/>mdtraj wrapper"]
        AVG["noe_ensemble_average<br/>r^-p collapse"]
    end
    subgraph OUT["Outputs"]
        DICT["List of per-residue dicts<br/>CA, CB, CO, N, HN, HA"]
        JMAT["(n_frames, n_phi) matrix<br/>+ model sigma (Hz)"]
        RNOE["(n_frames, n_pairs) in Angstroms<br/>then (n_pairs,) NOE distance"]
    end
    REW["ssbme.BME / sscoper.COPER<br/>calculated_values input"]

    SEQ --> RC --> DICT
    PROT -->|"get_angles('phi')"| KP --> JMAT --> REW
    GEN -.->|coefficients| KP
    PROT -->|"traj + pairs"| NOE --> RNOE
    NOE --> AVG --> RNOE
    AVG --> REW
```

| Observable | Input regime | Entry point | Output shape | Physics |
|---|---|---|---|---|
| Random-coil shifts | Sequence string only | `compute_random_coil_chemical_shifts` | `list[dict]`, one per residue | Nearest-neighbour + T/pH statistics (Kjaergaard & Poulsen) |
| ³J(HN, Hα) | `SSProtein` + φ dihedrals | `compute_J3_HN_HA` (generic: `karplus`) | `(n_frames, n_phi)`, Hz | Karplus relation, 6 literature parameterizations |
| NOE distances | `SSProtein` + atom pairs | `compute_NOE_distances` → `noe_ensemble_average` | `(n_frames, n_pairs)` → `(n_pairs,)`, Å | ⟨r⁻⁶⟩ (or r⁻³) ensemble averaging |

Sources: [ssnmr.py](soursop/ssnmr.py#L15-L51), [ssnmr.py](soursop/ssnmr.py#L53-L63), [ssnmr.py](soursop/ssnmr.py#L2037-L2075), [ssnmr.rst](docs/modules/ssnmr.rst#L42-L52)

## Random-Coil Chemical Shifts: A Sequence-Only Forward Model

`compute_random_coil_chemical_shifts(protein_sequence, temperature=25, pH=7.4, use_ggxgg=True, use_perdeuteration=False, asFloat=True)` predicts the six backbone shifts (CA, CB, CO, N, HN, HA) for an arbitrary sequence — no trajectory, no PDB. The implementation is a Python port of the Poulsen-lab random-coil web server (originally a JavaScript tool by Alex Maltsev), layering four correction families on top of the Kjaergaard & Poulsen (2011) reference tables: nearest-neighbour sequence context (Schwarzinger-style four-neighbour coefficients), a linear temperature correction relative to a 5 °C baseline, pH correction via fractional deprotonation of titratable residues, and optional perdeuteration offsets (the Maltsev/Ying/Bax α-synuclein isotope shifts currently used by the NIH server).

Sources: [ssnmr.py](soursop/ssnmr.py#L69-L102), [ssnmr.py](soursop/ssnmr.py#L168-L200), [ssnmr.rst](docs/modules/ssnmr.rst#L20-L25)

The pipeline is best understood as a fixed correction stack applied residue-by-residue. The parser (`__set_sequence`) handles single-letter codes plus parenthesized phosphorylated residues (`SEP`/`PS`, `TPO`/`PT`, `PTR`/`PY`), skips unrecognized tokens with an `SSWarning` (important: skipped residues are removed from output *and* stop contributing to their neighbours' context), and pads the numeric sequence with sentinel code `23` at both termini so the four-neighbour indexing (`a` at i+2, `b` at i+1, `c` at i−1, `d` at i−2) applies uniformly at chain ends.

```mermaid
flowchart TD
    A["Input sequence 'AS(SEP)GA'"] --> B["__set_sequence: parse 1-letter<br/>+ parenthesized phospho codes,<br/>sentinel-pad with code 23"]
    B --> C["Per-residue reference shifts<br/>(CA, CB, CO, N, HN, HA)"]
    C --> D["Nearest-neighbour correction<br/>4-neighbour coefficients a/b/c/d"]
    C --> E["pH correction: fractional<br/>deprotonation of Asp/Glu/His/<br/>pSer/pThr/pTyr neighbours"]
    C --> F["Temperature correction:<br/>delta_T * coeff / 1000"]
    C --> G["GGXGG glycine refinement<br/>(if use_ggxgg=True)"]
    C --> H["Perdeuteration offsets on CA/CB<br/>(if use_perdeuteration=True)"]
    D --> I["__round3: exactly three<br/>decimal places (float or string)"]
    E --> I
    F --> I
    G --> I
    H --> I
    I --> J["Per-residue dicts with masked<br/>placeholders: Gly CB '**.***',<br/>Pro N/HN, HA under perdeuteration"]
```

Sources: [ssnmr.py](soursop/ssnmr.py#L1844-L1983), [ssnmr.py](soursop/ssnmr.py#L1744-L1815), [ssnmr.py](soursop/ssnmr.py#L1817-L1837), [ssnmr.rst](docs/modules/ssnmr.rst#L27-L39)

Two implementation details matter for correctness-sensitive users. First, the **pH correction is applied to the neighbour context, not the residue itself**: when the residue at position `cur+2` (i.e., the actual residue being predicted) has Asp, Glu, His, pSer, pThr, or pTyr neighbours, the code swaps in protonation-state endmember shift tables (`asp_ph_0`, `sep_ph_0`, … — two rows: protonated and deprotonated) before interpolation by fractional deprotonation. Second, the **glycine path is genuinely special**: with `use_ggxgg=True`, glycines get dedicated GGXGG-context tables (`gly_ca_a..d`) for CA/CO/N, and phospho-residue entries in the glycine tables are aliased onto their Ser/Thr/Tyr equivalents, since the literature provides no pSer-specific glycine corrections. Validation is strict and NaN-safe: temperature must lie in [0, 100] °C, pH in [0, 14], and perdeuteration raises `SSException` if the sequence contains phospho-residues (the deuterium correction table has no entries for them).

Sources: [ssnmr.py](soursop/ssnmr.py#L153-L166), [ssnmr.py](soursop/ssnmr.py#L1534-L1558), [ssnmr.py](soursop/ssnmr.py#L1690-L1742), [ssnmr.py](soursop/ssnmr.py#L1494-L1532), [ssnmr.py](soursop/ssnmr.py#L1745-L1766)

The output contract is a list of per-residue dictionaries with keys `Res`, `Index`, `CA`, `CB`, `CO`, `N`, `HN`, `HA`. Atoms that do not exist for a residue type carry string placeholders — `"**.***"` for glycine's missing Cβ, `"***.***"`/`"*.***"` for proline's missing backbone N/HN, and `"*.***"` for every HA under perdeuteration — which is why the default `asFloat=True` returns floats for real values but never for masked ones. Numerical output passes through `__round3`, a deliberately explicit three-decimal rounding helper that zero-pads fractional digits; its string-form path was hardened after a regression where integer-rounding length arithmetic produced mis-padded strings like `'9.5120'`.

Sources: [ssnmr.py](soursop/ssnmr.py#L131-L152), [ssnmr.py](soursop/ssnmr.py#L1817-L1837), [ssnmr.py](soursop/ssnmr.py#L1987-L2034), [ssnmr.py](soursop/ssnmr.py#L2030-L2034)

**How to use it against experimental chemical shifts**: the canonical IDP pattern is to compute these sequence-based reference values and interpret experimental deviations from them as residual local structure. The function is stateless and frame-free, so it is typically called once per construct, not per frame:

```python
from soursop.ssnmr import compute_random_coil_chemical_shifts

sequence = "MAEQKLISEEDL"
shifts = compute_random_coil_chemical_shifts(sequence, temperature=25, pH=7.4)
for residue in shifts:
    print(residue['Res'], residue['CA'], residue['N'])
```

Sources: [ssnmr.rst](docs/modules/ssnmr.rst#L31-L39), [ssnmr.py](soursop/ssnmr.py#L147-L152)

## Structure-Based Scalar Couplings: Karplus on φ

The ³J(HN, Hα) coupling is predicted from the backbone φ dihedral via the Karplus relation *J = A·cos²(θ) + B·cos(θ) + C*, where θ = φ + φ₀. The module ships six literature parameterizations as the module-level table `KARPLUS_HN_HA_COEFFICIENTS`, ported verbatim from `biceps`' `J_coupling.py`. Two conventions deserve attention when porting coefficients from other packages: **all angles are in degrees** (biceps stores φ₀ in radians; soursop deliberately does not, matching its degree-based dihedral handling everywhere else), and **φ₀ = −60° for all six models**, because the relation is fitted in the HN–N–Cα–Hα dihedral θ, and for L-amino acids θ = φ − 60°.

Sources: [ssnmr.py](soursop/ssnmr.py#L2037-L2060), [ssnmr.py](soursop/ssnmr.py#L2078-L2121), [ssnmr.rst](docs/modules/ssnmr.rst#L45-L98)

| Model | A | B | C | φ₀ (°) | σ (Hz, model RMSD vs experiment) |
|---|---|---|---|---|---|
| `Bax2007` (default) | 8.40 | −1.36 | 0.33 | −60 | 0.36 |
| `Bax1997` | 7.09 | −1.42 | 1.55 | −60 | 0.39 |
| `Ruterjans1999` | 7.90 | −1.05 | 0.65 | −60 | 0.25 |
| `Habeck` | 7.13 | −1.31 | 1.56 | −60 | 0.34 |
| `Vuister` | 6.51 | −1.76 | 1.60 | −60 | 0.73 |
| `Pardi` | 6.40 | −1.40 | 1.90 | −60 | 0.76 |

The per-model σ values live in a separate table, `KARPLUS_HN_HA_UNCERTAINTIES`, and are exposed through `return_uncertainty=True` — soursop's position is that this is the correct *forward-model* uncertainty to attach when the couplings feed BME/COPER, rather than an ad-hoc experimental noise guess. The default model is `Bax2007` (`KARPLUS_HN_HA_DEFAULT_MODEL`).

Sources: [ssnmr.py](soursop/ssnmr.py#L2050-L2075), [ssnmr.rst](docs/modules/ssnmr.rst#L56-L96)

The design cleanly separates a **generic evaluator** from the **protein adapter**:

- `karplus(angle, A, B, C, phi0=0.0)` is a fully vectorized, shape-preserving NumPy evaluator for *any* Karplus-form coupling — ³J(Hα,C′), ³J(HN,Cβ), Bothner-By, Tvaroska, Aydin — with your own coefficients. It converts degrees → radians internally and accepts scalars or arrays of any rank.
- `compute_J3_HN_HA(protein, model=..., stride=1, weights=False, etol=1e-7, return_uncertainty=False)` is the SSProtein-aware path. It calls `protein.get_angles("phi")`, which returns atom quadruplets plus angles in **(n_phi, n_frames)** layout, and immediately transposes to **(n_frames, n_phi)** to match the frame-major convention expected by BME/COPER and MDTraj. The first return value — the four atoms (Cᵢ₋₁, Nᵢ, CAᵢ, Cᵢ) per column — is your mapping from column index to residue.

Sources: [ssnmr.py](soursop/ssnmr.py#L2078-L2121), [ssnmr.py](soursop/ssnmr.py#L2208-L2234), [ssnmr.rst](docs/modules/ssnmr.rst#L137)

Two shape semantics to internalize. First, **φ is only defined where a preceding carbonyl exists**: an uncapped chain yields `n_phi = n_residues − 1` (N-terminal residue excluded), while an ACE/NME-capped chain yields `n_residues − 2` (every real residue has φ; the two caps do not). Second, the returned matrix *includes* columns for prolines (no HN → no measurable ³J(HN,HA)) and glycines (two Hα); the documentation explicitly instructs you to drop those columns — and the corresponding experimental entries — before reweighting, unless your data genuinely contain values for them. The `atoms` return value is the authoritative column→residue map.

Sources: [ssnmr.py](soursop/ssnmr.py#L2141-L2151), [ssnmr.rst](docs/modules/ssnmr.rst#L119-L132)

The reweighting workflow is the module's raison d'être for the structure-based observables — the `(n_frames, n_phi)` matrix plugs straight into `BME` as `calculated_values`, one `ExperimentalObservable` per column:

```python
from soursop.sstrajectory import SSTrajectory
from soursop.ssnmr import compute_J3_HN_HA
from soursop.ssbme import BME, ExperimentalObservable

protein = SSTrajectory('traj.xtc', 'start.pdb').proteinTrajectoryList[0]
atoms, J_calc, sigma = compute_J3_HN_HA(protein, return_uncertainty=True)

obs = [ExperimentalObservable(value=J_exp[k], uncertainty=sigma,
                              name=f"3J_HN_HA_col{k}")
       for k in range(J_calc.shape[1])]
weights = BME(obs, J_calc).fit(theta=2.0, auto_theta=False).weights
```

Sources: [ssnmr.rst](docs/modules/ssnmr.rst#L100-L135), [ssnmr.py](soursop/ssnmr.py#L2138-L2146)

## NOE Distances: r⁻ᵖ Ensemble Averaging

NOE support is two functions with a clean division of labour: `compute_NOE_distances` is the per-frame structural primitive, `noe_ensemble_average` is the statistical collapse. The physics constraint that shapes the whole section is that NOE cross-peak intensity scales as ⟨rᵢⱼ⁻⁶⟩ (some studies use r⁻³), which means the **linear-additive observable for reweighting is r⁻ᵖ, not r** — a point the documentation underlines repeatedly because getting it wrong silently corrupts reweighting.

> [!TIP]
> When feeding NOEs to BME, pass `calculated_values = d ** -p` per frame and the experimental target as `r_exp ** -p`, propagating the experimental uncertainty as σ(r⁻⁶) ≈ 6·r⁻⁷·σ(r). Averaging the raw distances r instead of r⁻ᵖ produces systematically wrong reweighted ensembles, because NOE intensities — not distances — are what ensemble-average linearly.

Sources: [ssnmr.py](soursop/ssnmr.py#L2237-L2250), [ssnmr.rst](docs/modules/ssnmr.rst#L145-L176)

`compute_NOE_distances(protein, atom_pairs, stride=1)` is a thin, hardened wrapper around `mdtraj.compute_distances`: it validates that `atom_pairs` has shape `(n_pairs, 2)` with integer, in-range atom indices (integral-valued floats are accepted; anything else raises a precise `SSException` instead of mdtraj's misleading errors), supports striding, and converts nanometres → Angstroms (the soursop convention) with `periodic=False`. That last flag is a deliberate, documented behavioral change: prior to 2.0.6 the function used mdtraj's `periodic=True` default, silently returning minimum-image distances — spuriously short values — for any pair separated by more than half the simulation box. Like every distance in soursop, chains are assumed whole.

Sources: [ssnmr.py](soursop/ssnmr.py#L2300-L2330)

`noe_ensemble_average(distances, power=6, weights=False, etol=1e-7, axis=0, stride=1)` implements (Σᵢ wᵢ·dᵢ⁻ᵖ)^(−1/p) along any axis. Its defensive posture is comprehensive: `power` must be finite and positive (previously `power=0` crashed with `ZeroDivisionError` and negative powers silently computed a different average), all distances must be finite and positive (r⁻ᵖ is undefined at r ≤ 0), and the `weights` argument follows the **package-wide weights contract** — `False` gives the uniform mean, a validated probability vector gives the weighted NOE distance, and with `stride > 1` the full-length weight vector is subsampled and renormalized to match the strided distances, with a length mismatch check if they disagree.

Sources: [ssnmr.py](soursop/ssnmr.py#L2333-L2426), [ssnmr.rst](docs/modules/ssnmr.rst#L151-L165)

```python
import numpy as np
from soursop.ssnmr import compute_NOE_distances, noe_ensemble_average

pairs = np.array([[0, 10], [0, 20], [5, 15]])   # atom indices
d = compute_NOE_distances(protein, pairs)        # (n_frames, 3) Angstrom
r_noe = noe_ensemble_average(d, power=6)         # (3,) Angstrom
```

Sources: [ssnmr.rst](docs/modules/ssnmr.rst#L156-L164), [ssnmr.py](soursop/ssnmr.py#L2292-L2299)

## Cross-Cutting Design: The Weights Contract and Module Dependencies

All ensemble-collapsing paths in `ssnmr` share one dependency graph, anchored in `ssutils`. The functions `validate_keyword_option` (enum-style model validation), `validate_stride` (bounds-checked subsampling), `validate_weights` (finite, in [0,1], summing to 1 within `etol`), and `weighted_mean` are imported once at module top and reused identically by `compute_J3_HN_HA` and `noe_ensemble_average`. This is why weight/stride semantics are guaranteed identical across soursop's observables — a J-coupling weighted mean and a NOE weighted mean interpret the same weight vector the same way, including stride-subsample-then-renormalize behavior. Exceptions flow through `ssexceptions.SSException` (hard failures) and `SSWarning` (soft parse warnings in sequence parsing).

```mermaid
flowchart TB
    subgraph CORE["soursop/ssnmr.py"]
        J3["compute_J3_HN_HA"]
        AVG["noe_ensemble_average"]
        NOED["compute_NOE_distances"]
        KP["karplus"]
    end
    subgraph SSUTILS["soursop/ssutils.py (shared contract)"]
        VO["validate_keyword_option"]
        VS["validate_stride"]
        VW["validate_weights"]
        WM["weighted_mean"]
    end
    subgraph BACKEND["Backends"]
        SSP["SSProtein.get_angles('phi')<br/>(n_phi, n_frames) degrees"]
        MDT["mdtraj.compute_distances<br/>(periodic=False)"]
    end
    subgraph CONSUMERS["Downstream"]
        BMEC["ssbme.BME / BMECustom"]
        COP["sscoper.COPER"]
    end
    J3 --> SSP
    J3 --> KP
    J3 --> VO & VS & VW & WM
    AVG --> VS & VW & WM
    NOED --> VS
    NOED --> MDT
    J3 --> BMEC & COP
    AVG --> BMEC & COP
```

Sources: [ssnmr.py](soursop/ssnmr.py#L53-L63), [ssnmr.py](soursop/ssnmr.py#L2208-L2230), [ssnmr.py](soursop/ssnmr.py#L2406-L2426), [ssnmr.rst](docs/modules/ssnmr.rst#L154)

> [!TIP]
> When extending `ssnmr` with a new observable, follow the established adapter pattern: accept an `SSProtein`, extract the raw structural quantity (dihedral, distance) via the existing SSProtein/MDTraj API, transpose or reshape immediately into `(n_frames, n_observables)`, and route all weight/stride handling through `ssutils.validate_weights`/`validate_stride` rather than reimplementing it. This is what keeps the module's output drop-in compatible with `BME`/`COPER` — see [Frame Weights System](14-frame-weights-system) for the contract's full semantics.

Sources: [ssnmr.py](soursop/ssnmr.py#L2211-L2234), [ssnmr.py](soursop/ssnmr.py#L2324-L2330)

## Verification: Golden-Value Regression Testing

The chemical-shift implementation is guarded by exact golden-value regression tests: `test_simple_test` asserts full dictionary equality (every atom, three decimals) for a four-residue sequence at non-default temperature/pH, and `test_simple_types` sweeps all 20 canonical residues, so any table edit or rounding change breaks CI immediately. The extended suite pins the boundary behavior — temperatures at/below absolute zero and above 100 °C, pH values outside [0, 14] must all raise `SSException` — and locks the `__round3` string formatting contract (`0.1 → "0.100"`, `1/3 → "0.333"`), including the historical mis-padding bug. This discipline matters because the module is essentially a large table of literature constants; the tests are what make refactoring the surrounding logic safe. For the reweighting integration patterns shown above, see also the worked NOE/NMR examples in the PED demo notebooks.

Sources: [test_ssnmr.py](soursop/tests/test_ssnmr.py#L14-L68), [test_ssnmr.py](soursop/tests/test_ssnmr.py#L71-L120), [test_ssnmr_extended.py](soursop/tests/test_ssnmr_extended.py#L6-L62), [demo_examples/ped_examples/06_local_structure_and_nmr.ipynb](demo_examples/ped_examples/06_local_structure_and_nmr.ipynb)

## Where to Go Next

This page covered the NMR observable generators themselves. To put them to work: the weight vector semantics shared by `compute_J3_HN_HA` and `noe_ensemble_average` are specified in [Frame Weights System](14-frame-weights-system); consuming the J-coupling and r⁻ᵖ matrices for maximum-entropy reweighting is detailed in [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) and [COPER Ensemble Reweighting](16-coper-ensemble-reweighting), with the full end-to-end SAXS-anchored workflow in [SAXS Reweighting Workflow](17-saxs-reweighting-workflow). For the sibling structure-based forward models built on the same conventions, see [PRE Profiles and Spin-Label Cloud Model](11-pre-profiles-and-spin-label-cloud-model) and [HDX Protection Factors](12-hdx-protection-factors); the underlying `SSProtein.get_angles`/trajectory machinery is introduced in [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein) and [Architecture Overview: Layering on MDTraj](5-architecture-overview-layering-on-mdtraj).
