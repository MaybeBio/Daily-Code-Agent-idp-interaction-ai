

This page explains how SOURSOP characterizes the internal scaling behavior of a polymer chain — the relationship between spatial distance and sequence separation — and how the apparent Flory scaling exponent ν is extracted from simulation ensembles. The machinery spans three layers: a stateless power-law model in `sstools.py`, the measurement and fitting methods on `SSProtein`, and a companion polymer-physics utility in `sspolymer.py`. Everything here operates on the same trajectory-level state established in [Core Concepts: SSTrajectory and SSProtein](3-core-concepts-sstrajectory-and-ssprotein).

Sources: [sstools.py](soursop/sstools.py#L13-L21), [docs/modules/ssprotein.rst](docs/modules/ssprotein.rst#L15-L22)

## The Scaling Model: R = R₀·|i−j|^ν

The mathematical backbone of this analysis is the polymer power law, implemented as `powermodel(X, nu, R0)` in `sstools.py`. It is a deliberately thin wrapper around `numpy.power` that evaluates `R0 * X**nu` and broadcasts over arrays — for example, relating inter-residue distance R to sequence separation |i−j|. The docstring explicitly identifies `nu` as the *apparent Flory scaling exponent*. In polymer physics, ν discriminates solvent regimes: ν ≈ 1/3 for a collapsed globule, ν = 1/2 for an ideal chain, and ν ≈ 0.588 for a self-avoiding walk in good solvent. The "apparent" qualifier matters for IDPs — an experimentally or simulation-derived ν between these limits reports on ensemble-averaged chain expansion, not a single conformation.

The module-level docstring positions `powermodel` among "small, dependency-light utility routines... shared by the higher-level analysis modules," and it holds no state — it operates purely on its arguments. This is a deliberate architecture: the *model* is a pure function, while the *measurements* that feed it live on the stateful `SSProtein` class.

Sources: [sstools.py](soursop/sstools.py#L147-L177), [sstools.py](soursop/sstools.py#L13-L21)

## Where the Machinery Lives

The scaling stack follows SOURSOP's layered design, with measurement logic anchored on `SSProtein` and pure numerics pushed into `sstools`:

```mermaid
graph TD
    subgraph Input["Input Layer"]
        SST["SSTrajectory<br/>(I/O + chain splitting)"]
    end

    subgraph Measurement["Measurement Layer — ssprotein.py"]
        IS["get_internal_scaling<br/>⟨r⟩ vs |i−j|"]
        ISR["get_internal_scaling_RMS<br/>√⟨r²⟩ vs |i−j|"]
        SE["get_scaling_exponent<br/>(ν estimate)"]
        LH["get_local_heterogeneity<br/>(regional ν deviations)"]
    end

    subgraph Numerics["Numerics Layer — sstools.py"]
        PM["powermodel(X, nu, R0)<br/>pure function"]
    end

    subgraph Companion["Companion Utility — sspolymer.py"]
        OC["get_overlap_concentration<br/>(Rg → c*)"]
    end

    MD["mdtraj<br/>(coordinates, topology)"]

    SST -->|"proteinTrajectoryList"| IS & ISR
    MD --> IS & ISR
    IS & ISR --> SE & LH
    PM -.->|"overlay fitted curve"| SE & LH
```

The `SSProtein` function catalog in the docs confirms the full API surface for this domain: `get_internal_scaling`, `get_internal_scaling_RMS`, `get_scaling_exponent`, and `get_local_heterogeneity`, with the category description reading "internal scaling profiles (⟨r⟩ or √⟨r²⟩ vs sequence separation), the scaling exponent ν, and local heterogeneity in scaling behaviour." Note that `get_polymer_scaled_distance_map` exists in the same class but is a distance-map transformation, not a fitting routine — it is covered on [Contact and Distance Maps](8-contact-and-distance-maps).

Sources: [docs/modules/ssprotein.rst](docs/modules/ssprotein.rst#L15-L22), [docs/modules/ssprotein.rst](docs/modules/ssprotein.rst#L138-L141), [sstools.py](soursop/sstools.py#L13-L21)

## Internal Scaling Profiles: Mean vs. RMS

Two sibling methods compute the scaling profile, and the distinction between them is the single most important conceptual point on this page.

**`get_internal_scaling`** iterates over every sequence separation `s` from 0 to `R2−R1` and, at each separation, pools the distances of *all* residue pairs `(R1+pos, R1+pos+s)` across all (strided) frames. It accepts `mode='COM'` (residue center-of-mass distances, the default) or `mode='CA'` (alpha-carbon distances). With `mean_vals=True` it returns per-separation mean distances — one float per separation; with `mean_vals=False` (the default) it returns the raw pooled per-separation distance distributions, which you can histogram or percentile yourself. ACE/NME caps are excluded via the `withCA=True` endpoint rationalization, and out-of-range endpoints are explicitly validated before any computation.

**`get_internal_scaling_RMS`** is identical in parameter surface but reports √⟨r_ij²⟩ per separation — and its docstring is unambiguous about why it exists: this is "the formally correct order parameter for polymer-physics analyses," citing Mao et al. 2013 and Pappu et al. 2008. The arithmetic mean ⟨r⟩ and the root-mean-square √⟨r²⟩ diverge whenever the pair-distance distribution at a fixed separation is broad — which it always is for a heterogeneous ensemble.

| Dimension | `get_internal_scaling` | `get_internal_scaling_RMS` |
|---|---|---|
| Statistic | ⟨r_ij⟩ (arithmetic mean) | √⟨r_ij²⟩ (root-mean-square) |
| Default `mode` | `'COM'` | `'COM'` |
| `mean_vals=False` output | Raw pooled distance arrays per separation | Not supported — always reduced to RMS |
| Weighted (reweighting) support | Yes, only with `mean_vals=True` | Yes |
| Primary use | Distribution-level inspection, ⟨r⟩ profiles | Formal polymer-physics fitting, ν estimation |
| Caps handling | ACE/NME excluded | ACE/NME excluded |

Sources: [ssprotein.py](soursop/ssprotein.py#L4700-L4828), [ssprotein.py](soursop/ssprotein.py#L4833-L4899)

> [!TIP]
> Fit ν against the RMS profile, not the mean profile. The two differ for broad pair-distance distributions, and the RMS variant is the one the codebase itself designates as "formally correct" — using ⟨r⟩ systematically biases the log-log slope on heterogeneous IDP ensembles.

## The Canonical Fitting Recipe

The `get_internal_scaling_RMS` docstring encodes the intended estimation workflow in its own example: fit a straight line to the log-log profile and read the slope as ν:

```python
sep, rms = protein.get_internal_scaling_RMS(verbose=False)
import numpy as np
# log-log fit of rms vs sep recovers the apparent scaling exponent
nu, _ = np.polyfit(np.log(sep[1:]), np.log(rms[1:]), 1)
```

The `[1:]` slice excludes the trivial zero-separation point. Once ν is obtained, `powermodel(sep, nu, R0)` regenerates the fitted curve for overlay against the measured profile, closing the loop between the stateless model function and the stateful measurement layer. For classification-level estimates, `get_scaling_exponent` wraps this estimation as a first-class method, and `get_local_heterogeneity` reports how the scaling behavior deviates across sequence regions — both are documented as the exponent-estimation and heterogeneity members of the polymer-scaling category in the API catalog.

Sources: [ssprotein.py](soursop/ssprotein.py#L4878-L4883), [docs/modules/ssprotein.rst](docs/modules/ssprotein.rst#L138-L141), [sstools.py](soursop/sstools.py#L147-L177)

## Standard Workflow

```mermaid
flowchart TD
    A["SSTrajectory('traj.xtc', 'start.pdb')"] --> B["ProtObj = proteinTrajectoryList[0]"]
    B --> C{"Reweighted ensemble?"}
    C -->|"yes"| D["Pass weights=<br/>per-frame vector"]
    C -->|"no"| E["weights=False (default)"]
    D --> F["get_internal_scaling_RMS()"]
    E --> F
    F --> G["log-log fit:<br/>polyfit(log sep[1:], log rms[1:], 1)"]
    G --> H["ν = slope"]
    H --> I["powermodel(sep, nu, R0)<br/>overlay fitted curve"]
    I --> J["get_local_heterogeneity()<br/>check regional deviations"]
    J --> K{"Heterogeneity significant?"}
    K -->|"yes"| L["Report regional scaling;<br/>single ν not meaningful"]
    K -->|"no"| M["Report ensemble ν<br/>against 0.33 / 0.5 / 0.588 reference"]
```

The full parameter surface shared by the profile methods:

| Parameter | Type / Default | Meaning |
|---|---|---|
| `R1, R2` | `int / None` | Region bounds; `None` = first/last CA-bearing residue (caps excluded) |
| `mode` | `'COM'` / `'CA'` | COM vs alpha-carbon distances |
| `stride` | `int / 1` | Frame subsampling; validated to reject zero/negative/oversized values |
| `weights` | array or `False` | Per-frame reweighting; collapses to weighted reduction |
| `etol` | `float / 1e-7` | Tolerance on \|Σweights − 1\| |
| `verbose` | `bool / True` | One status line per sequence separation |
| `mean_vals` (mean variant only) | `bool / False` | `True` → per-separation means; `False` → raw distributions |

Sources: [ssprotein.py](soursop/ssprotein.py#L4833-L4899), [ssprotein.py](soursop/ssprotein.py#L4737-L4753), [ssprotein.py](soursop/ssprotein.py#L4851-L4883)

## Weighting Semantics: A Precise Contract

The interaction between reweighting and distribution output is deliberately constrained. The code raises `SSException` if `weights` is supplied together with `mean_vals=False`, because "a re-weighted ensemble *distribution* cannot be represented as a flat per-frame array" — you cannot return a weighted histogram as an array of pooled samples. When weights *are* valid, they are pooled alongside the distances at each separation and the weighted mean is computed deterministically — no stochastic resampling. Additionally, weight vectors are stride-aligned: with a stride, weights are subsampled and renormalized to match the strided frames (a combination that raised in versions prior to 2.0.6). This contract connects directly to the reweighting machinery described in [Frame Weights System](14-frame-weights-system) and [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting).

Sources: [ssprotein.py](soursop/ssprotein.py#L4737-L4770), [ssprotein.py](soursop/ssprotein.py#L4808-L4823)

> [!TIP]
> The internal-scaling pair loop is O(n²) in chain length by construction — every separation must touch every pair. The `CA` mode hoists per-residue CA positions through an internal position cache, making the per-separation distance computation O(n) instead of O(n²) while remaining byte-identical to the naive path; for long chains, raise `stride` as the docstring itself recommends.

## Companion Utility: Overlap Concentration

`sspolymer.py` is a 55-line module containing exactly one function: `get_overlap_concentration(rg)`. It converts a radius of gyration (Angstroms) into the overlap concentration c* in molar units — the concentration at which chains begin to interpenetrate, treating each chain as occupying a sphere of volume (4/3)πRg³ with one molecule per sphere. Two implementation details are noteworthy: the module imports nothing but NumPy, keeping the polymer-physics layer dependency-light; and the Avogadro constant is the exact 2019 SI-redefined value `6.02214076e23` — the docstring records that the previously truncated 6.023e23 imposed a 0.014% systematic error on c*. Use this when comparing scaling behavior against experimental concentration regimes.

Sources: [sspolymer.py](soursop/sspolymer.py#L17-L54), [sspolymer.py](soursop/sspolymer.py#L38-L40)

## Summary

| Concern | Mechanism | Location |
|---|---|---|
| Forward model R = R₀·X^ν | `powermodel(X, nu, R0)` | `sstools.py` (pure function) |
| Mean scaling profile ⟨r⟩ vs separation | `get_internal_scaling` | `SSProtein` |
| RMS scaling profile √⟨r²⟩ vs separation | `get_internal_scaling_RMS` | `SSProtein` |
| Exponent estimation ν | `get_scaling_exponent` (or log-log polyfit recipe) | `SSProtein` |
| Regional scaling deviations | `get_local_heterogeneity` | `SSProtein` |
| Concentration regime c* | `get_overlap_concentration(rg)` | `sspolymer.py` |

The design principle is consistent: measurements accumulate state and caches on `SSProtein` (see [Lazy Loading and Performance Design](22-lazy-loading-and-performance-design)), while the scaling law itself remains a pure, testable function. For global size and shape descriptors that complement scaling analysis — Rg, asphericity, the gyration tensor — proceed to [Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor); for the polymer-scaled distance map transform, see [Contact and Distance Maps](8-contact-and-distance-maps).
