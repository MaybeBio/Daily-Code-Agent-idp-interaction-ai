

SOURSOP's analysis routines treat every trajectory frame as an equal member of the ensemble by default. The Frame Weights System replaces that implicit uniform prior with an explicit, **per-frame probability vector** that any ensemble-averaging method can consume. Rather than distributing weight state across many methods, the design funnels all weighting through a single validation gate and a small set of deterministic reduction helpers in `soursop.ssutils`, so every observable applies weights identically. This page covers the weight-vector contract, the central helpers, their interaction with `stride`, the shared reweighting primitives consumed by BME and COPER, and the behavioral guarantees enforced by the test suite. The Bayesian/convex-optimization machinery that *produces* weights is documented separately in [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) and [COPER Ensemble Reweighting](16-coper-ensemble-reweighting).

Sources: [weights.rst](docs/usage/weights.rst#L1-L40), [ssutils.py](soursop/ssutils.py#L339-L347)

## Architecture: One Gate, Four Reductions

The system is deliberately funnel-shaped. Every reweighting-capable method — regardless of whether it lives in `SSProtein`, `SSTrajectory`, or the reweighting modules — passes its `weights` argument through `validate_weights`, then collapses per-frame data using one of the four deterministic reduction helpers. Weight vectors themselves originate from two places: any external source (MSM populations, enhanced-sampling estimators, importance weights), or from within SOURSOP via the BME/iBME and COPER/iCOPER reweighters, which import and re-export the same `ssutils` primitives so both expose an identical interface.

```mermaid
flowchart TB
    subgraph Sources["Weight sources"]
        EXT["External vectors<br/>(MSM, MaxEnt, importance weights)"]
        BME["BME / iBME<br/>soursop.ssbme"]
        COPER["COPER / iCOPER<br/>soursop.sscoper"]
    end

    subgraph Gate["Single validation gate — soursop.ssutils"]
        V["validate_weights(weights, n_frames,<br/>stride=1, etol=1e-7)"]
    end

    subgraph Reductions["Deterministic reductions"]
        M["weighted_mean"]
        R["weighted_rms"]
        S["weighted_std"]
        C["weighted_corr"]
    end

    subgraph Consumers["Ensemble observables"]
        O1["Global dimensions, scaling,<br/>maps, SASA, DSSP, mutual info"]
    end

    EXT --> V
    BME -- "returns .weights" --> V
    COPER -- "returns .weights" --> V
    V --> M & R & S & C
    M & R & S & C --> O1

    subgraph Prim["Shared reweighting primitives (ssutils)"]
        EO["ExperimentalObservable"]
        RE["relative_entropy"]
        WLR["weighted_linear_regression"]
        CHI["constraint_chi_squared"]
    end

    Prim --> BME
    Prim --> COPER
```

This funnel has a concrete consequence: because validation happens exactly once, in exactly one place, a weight vector that passes `validate_weights` is guaranteed well-formed for every downstream consumer, and a behavioral fix to weighting propagates to all methods simultaneously.

Sources: [weights.rst](docs/usage/weights.rst#L72-L90), [ssutils.py](soursop/ssutils.py#L615-L624), [test_weights.py](soursop/tests/test_weights.py#L1-L12)

## The Weight Vector Contract

A valid `weights` argument is a **probability vector over frames**: one entry per frame, every entry finite and inside the closed interval `[0, 1]`, summing to 1 within a tolerance `etol` (default `1e-7`). The literal `False` (or `None`) is the "no weighting" sentinel — a strict no-op that reproduces the original unweighted behavior bit-for-bit. Any violation raises an `SSException` with a descriptive message instead of silently producing a meaningless number; every reweighting-capable method also exposes `etol` so the sum-to-one tolerance can be tightened or relaxed.

| # | Validation rule (in check order) | Failure message focus | Code |
|---|---|---|---|
| 1 | `False` / `None` → returned unchanged | no-op passthrough | [ssutils.py](soursop/ssutils.py#L403-L404) |
| 2 | Castable to 1-D `numpy.float64` | rejects non-numeric input and N-D arrays | [ssutils.py](soursop/ssutils.py#L406-L417) |
| 3 | All elements finite | rejects `nan` / `inf` | [ssutils.py](soursop/ssutils.py#L419-L420) |
| 4 | `len(weights) == n_frames` | exact per-frame correspondence | [ssutils.py](soursop/ssutils.py#L422-L426) |
| 5 | Every element in `[0, 1]` | reports observed min/max | [ssutils.py](soursop/ssutils.py#L428-L432) |
| 6 | `\|sum(weights) − 1\| < etol` | full vector, *before* any stride | [ssutils.py](soursop/ssutils.py#L434-L439) |
| 7 | `stride` validated, then subsample + renormalise | emits `SoursopWarning` | [ssutils.py](soursop/ssutils.py#L441-L461) |

Sources: [weights.rst](docs/usage/weights.rst#L42-L59), [ssutils.py](soursop/ssutils.py#L339-L463), [test_weights.py](soursop/tests/test_weights.py#L24-L85)

> [!TIP]
> Note the ordering: the sum-to-one check (rule 6) runs on the *full* unstrided vector, so a vector that is invalid at full length is rejected no matter what stride is requested. This prevents a subtle failure mode where striding accidentally "fixes" a malformed vector.

## Interaction with `stride`

When a method is called with both `stride` and `weights`, the sequence is: validate the full vector (including the sum-to-one check), then subsample via `weights[::stride]`, then **renormalise** so the retained weights still sum to 1 — keeping the strided average a proper expectation. Because per-stride reweighting is almost never what the user wants (unless the weights were computed for exactly those frames), a `SoursopWarning` is emitted. If the subsampled weights sum to ≤ 0 (e.g., all mass fell on excluded frames), an `SSException` is raised rather than dividing by zero.

Sources: [weights.rst](docs/usage/weights.rst#L61-L70), [ssutils.py](soursop/ssutils.py#L441-L461), [test_weights.py](soursop/tests/test_weights.py#L77-L85)

## The Deterministic Reduction Helpers

All weighting is funnelled through four shared helpers in `soursop.ssutils`, so that every method applies weights identically. The key semantic decision is that these are **probability-weighted population estimators**: frame weights carry no associated sample size, so no Bessel (`ddof`) correction is well-defined — the population estimator is the unambiguous, reproducible choice and the de-facto standard for reweighted MD ensembles. Reweighting is fully deterministic: a weighted average is the closed-form expectation under the supplied weights, with no stochastic resampling and no dependence on a random seed.

| Helper | Formula | Used by | Notes |
|---|---|---|---|
| `weighted_mean(x, w)` | `numpy.average(x, axis, weights=w)` | all ensemble means | exactly the re-weighted expectation since `Σw = 1` |
| `weighted_rms(x, w)` | `sqrt(average(x², weights=w))` | internal-scaling & scaling-exponent RMS order parameters | polymer-physics RMS analogue |
| `weighted_std(x, w)` | `sqrt(average((x − μ)², weights=w))` | std alongside weighted averages (`get_distance_map`, `get_site_accessibility`, ...) | population estimator, no `ddof` |
| `weighted_corr(a, b, w)` | Pearson from `numpy.cov(ddof=0, aweights=w)` | `get_end_to_end_vs_rg_correlation`, `get_local_to_global_correlation` | raises if < 2 frames carry weight or a variance is zero |

Sources: [weights.rst](docs/usage/weights.rst#L72-L90), [ssutils.py](soursop/ssutils.py#L466-L495), [ssutils.py](soursop/ssutils.py#L498-L525), [ssutils.py](soursop/ssutils.py#L528-L563), [ssutils.py](soursop/ssutils.py#L566-L612), [weights.rst](docs/usage/weights.rst#L37-L40)

> [!TIP]
> `weighted_corr` deliberately raises rather than returning `nan` for degenerate inputs: a one-hot weight vector (only one frame with non-zero weight) or a zero weighted variance makes correlation undefined, and the helper converts what was previously a silent `nan` + `RuntimeWarning` into an explicit `SSException`.

## Where Weights Apply — and Where They Are Rejected

Any method that collapses the trajectory to a single ensemble value accepts `weights`. Conversely, routines describing a *distribution*, a *per-frame* quantity, or a *pairwise frame-vs-frame* quantity reject `weights` with an `SSException`, because a single per-frame probability vector is not well-defined for them — the library fails loudly rather than returning a questionable number.

| Category | Methods accepting `weights` | Rationale |
|---|---|---|
| Global dimensions | `get_radius_of_gyration`, `get_hydrodynamic_radius`, `get_asphericity`, `get_end_to_end_distance`, `get_gyration_tensor` | collapse frames → scalar/tensor average |
| Polymer scaling | `get_internal_scaling(mean_vals=True)`, `get_internal_scaling_RMS`, `get_scaling_exponent`, `get_local_to_global_correlation` | frame-axis reduction (see [Polymer Scaling and Exponent Estimation](7-polymer-scaling-and-exponent-estimation)) |
| Maps & contacts | `get_distance_map`, `get_interchain_distance_map`, `get_Q(protein_average=False)` | weighted mean + weighted population std |
| SASA & structure | `get_all_SASA`, `get_site_accessibility`, `get_regional_SASA`, `get_secondary_structure_DSSP` (per-residue fractions), `get_angle_decay`, `get_local_collapse` | frame-axis reduction; `get_local_collapse` histograms report effective frame counts |
| Correlations & MI | `get_end_to_end_vs_rg_correlation`, dihedral mutual information | weighted covariance / counts |
| `SSTrajectory` level | `get_overall_radius_of_gyration` etc., `get_interchain_distance_map` | same contract at trajectory level |
| **Rejected** | `get_internal_scaling(mean_vals=False)`, `get_local_heterogeneity`, `get_Q(protein_average=True)`, `get_secondary_structure_DSSP(return_per_frame=True)`, `get_interchain_contact_map`, `get_interchain_distance` | distribution / per-frame / pairwise quantities — no single probability vector applies |

Sources: [weights.rst](docs/usage/weights.rst#L142-L177), [test_weights.py](soursop/tests/test_weights.py#L125-L185)

## Shared Reweighting Primitives (the Producer Side)

The `ssutils` module also hosts the primitives that the BME (`ssbme`) and COPER (`sscoper`) reweighters import and re-export, so both expose identical interfaces. These are the building blocks from which weight vectors are *manufactured*; the optimization loops themselves live in [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) and [COPER Ensemble Reweighting](16-coper-ensemble-reweighting).

| Primitive | Role | Signature highlights |
|---|---|---|
| `ExperimentalObservable` | dataclass describing one experimental constraint | `value`, `uncertainty` (must be positive & finite), `constraint` ∈ {`equality`, `upper`, `lower`}, optional `name` and `group`; `get_bounds()` maps each constraint to Lagrange-multiplier bounds |
| `relative_entropy(w0, w1)` | KL divergence `Σ w1·log(w1/w0)` — the entropy penalty measuring how far the posterior moved from the prior | skips frames with negligible posterior weight |
| `weighted_linear_regression(x, y, s)` | closed-form weighted least squares (numpy replacement for sklearn; SOURSOP does not depend on scikit-learn) | used by iterative scale/offset reweighters `iBME` / `iCOPER`; raises on zero-weight-sum or zero spread |
| `constraint_chi_squared(w, calc, obs, indices)` | constraint-aware reduced χ²: `equality` always penalizes; `upper`/`lower` penalize only the disallowed side | shared by BME (total χ²) and COPER (per-group χ² via `indices`, per Leung et al. 2016) |

Sources: [ssutils.py](soursop/ssutils.py#L615-L624), [ssutils.py](soursop/ssutils.py#L640-L727), [ssutils.py](soursop/ssutils.py#L712-L726), [ssutils.py](soursop/ssutils.py#L731-L748), [ssutils.py](soursop/ssutils.py#L753-L818), [ssutils.py](soursop/ssutils.py#L1048-L1092)

```mermaid
flowchart LR
    subgraph ssutils
        EO["ExperimentalObservable<br/>(equality / upper / lower)"]
        CHI["constraint_chi_squared"]
        RE["relative_entropy<br/>(S_KL penalty)"]
        WLR["weighted_linear_regression<br/>(iBME / iCOPER scale-offset)"]
        VW["validate_weights"]
    end
    subgraph ssbme ["ssbme: BME / iBME"]
        B["tunable θ penalty<br/>balance fit vs diversity"]
    end
    subgraph sscoper ["sscoper: COPER / iCOPER"]
        C["hard per-group χ² ≤ α<br/>no free regulariser"]
    end
    EO --> CHI
    CHI --> B & C
    RE --> B
    WLR --> B & C
    B -- "fit() → .weights" --> VW
    C -- "fit() → .weights" --> VW
```

Sources: [ssutils.py](soursop/ssutils.py#L615-L624), [weights.rst](docs/usage/weights.rst#L188-L205)

## End-to-End Worked Example

The canonical workflow: compute per-frame observables, fit weights against experiment with BME, then feed the resulting vector into any reweighting-capable method. The example also demonstrates the two invariant extremes the system guarantees — uniform weights reproduce the ordinary mean, and a one-hot weight isolates a single frame exactly.

```python
import numpy as np
from soursop.sstrajectory import SSTrajectory

TrajOb  = SSTrajectory('traj.xtc', 'start.pdb')
protein = TrajOb.proteinTrajectoryList[0]
n = protein.n_frames

# 1. default: every frame contributes equally
rg_per_frame = protein.get_radius_of_gyration()        # array, length n

# 2. uniform weights == the ordinary mean of the per-frame values
w_uniform = np.full(n, 1.0 / n)
rg_mean   = protein.get_radius_of_gyration(weights=w_uniform)
assert np.isclose(rg_mean, rg_per_frame.mean())

# 3. a one-hot weight isolates a single frame
w_one      = np.zeros(n); w_one[10] = 1.0
rg_frame10 = protein.get_radius_of_gyration(weights=w_one)
assert np.isclose(rg_frame10, rg_per_frame[10])

# 4. a real reweighting vector, produced inside SOURSOP by BME
from soursop.ssbme import BME, ExperimentalObservable
obs  = [ExperimentalObservable(value=23.0, uncertainty=1.0, name="Rg")]
calc = protein.get_radius_of_gyration().reshape(-1, 1)   # (n, 1)
w    = BME(obs, calc).fit(theta=2.0, auto_theta=False).weights
dmap_w, _ = protein.get_distance_map(weights=w)
nu, A0    = protein.get_scaling_exponent(weights=w)[:2]
```

Sources: [weights.rst](docs/usage/weights.rst#L91-L123), [weights.rst](docs/usage/weights.rst#L125-L140)

## Behavioral Guarantees at the Extremes

The system's contract is pinned by `soursop/tests/test_weights.py`, which encodes the extremes as executable specifications rather than prose:

| Scenario | Guaranteed behavior | Verified by |
|---|---|---|
| `weights=False` / `None` | strict no-op, original unweighted result | [test_weights.py](soursop/tests/test_weights.py#L25-L27) |
| Uniform weights `1/n` | equals unweighted ensemble mean to floating-point precision (`rtol=1e-12` on helpers, `1e-5` on public methods) | [test_weights.py](soursop/tests/test_weights.py#L92-L100), [test_weights.py](soursop/tests/test_weights.py#L134-L141) |
| One-hot weights | returns exactly that frame's value (`rtol=1e-9`, tested for *every* frame index) | [test_weights.py](soursop/tests/test_weights.py#L143-L154) |
| Wrong length / out-of-range / non-finite / non-numeric / sum ≠ 1 | `SSException`, raised through public methods too | [test_weights.py](soursop/tests/test_weights.py#L36-L66), [test_weights.py](soursop/tests/test_weights.py#L176-L185) |
| Sum within `etol` band | accepted at `1e-9` deviation; rejected at `1e-3` (default `etol=1e-7`) | [test_weights.py](soursop/tests/test_weights.py#L68-L75) |
| `stride` + valid weights | subsample then renormalise, sum restored to 1 | [test_weights.py](soursop/tests/test_weights.py#L77-L85) |
| One-hot weights into correlation methods | raises — needs ≥ 2 weight-bearing frames | [ssutils.py](soursop/ssutils.py#L601-L612) |

Sources: [test_weights.py](soursop/tests/test_weights.py#L1-L12), [weights.rst](docs/usage/weights.rst#L125-L140)

## Where to Go Next

The Frame Weights System is the *consumer* contract; the *producers* live downstream in the catalog. To learn how weights are fitted against experiment, proceed to [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) (tunable θ penalty balancing fit quality and ensemble diversity) and [COPER Ensemble Reweighting](16-coper-ensemble-reweighting) (hard per-group χ² constraints with no free regularisation parameter). For a complete applied workflow that ties observables, weights, and scattering data together, see [SAXS Reweighting Workflow](17-saxs-reweighting-workflow); the demo notebook `demo_examples/pnt_saxs_reweighting/reweighting_method_comparison.ipynb` compares all three approaches on the same ensemble. To understand which observables these weights act upon, revisit [Global Dimensions and Gyration Tensor](6-global-dimensions-and-gyration-tensor) and [Polymer Scaling and Exponent Estimation](7-polymer-scaling-and-exponent-estimation).
