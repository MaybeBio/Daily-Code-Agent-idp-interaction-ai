

Reweighting is the bridge between simulation and experiment: given an ensemble whose calculated observables disagree with measured values, find the *minimal* modification of frame weights that restores agreement. SOURSOP implements this in `soursop/ssbme.py`, a self-contained NumPy/SciPy module adapted from the reference BME implementation of Bottaro, Bengtsen & Lindorff-Larsen, exposed through three reweighters — `BME`, `iBME`, and `BMECustom` — plus an L-curve `theta_scan` for automatic regularisation selection and a shared `ExperimentalObservable` container. This page covers the mathematical objective, the dual (Lagrange multiplier) optimization strategy, each reweighter's mechanics, theta selection, and how to read and trust the resulting weights. For the lighter-weight frame-weight plumbing these results plug into, see [Frame Weights System](14-frame-weights-system); for the hard-constraint alternative, see [COPER Ensemble Reweighting](16-coper-ensemble-reweighting).

Sources: [ssbme.py](soursop/ssbme.py#L13-L46), [bme.rst](docs/modules/bme.rst#L2-L20)

## The Reweighting Problem and the BME Functional

A simulation yields `N` conformations with prior weights `w⁰ᵢ` (uniform, or enhanced-sampling weights you supply), and per-frame calculated values for `M` observables whose weighted average `⟨Fₖ⟩ = Σᵢ wᵢ Fₖ(xᵢ)` disagrees with experiment `Fₖᵉˣᵖ ± σₖ`. BME answers the question "what is the smallest change to the weights that reconciles the averages?" by minimising the functional `L(w) = ½χ²(w) + θ·D_KL(w‖w⁰)`, where `χ²` is the Gaussian-error disagreement with experiment and `D_KL = Σᵢ wᵢ ln(wᵢ/w⁰ᵢ)` is the relative entropy measuring how far the posterior drifts from the prior. The hyperparameter `θ` trades the two terms: small `θ` fits the data aggressively (risking ensemble collapse), large `θ` keeps the ensemble close to the prior.

Sources: [bme.rst](docs/modules/bme.rst#L23-L46), [ssbme.py](soursop/ssbme.py#L13-L19)

The crucial efficiency property: for the Gaussian `χ²`, this convex problem has a closed-form exponential solution `wᵢ ∝ w⁰ᵢ·exp(−Σₖ λₖ Fₖ(xᵢ))`, so the optimizer only needs to search the `M`-dimensional space of **Lagrange multipliers** `λₖ` — never the `N`-dimensional weight space. This is why BME scales to very large ensembles: a 10,000-frame fit against 20 observables optimises 20 variables, not 10,000. SOURSOP solves this dual problem with `scipy.optimize.minimize` (default `L-BFGS-B`, analytic gradient) in `BME._objective_and_gradient`, which computes `L = λ·Fᵉˣᵖ + (θ/2)λ·Σ²λ + log Z` using `logsumexp` for numerical stability and divides both objective and gradient by `θ` to keep the optimizer's stopping tolerance scale-free.

Sources: [bme.rst](docs/modules/bme.rst#L43-L46), [ssbme.py](soursop/ssbme.py#L839-L870), [ssbme.py](soursop/ssbme.py#L900-L907)

> [!TIP]
> Before optimizing, `BME.__init__` standardises every observable: each column is shifted by its prior mean and divided by `d = (spread + σ)/2`, exactly matching the reference implementation's z-scoring. This is not cosmetic — the optimizer's tolerance is absolute, so without it observables small in absolute units (e.g. SAXS intensities in cm⁻¹) stopped at iteration 0 and returned the prior with `success=True`. Multipliers are reported back in observable units by dividing by `self._scale`.

Sources: [ssbme.py](soursop/ssbme.py#L798-L813), [ssbme.py](soursop/ssbme.py#L929-L931)

## Module Architecture: One Problem, Three Solvers

The module separates concerns cleanly: mathematical primitives live in `soursop/ssutils.py` and are shared with the COPER reweighter; the `ssbme` module imports and re-exports them (aliases `_srel`, `_weighted_linear_regression`, `_validate_inputs` preserve internal call sites), so `ExperimentalObservable`, `find_optimal_theta`, `MIN_WEIGHT_THRESHOLD`, and `VALID_CONSTRAINTS` have identical semantics whether you import from `soursop.ssbme` or `soursop.sscoper`. All public names are declared in `__all__`: the three reweighters, three result containers (`BMEResult`, `BMECustomResult`, `ThetaScanResult`), `theta_scan`, and the shared utilities.

Sources: [ssbme.py](soursop/ssbme.py#L103-L124), [ssbme.py](soursop/ssbme.py#L250-L262), [ssutils.py](soursop/ssutils.py#L615-L629)

```mermaid
flowchart TB
    subgraph shared["ssutils.py — shared reweighting primitives"]
        EO["ExperimentalObservable<br/>value / uncertainty / constraint / group"]
        RE["relative_entropy<br/>(D_KL, MIN_WEIGHT_THRESHOLD=1e-50)"]
        CC["constraint_chi_squared<br/>(equality-aware reduced χ²)"]
        WLR["weighted_linear_regression<br/>(sklearn-free WLS)"]
        VI["validate_reweighting_inputs"]
        FO["find_optimal_theta<br/>(perpendicular / curvature knee)"]
        BSG["build_scan_grid"]
    end

    subgraph ssbme["ssbme.py — reweighters"]
        BME["BME<br/>dual maxent: optimize M lambdas"]
        IBME["iBME<br/>alternating scale/offset + maxent"]
        BC["BMECustom<br/>direct weight-space, pluggable cost"]
        TS["theta_scan<br/>L-curve grid + knee selection"]
        BR["BMEResult<br/>weights · φ · χ² · predict · diagnostics"]
        BCR["BMECustomResult<br/>cost · φ · reweighting_factors"]
        TSR["ThetaScanResult<br/>optimal_theta · per-theta results"]
    end

    EO --> BME & IBME & BC
    VI --> BME & IBME & BC
    RE --> IBME & BC
    CC --> BME
    WLR --> IBME
    FO & BSG --> TS
    BME --> BR & TS
    IBME --> BR & TS
    BC --> BCR
    TS --> TSR
```

The three solvers are distinguished by their input data shape and what nuisance parameters they absorb:

| Reweighter | Input shape | Optimizes | Use when | Result class |
|---|---|---|---|---|
| `BME` | `(n_frames, n_observables)` | `M` Lagrange multipliers | Calc and exp values are on the same scale (e.g. Rg in Å vs SAXS-derived Rg) | `BMEResult` |
| `iBME` | `(n_frames, n_observables)` | `M` multipliers + net scale/offset | Unknown global scale and/or offset links calc to exp (the SAXS case) | `BMEResult` (with `scale`/`offset`/`ibme_iterations`) |
| `BMECustom` | experiment `(m,)`, calc `(n_frames, m)` | `N` weights directly via softmax | Profile data, or a non-Gaussian cost (log-scale χ², etc.) | `BMECustomResult` |

Sources: [ssbme.py](soursop/ssbme.py#L21-L42), [bme.rst](docs/modules/bme.rst#L12-L20), [bme.rst](docs/modules/bme.rst#L124-L140)

## BME: The Standard Maximum-Entropy Fit

Construction takes a list of `ExperimentalObservable` and a `(n_frames, n_observables)` array; `fit` then either uses a supplied `theta` or, with `auto_theta=True` (the default when `theta` is omitted), runs the L-curve scan and returns the knee result in one step. Frames with zero prior weight are special-cased: their calculated values are zeroed in the internal working copy (a NaN there cannot poison the sums) and they receive exactly zero posterior weight — diagnostics therefore only count frames the prior already supports. Lambda initialization uses a locally seeded RNG (`default_rng(0)`), making fits reproducible run-to-run while the dual's convexity guarantees the optimum is independent of the start.

Sources: [ssbme.py](soursop/ssbme.py#L726-L788), [ssbme.py](soursop/ssbme.py#L963-L999), [bme.rst](docs/modules/bme.rst#L57-L79)

```python
import numpy as np
from soursop.ssbme import BME, ExperimentalObservable

calc = np.column_stack([rg_per_frame, ree_per_frame])   # (n_frames, n_observables)
obs = [
    ExperimentalObservable(value=23.0, uncertainty=1.0, name="Rg"),
    ExperimentalObservable(value=60.0, uncertainty=2.0, name="Ree"),
]
bme = BME(obs, calc)
result = bme.fit(theta=2.0, auto_theta=False)
print(result)          # χ² before/after, φ, θ
weights = result.weights   # plug into any SOURSOP observable
```

Sources: [bme.rst](docs/modules/bme.rst#L62-L79)

**Constraints.** Each observable carries a `constraint` field validated in `__post_init__` (`uncertainty` must be finite and positive; `constraint` must be a valid string). One-sided restraints are elegant in the dual formulation: they become sign bounds on the corresponding Lagrange multiplier via `get_bounds()`, so an already-satisfied bound leaves the ensemble essentially untouched (φ ≈ 1).

| Constraint | Semantics | Penalised side | Multiplier bounds |
|---|---|---|---|
| `"equality"` (default) | Match `value` within `uncertainty` | Both deviations | `(None, None)` |
| `"upper"` | Observable must not exceed `value` | Only `⟨F⟩ > value` | `(0.0, None)` |
| `"lower"` | Observable must not fall below `value` | Only `⟨F⟩ < value` | `(None, 0.0)` |

Sources: [ssutils.py](soursop/ssutils.py#L634-L726), [ssutils.py](soursop/ssutils.py#L712-L726), [ssbme.py](soursop/ssbme.py#L196-L224), [bme.rst](docs/modules/bme.rst#L81-L87)

> [!TIP]
> The one-sided-constraint mechanism has a sharp edge: multiplier bounds require a bounded scipy optimizer. `_check_optimizer` raises `SSException` if any observable is `upper`/`lower` and you pass `BFGS`, `CG`, or another unbounded method — those methods would silently drop the bounds with only a `RuntimeWarning`, turning your one-sided restraint into an equality pull while `chi_squared_final` still reports the one-sided value. Allowed optimizers are `L-BFGS-B` (default), `TNC`, `SLSQP`, `trust-constr`.

Sources: [ssbme.py](soursop/ssbme.py#L168-L224), [ssbme.py](soursop/ssbme.py#L899-L907)

## iBME: Iterative Scale/Offset Refinement

For techniques like SAXS, the *shape* of the calculated curve is meaningful but its absolute scale and a flat background are not — calc and experiment differ by an unknown `α·calc + β`. `iBME` (ported from the reference `Reweight.ibme`) alternates two steps until `χ²` stabilises: a `1/σ²`-weighted linear regression of ensemble-averaged calculated values against experimental values (a closed-form NumPy replacement for sklearn's `LinearRegression`, raising `SSException` on degenerate regressions rather than returning NaN), followed by a standard maxent step on the rescaled data. Scale and offset accumulate across iterations; the returned `BMEResult` reports the **net** `scale`/`offset` relative to the original input plus a per-iteration `ibme_iterations` log.

Sources: [bme.rst](docs/modules/bme.rst#L90-L100), [ssbme.py](soursop/ssbme.py#L1249-L1313), [ssutils.py](soursop/ssutils.py#L753-L818)

```mermaid
flowchart TD
    A["Start: prior weights w⁰,<br/>net_scale=1, net_offset=0"] --> B["Weighted average ⟨calc⟩<br/>under current weights"]
    B --> C["WLS regression:<br/>exp ≈ α·⟨calc⟩ + β<br/>(weights = 1/σ² if lr_weights)"]
    C --> D["Rescale calc ← α·calc + β<br/>accumulate net_scale *= α<br/>net_offset ← α·net_offset + β"]
    D --> E["Inner BME fit<br/>at fixed θ"]
    E --> F["Adopt new weights,<br/>record |Δχ²| in ibme_iterations"]
    F --> G{"|Δχ²| < ftol?"}
    G -- "Yes" --> H["Converged:<br/>success = inner_fit ∧ loop_converged"]
    G -- "No, < max_ibme_iterations" --> B
    G -- "No, budget exhausted" --> I["success = False<br/>+ SSWarning emitted"]
```

Sources: [ssbme.py](soursop/ssbme.py#L1272-L1361)

Two guardrails deserve attention. First, iBME refuses to run with fewer observables than fitted parameters (`fit_offset=True` needs ≥ 2 observables) and warns when the count is *exactly* equal — a scale-and-offset fit against two observables is exactly determined, mapping any ensemble onto any target, so `χ²` collapses to zero and weights stay at the prior while looking "successful." Second, success requires **both** the inner BME fit and the outer loop to have converged: running out of `max_ibme_iterations` yields `success=False`, `metadata['converged']=False`, and a warning. Use `fit_offset=False` for scale-only, `lr_weights=False` for an unweighted regression. Note the caveat: iBME is not a safe default — the regression step absorbs model error into the scale, so reserve it for cases where a genuine global scale/offset exists.

Sources: [ssbme.py](soursop/ssbme.py#L1249-L1270), [ssbme.py](soursop/ssbme.py#L1349-L1361), [bme.rst](docs/modules/bme.rst#L117-L119)

## BMECustom: Profile Reweighting with a Pluggable Cost

`BME`'s exponential solution is a special property of the Gaussian χ². When you want a non-Gaussian goodness-of-fit (e.g. χ² on log intensities) or are working directly with a whole experimental profile, `BMECustom` abandons the dual trick and optimises the `N` weights **directly**: minimise `L(w) = cost(w) + θ·D_KL(w‖w⁰)` over the simplex, enforced internally by a softmax reparameterisation `w = softmax(z)` that reduces the problem to unconstrained L-BFGS-B in `z` and avoids boundary pathologies. It takes an experimental vector `(m,)`, a per-conformer matrix `(n_frames, m)`, an optional scalar/vector `uncertainty` for the default cost, and an optional `cost_function(experiment, calculated_values, weights) -> float` — which *must* accept the weights, since reweighting sensitivity only enters through the weighted prediction.

Sources: [ssbme.py](soursop/ssbme.py#L1718-L1796), [bme.rst](docs/modules/bme.rst#L124-L142)

```python
from soursop.ssbme import BMECustom

bmec = BMECustom(I_exp, calc_I, uncertainty=sigma_exp)
result = bmec.fit(theta=1.0)

# custom cost: chi-squared on a log scale
def log_chi2(experiment, calculated_values, weights):
    avg = weights @ calculated_values
    return float(np.mean((np.log(avg) - np.log(experiment)) ** 2))

result = BMECustom(I_exp, calc_I, cost_function=log_chi2).fit(theta=1.0)
```

Sources: [bme.rst](docs/modules/bme.rst#L144-L157)

**θ is not on BME's scale.** `BME` minimises `(m/2)·χ²_red + θ·D_KL` whereas `BMECustom` (default cost) minimises `χ²_red + θ·D_KL` — the same problem up to a factor `m/2`, so `BMECustom(...).fit(theta=2*theta_bme/m)` reproduces `BME(...).fit(theta=theta_bme)`. The reduced form keeps penalty strength independent of profile length (a 500-point SAXS curve and a 50-point one need comparable θ). The default χ² path uses an analytic gradient; supplying a custom cost triggers finite differences (one cost evaluation per weight), so expensive costs on large ensembles are slow, and convexity — hence a unique optimum — is only guaranteed for convex costs. The result class swaps `chi_squared_*` for `cost_initial`/`cost_final` and adds per-frame `reweighting_factors` `rᵢ = wᵢ/w⁰ᵢ`.

Sources: [ssbme.py](soursop/ssbme.py#L1745-L1759), [ssbme.py](soursop/ssbme.py#L1790-L1796), [bme.rst](docs/modules/bme.rst#L159-L163)

## Choosing θ: The L-Curve Scan

θ is the single most important choice and should never be left arbitrary. The principled approach is an L-curve scan: fit over a grid of θ, plot final χ² against relative entropy (or φ), and pick the "knee" — beyond it, extra entropy buys little χ² improvement. `theta_scan` (also exposed as `BME.scan_theta` / `iBME.scan_theta`) automates this: it accepts a `(min, max)` tuple expanded into a log-spaced grid (`build_scan_grid` rejects non-positive endpoints, wrong tuple lengths, and — a past bug class — silently misreading explicit lists as ranges), forwards extra `fit` kwargs, and excludes failed fits from knee selection with an `SSWarning` (if *every* fit fails, it raises rather than silently returning index 0).

Sources: [bme.rst](docs/modules/bme.rst#L166-L178), [ssbme.py](soursop/ssbme.py#L44-L46), [ssbme.py](soursop/ssbme.py#L593-L722), [ssutils.py](soursop/ssutils.py#L876-L938)

```python
scan = bme.scan_theta(theta_range=(0.01, 50.0), n_points=20)
scan.print_summary()
print("recommended theta:", scan.optimal_theta)
result = bme.fit(theta=scan.optimal_theta, auto_theta=False)
```

Sources: [bme.rst](docs/modules/bme.rst#L171-L176)

Knee detection offers two methods, both operating on min-max-normalised coordinates:

| Method | Algorithm | Behaviour |
|---|---|---|
| `"perpendicular"` (default) | Maximum perpendicular distance from each point to the endpoint chord | Robust general-purpose choice; degenerate curves fall back to the midpoint |
| `"curvature"` | Maximum Menger curvature from 3-point estimates | Curvature defined only at interior points — endpoints are excluded (an earlier version copied neighbour curvature to endpoints, mis-selecting index 0 on 3-point scans) |

Sources: [ssutils.py](soursop/ssutils.py#L823-L871), [ssutils.py](soursop/ssutils.py#L943-L975)

## Reading the Result: φ, Two Effective Sample Sizes, and Warnings

Every fit returns a `BMEResult` dataclass carrying `weights`, `initial_weights`, `lambdas` (in observable units), `chi_squared_initial`/`chi_squared_final` (both **reduced**, i.e. χ²/m), `phi`, optimizer bookkeeping, and — for iBME — the net `scale`/`offset` and `ibme_iterations` log. The headline diagnostic is the **fraction of effective frames** `φ = exp(−D_KL(w‖w⁰)) ∈ (0,1]`: φ ≈ 1 means little reweighting was needed; φ ≪ 1 means a handful of frames dominate and the "ensemble" is statistically a few structures. `kl_divergence` is derived as `−ln(φ)`, and `predict(calculated_values)` computes weighted averages of *any* per-frame observable with the fitted weights — the recommended route for validating on observables held out of the fit.

Sources: [ssbme.py](soursop/ssbme.py#L274-L332), [ssbme.py](soursop/ssbme.py#L351-L379), [bme.rst](docs/modules/bme.rst#L48-L54), [bme.rst](docs/modules/bme.rst#L184-L190)

`diagnostics(warn_threshold=0.5)` returns the same information `print_diagnostics` renders as a formatted report, computing statistics only over frames with non-zero *prior* weight (pre-2.0.6, a no-op fit on a prior with dead frames triggered spurious diversity warnings) and emitting a curated warning set:

| Warning | Trigger | Meaning |
|---|---|---|
| Low Phi | `φ < warn_threshold` (default 0.5) | Significant diversity loss; raise θ or loosen σₖ |
| Low effective sample size | Rényi-2 `1/Σw² < 0.1·n` | Only ~10% of frames effectively used |
| Large weight range | `log₁₀(max/min) > 3` orders of magnitude | A few frames dominate |
| High final reduced χ² | `χ²_red > 2.0` | Poor fit; ensemble may be incompatible with data |
| Fit failed | `success=False` or non-finite φ/χ² | Weights are not a converged reweighting |

Sources: [ssbme.py](soursop/ssbme.py#L381-L482)

Note that diagnostics deliberately report **two** effective sample sizes: the entropy-based `N·φ` (the standard BME measure) and the Rényi-2 participation ratio `1/Σw²`, which is far more sensitive to a few dominant weights — a fit can look healthy by φ while carrying four frames. A subtle invariant worth knowing: failed BME fits return the *prior* weights with `χ²_final = NaN` and `φ = NaN`, and the diagnostics layer converts that from the historical "OK — No issues detected" into an explicit `FAILED` status.

Sources: [ssbme.py](soursop/ssbme.py#L396-L406), [ssbme.py](soursop/ssbme.py#L455-L482), [ssbme.py](soursop/ssbme.py#L947-L961)

## Practical Guidance and Common Pitfalls

The module's own documentation distils the validation discipline: check that χ² actually decreased (or that the ensemble already agreed — if it barely moved, check `result.success`); keep φ away from the floor; supply realistic uncertainties that include *both* experimental and forward-model error (too tight forces aggressive low-φ reweighting, too loose and nothing happens); never validate on the fitting data — χ² on the fitted observables always improves, so assess quality by predicting independent observables via `predict`; and remember that reweighting only redistributes weight among already-sampled conformations — it cannot rescue inadequate sampling or a poor force field.

Sources: [bme.rst](docs/modules/bme.rst#L181-L191), [bme.rst](docs/modules/bme.rst#L119-L122)

The literature lineage is documented in the module docstring and docs page for citation purposes: the BME procedure follows Bottaro, Bengtsen & Lindorff-Larsen (*Methods Mol. Biol.* 2112, 2020; reference implementation at the KULL-Centre GitHub), the objective is the `Gamma(λ)` functional of Cesari/Bussi, the framework is mathematically equivalent to Hummer & Köfinger's BioEn, and the θ scaling convention originates in Rozycki/Hummer's EROS work — which also framed the SAXS scale/offset problem iBME addresses.

Sources: [ssbme.py](soursop/ssbme.py#L59-L92), [bme.rst](docs/modules/bme.rst#L194-L201)

## Where to Go Next

To push the fitted weights back into trajectory-level observables and per-frame bookkeeping, continue with [Frame Weights System](14-frame-weights-system), which covers how `result.weights` flows through SOURSOP's weight plumbing. If you need a *hard* `χ² ≤ 1` guarantee per data type instead of BME's tunable penalty — and can reuse the same `ExperimentalObservable` objects — see [COPER Ensemble Reweighting](16-coper-ensemble-reweighting), which shares this module's primitives and L-curve machinery. For the complete end-to-end application to SAXS data, including `BME` vs `iBME` vs `BMECustom` on a real system, follow [SAXS Reweighting Workflow](17-saxs-reweighting-workflow); the demo notebooks under `demo_examples/pnt_saxs_reweighting/` (`bme_rg_reweighting.ipynb`, `bmecustom_saxs_reweighting.ipynb`, `reweighting_method_comparison.ipynb`) provide executable companions.
