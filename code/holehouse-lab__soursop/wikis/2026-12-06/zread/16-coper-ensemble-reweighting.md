

This page documents `soursop.sscoper`, the module implementing **COPER** (*Convex Optimization for Ensemble Reweighting*, Leung et al., *JCTC* 2016) and its iterative variant **iCOPER**. COPER reweights a molecular ensemble against experimental observables by *maximising ensemble entropy subject to a hard χ² constraint* — a fundamentally different formulation from the penalty-based [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting) implemented in `soursop.ssbme`. This page covers the mathematical formulation, the two-step solver and its scaling strategy, the complete public API, feasibility diagnostics, the χ²-limit scan, and interpretation pitfalls, with all claims traced to source.

Sources: [sscoper.py](soursop/sscoper.py#L13-L44), [coper.rst](docs/modules/coper.rst#L2-L18)

## Where COPER Sits in the Reweighting Stack

The module is deliberately self-contained (NumPy + SciPy only) and exposes a user-facing API intentionally parallel to BME, so identical code patterns work for both reweighters. It re-exports `ExperimentalObservable` from `soursop.ssutils` — the *same* container class used by BME — and provides `COPER`, `iCOPER`, the result containers `COPERResult` and `COPERScanResult`, and the shared scan helper `chi2_limit_scan` (the COPER analogue of BME's `theta_scan`). Because the output is a plain weight vector, the result plugs directly into SOURSOP's observable machinery described in [Frame Weights System](14-frame-weights-system).

Sources: [sscoper.py](soursop/sscoper.py#L46-L69), [sscoper.py](soursop/sscoper.py#L143-L150), [coper.rst](docs/modules/coper.rst#L12-L18)

The following diagram shows the module's data flow and its dependency on `ssutils` (shared with BME) and SciPy's constrained optimizers. Read it as: observables and per-frame calculated values enter either reweighter class; both converge on the same `COPERResult` container; the scan utility wraps repeated fits.

```mermaid
flowchart TB
    subgraph inputs["Inputs"]
        OBS["ExperimentalObservable list<br/>(value, uncertainty, constraint, group)"]
        CALC["calculated_values<br/>(n_frames, n_observables)"]
        W0["initial_weights (optional prior)"]
    end
    subgraph ssutils_home["soursop.ssutils (shared with BME)"]
        EO["ExperimentalObservable"]
        VAL["validate_reweighting_inputs,<br/>constraint_chi_squared,<br/>relative_entropy, weighted_linear_regression"]
    end
    subgraph sscoper_mod["soursop.sscoper"]
        COPER["COPER<br/>max S(w) s.t. χ² ≤ limit"]
        ICOPER["iCOPER<br/>+ scale/offset regression loop"]
        SCAN["chi2_limit_scan<br/>knee selection"]
        RES["COPERResult"]
        SRES["COPERScanResult"]
    end
    subgraph scipy["SciPy solver layer"]
        TC["trust-constr<br/>+ LinearOperator Hessians"]
        LBFGS["L-BFGS-B (feasibility)"]
    end
    EO --> OBS
    VAL --> COPER
    OBS --> COPER
    CALC --> COPER
    W0 --> COPER
    OBS --> ICOPER
    CALC --> ICOPER
    W0 --> ICOPER
    COPER --> RES
    ICOPER --> RES
    RES --> SCAN
    SCAN --> SRES
    COPER -.-> TC
    COPER -.-> LBFGS
```

Sources: [sscoper.py](soursop/sscoper.py#L126-L150), [coper.rst](docs/modules/coper.rst#L14-L18), [coper.rst](docs/modules/coper.rst#L289-L323)

## The Mathematical Problem: Constraint, Not Penalty

A simulation produces `N` frames with prior weights `w⁰` (uniform, or enhanced-sampling weights you supply). For each frame we have `M` calculated observables; the ensemble average is `⟨F_k⟩ = Σ_i w_i F_k(x_i)`. COPER seeks the weights that maximise the Shannon entropy `S(w) = −Σ w_i ln w_i` — i.e., stay as close as possible to the prior — *subject to fitting the data within error*: reduced `χ²(w) = (1/M) Σ_k ((⟨F_k⟩ − F_k^exp)/σ_k)² ≤ 1`, alongside `w_i ≥ 0` and `Σ w_i = 1`. SOURSOP generalises the objective to the relative entropy `−D_KL(w‖w⁰)` so non-uniform priors are supported; for the uniform prior the two differ only by the constant `ln N`. Critically, there is **no regularisation parameter θ**: the single knob is the χ² limit (default `1.0`, meaning agreement within experimental error), whereas BME solves the dual penalty `L = (M/2)χ² − θ·S`.

Sources: [sscoper.py](soursop/sscoper.py#L19-L44), [sscoper.py](soursop/sscoper.py#L156-L157), [coper.rst](docs/modules/coper.rst#L24-L44)

Three derived quantities make the fit interpretable, and each has a precise information-theoretic meaning. The **entropy reduction** `ΔS = S(w) − S(w⁰) = −D_KL(w‖w⁰) ≤ 0` (uniform prior) measures the information content of the data relative to the prior; in magnitude it equals the mean free-energy change `⟨ΔG⟩/kT` (Leung et al. eq. 10), which SOURSOP reports as `mean_delta_G_kT = KL(w‖w⁰)`. The effective fraction of frames is `φ = exp(−KL) ∈ (0, 1]`, and each frame's reweighting factor is `r_i = w_i / w0_i` (paper eq. 9a).

Sources: [sscoper.py](soursop/sscoper.py#L37-L44), [coper.rst](docs/modules/coper.rst#L46-L53), [sscoper.py](soursop/sscoper.py#L296-L301)

Both BME and COPER produce the least-biased maximum-entropy ensemble consistent with the data — they differ in *formulation* and in *which parameter you tune*. The table below consolidates the comparison (reduced χ² convention in both cases):

| Dimension | BME ([page](15-bayesian-maximum-entropy-reweighting)) | COPER (this page) |
|---|---|---|
| Formulation | Penalty: minimise `(M/2)χ² + θ·D_KL` | Hard constraint: maximise `S` s.t. `χ² ≤ 1` |
| Free parameter | `θ` (regularisation) | χ² limit (= error scaling) |
| Solved over | `M` Lagrange multipliers (dual); weights follow in closed form | `N` frame weights directly (primal) |
| Infeasibility | not signalled | reported explicitly (`feasible=False`) |
| Choosing the knob | L-curve `theta_scan` | `chi2_limit_scan` |
| Iterative variant | `iBME` (scale/offset) | `iCOPER` (scale/offset) |

Sources: [coper.rst](docs/modules/coper.rst#L229-L260), [sscoper.py](soursop/sscoper.py#L55-L64)

## The Two-Step Algorithm

`COPER.fit()` implements the paper's two-step procedure over the N frame weights. **Step 1 (χ² minimisation / feasibility)** minimises the summed per-group χ² over the simplex using unconstrained L-BFGS-B — fast because the softmax parameterisation (below) removes the simplex constraints, leaving a smooth unconstrained problem. If the minimum satisfies `χ² ≤ limit + FEASIBILITY_TOLERANCE` (1e-6), the problem is feasible; if not, *no reweighting of the prior can satisfy the data* — a diagnostic finding in its own right. With multiple observable groups, the summed minimiser can over-fit one group while another stays violated even when a jointly feasible point exists, so a failed step 1 triggers a refinement minimising the total squared violation `Σ_α max(χ²_α − limit, 0)²`, whose zero set is exactly the feasible region.

Sources: [sscoper.py](soursop/sscoper.py#L22-L27), [sscoper.py](soursop/sscoper.py#L1239-L1285), [sscoper.py](soursop/sscoper.py#L946-L962), [coper.rst](docs/modules/coper.rst#L41-L42)

**Step 2 (entropy maximisation)** maximises `−KL(w‖w⁰)` subject to a *hard* `χ²_α ≤ limit` per group via `trust-constr`, starting from the prior — the unconstrained entropy maximum, which is better conditioned than starting from the low-entropy χ² minimiser. Two safeguards sharpen the semantics: if the prior already satisfies every group limit it *is* the maximum-entropy solution (KL = 0) and is returned unchanged without running step 2; and a failed step 1 is only accepted as proof of infeasibility when a Frank-Wolfe lower bound certifies it (`metadata['infeasibility_certified']`), otherwise step 2 also runs — because the softmax parameterisation can stall above the true χ² minimum on large ensembles, and a false infeasibility verdict is worse than a wasted optimisation.

Sources: [sscoper.py](soursop/sscoper.py#L1292-L1299), [sscoper.py](soursop/sscoper.py#L268-L276), [coper.rst](docs/modules/coper.rst#L42)

The full control flow of a `fit()` call:

```mermaid
flowchart TD
    A["fit(chi2_limit)"] --> V["validate chi2_limit > 0,<br/>optimizer ∈ constrained set"]
    V --> Z{"any zero-prior-weight<br/>frames?"}
    Z -- yes --> ZF["fit on active subset,<br/>pin excluded frames at w = 0"]
    Z -- no --> B{"prior already satisfies<br/>every group limit?"}
    B -- yes --> R0["Return prior unchanged<br/>(KL = 0, max-entropy point)"]
    B -- no --> C["Step 1: L-BFGS-B on summed χ²<br/>over z (w = softmax(z), z0 = log w0)"]
    C --> D{"χ²_min ≤ limit + 1e-6?"}
    D -- "no, >1 group" --> E["Minimise total squared<br/>per-group violation"]
    E --> F{"χ²_min ≤ limit + tol?"}
    D -- yes --> G["Step 2: trust-constr<br/>max −KL(w‖w⁰) s.t. χ²_α ≤ limit"]
    F -- yes --> G
    F -- "no (Frank-Wolfe certified<br/>or fallback)" --> R1["feasible=False, success=False<br/>weights = χ² minimiser"]
    G --> R2["COPERResult:<br/>max-entropy feasible weights"]
    ZF --> R2
    R1 --> R3["COPERResult"]
```

Sources: [sscoper.py](soursop/sscoper.py#L1158-L1299), [sscoper.py](soursop/sscoper.py#L871-L876)

> [!TIP]
> Because the starting point is exactly `z0 = log(w0)`, priors are first-class citizens: pass enhanced-sampling weights as `initial_weights` and COPER finds the highest-`−KL` point consistent with both your prior *and* the data. Frames with prior weight exactly zero are excluded from the optimisation and pinned at zero — the relative entropy is infinite there (`w·ln(w/0)` diverges), so no amount of reweighting can resurrect a frame the prior excluded.

## Why It Scales: Softmax Reparameterisation and Matrix-Free Hessians

Two implementation decisions let COPER fit ~10⁵-conformer ensembles in seconds-to-tens-of-seconds. First, the simplex (`w_i ≥ 0`, `Σ w_i = 1`) is enforced *implicitly* by optimising over an unconstrained vector `z` with `w = softmax(z)`, so `trust-constr` handles only the few χ² constraints instead of `N` bounds plus a sum-to-one equality — tens of iterations instead of hundreds-to-thousands, with an identical optimum (the problem remains convex with a unique global solution). Second, both the entropy objective and each χ² constraint supply **exact analytic Hessians as matrix-free `scipy.sparse.linalg.LinearOperator`s**; a dense `N × N` Hessian for 100,000 frames would hold ~10¹⁰ entries (~80 GB) and is never formed.

Sources: [sscoper.py](soursop/sscoper.py#L832-L846), [sscoper.py](soursop/sscoper.py#L973-L999), [coper.rst](docs/modules/coper.rst#L55-L89)

The chain rule through the softmax (Jacobian `J = diag(w) − wwᵀ`) gives the generic Hessian-vector product `H_z v = u∘(g_w − a) + w∘(H_w u) − (b + c)w`, where `u = Jv` and `a, b, c` are three scalars — verified against finite differences in the source comments. The two w-space pieces have exactly the cheap structure that makes this worthwhile:

Sources: [sscoper.py](soursop/sscoper.py#L1008-L1030), [coper.rst](docs/modules/coper.rst#L91-L110)

| Component | w-space Hessian `H_w` | Structure | Matvec cost | Memory |
|---|---|---|---|---|
| Entropy `g = KL(w‖w⁰)` | `diag(1/w)` | effectively diagonal; the `w` in `u` cancels `1/w`, so `H_w u = v − (w·v)` — no division by small weights | `O(N)` | `O(N)` |
| Per-group χ² `χ²_α` | `(2/M_α) Σ_k f_k f_kᵀ/σ_k²` | constant, **rank ≤ M_α**; applied as `A @ ((A.T @ u) * inv_sig2)` with the stacked active columns `A` (only currently-violated observables for `upper`/`lower`) | `O(N·M_α)` | `O(N·M_α)` for the `(N, k)` column stack |

Sources: [sscoper.py](soursop/sscoper.py#L1032-L1111), [coper.rst](docs/modules/coper.rst#L113-L139)

The solver layer accepts a whitelist of constrained optimizers only — `trust-constr` (default), `SLSQP`, `COBYLA`, `COBYQA` — because unconstrained scipy methods silently ignore the χ² constraint and historically returned the prior with `success=True` while the limit was violated. The step-2 constraint is a `scipy.optimize.NonlinearConstraint` whose Jacobian and Hessian are both supplied analytically (the constraint Hessian is the Lagrange-weighted sum `Σ_α v_α H_z[χ²_α]`).

Sources: [sscoper.py](soursop/sscoper.py#L172-L226), [sscoper.py](soursop/sscoper.py#L1093-L1111), [sscoper.py](soursop/sscoper.py#L157-L167)

## Public API Surface

The module exports six names; everything else is internal. Construction is `Reweighter(observables, calculated_values, initial_weights=None)` followed by `fit(chi2_limit=1.0, max_iterations=2000, optimizer="trust-constr", verbose=True)`; the result is returned *and* cached on the instance (`reweighter.result`, `reweighter.chi2_limit`, `reweighter.scan_result`). Inputs are validated upfront by `validate_reweighting_inputs` (shape agreement, non-negative weights, positive uncertainties), and invalid `chi2_limit` values — including `nan`, which previously slipped through as a false "infeasible" verdict — are rejected before any optimisation.

Sources: [sscoper.py](soursop/sscoper.py#L143-L150), [sscoper.py](soursop/sscoper.py#L175-L198), [sscoper.py](soursop/sscoper.py#L848-L869)

| Object | Type | Role |
|---|---|---|
| `COPER` | class | Standard reweighting; calculated values must already be on the experimental scale |
| `iCOPER` | class | Iterative variant fitting an unknown global scale `α` and offset `β` (canonical case: SAXS) |
| `COPERResult` | dataclass | Weights, χ² (initial/min/final/limit), `feasible`, `phi`, `delta_S`, `mean_delta_G_kT`, `scale`/`offset`, iteration log |
| `COPERScanResult` | dataclass | χ²-limit scan arrays + knee-selected `optimal_chi2_limit` |
| `chi2_limit_scan` | function | Standalone scan over limits with infeasible-point exclusion |
| `ExperimentalObservable` | class | Re-exported from `ssutils`; one data point (value, uncertainty, constraint type, optional `group`) |

Sources: [coper.rst](docs/modules/coper.rst#L12-L18), [coper.rst](docs/modules/coper.rst#L289-L323)

## Worked Usage Pattern

The minimal end-to-end pattern — observables, per-frame calculated values, `fit`, and a feasibility guard — reads identically to BME except for the parameter name:

```python
import numpy as np
from soursop.sscoper import COPER, ExperimentalObservable

calc = np.column_stack([rg_per_frame, ree_per_frame])   # (n_frames, 2)
obs = [
    ExperimentalObservable(value=23.0, uncertainty=1.0, name="Rg"),
    ExperimentalObservable(value=60.0, uncertainty=2.0, name="Ree"),
]

coper = COPER(obs, calc)
result = coper.fit(chi2_limit=1.0)

if result.feasible:
    weights = result.weights      # plug into any SOURSOP observable
result.print_diagnostics()
```

Sources: [coper.rst](docs/modules/coper.rst#L145-L163), [sscoper.py](soursop/sscoper.py#L71-L80)

**Per-data-type χ² (groups).** When fitting several data kinds at once (e.g. RDCs and J-couplings, as in the paper), a single pooled χ² lets one data type dominate. Assign each observable a `group` label and COPER imposes a *separate* `χ²_α ≤ limit` for every group; observables without a group are pooled into one default group labelled `"all"`, and a user group named `"all"` is rejected at construction to prevent silent merging. An already-satisfied `upper`/`lower` bound only touches weights marginally (`φ ≈ 1`), exactly as in BME — the test suite asserts both behaviours, plus a BME parity check confirming BME tolerates observables carrying a `group=` tag it ignores.

Sources: [sscoper.py](soursop/sscoper.py#L878-L892), [coper.rst](docs/modules/coper.rst#L164-L178), [test_sscoper.py](soursop/tests/test_sscoper.py#L1-L74)

## Interpreting `COPERResult`

The result container reports every quantity needed to judge the fit. `chi_squared_min` is the step-1 (or refined step-1) optimum; `chi_squared_final` is the post-entropy-maximisation value, which pins at the limit whenever the constraint binds; `feasible` is true iff a point with every group at or below the limit was found. `metadata['feasibility_check']` records what settled the feasibility verdict (`"summed chi-squared"`, `"per-group violation"`, or `"prior already feasible"`).

Sources: [sscoper.py](soursop/sscoper.py#L252-L350)

| Field / property | Meaning | Interpretation guidance |
|---|---|---|
| `phi` | effective frame fraction `exp(−KL)` | low `φ` (large `|ΔS|`) ⇒ few frames dominate; the "ensemble" is effectively a handful of structures |
| `delta_S` | `S(w) − S(w⁰)`; `= −KL` for uniform prior | well-defined information content of each data type — a central comparison in the paper |
| `mean_delta_G_kT` | `KL(w‖w⁰)` (Leung eq. 10) | well beyond a few `kT` ⇒ model/experiment seriously inconsistent |
| `kl_divergence` | `−ln(φ)` | the general-prior information measure |
| `reweighting_factors` | `r_i = w_i/w0_i` per frame (0 for excluded frames) | frames to up- or down-weight relative to the prior |
| `predict(calculated_values)` | weighted average of *any* per-frame array (handles 1D input) | cross-validate on **independent** observables, never the fitting data |

Sources: [sscoper.py](soursop/sscoper.py#L296-L301), [sscoper.py](soursop/sscoper.py#L373-L426)

`diagnostics(warn_threshold=0.5)` returns a dict with two complementary effective sample sizes — the entropy-based `N_eff = N·φ` and the Rényi-2 participation ratio `1/Σw²`, which is more sensitive to a few dominant weights — plus weight statistics and a `warnings` list. Automatic warnings fire for: infeasibility; `φ` below the threshold; Rényi-2 `N_eff` below 10% of frames; weight range spanning more than 3 orders of magnitude; and failed fits (which get status `FAILED` and surface first in the list). `print_diagnostics()` renders the same report as formatted text.

Sources: [sscoper.py](soursop/sscoper.py#L428-L528), [sscoper.py](soursop/sscoper.py#L530-L589)

> [!TIP]
> Scaling the χ² limit is *exactly* equivalent to scaling all experimental uncertainties σ_k — the paper varies the limit over ~0.25–4 for precisely this reason. So if a fit is infeasible or drives `φ` to a near-dictatorship, you can loosen the limit instead of editing uncertainties, with identical mathematics: the limit *is* the error budget, and it must include both experimental *and* forward-model error.

## iCOPER: Reweighting with Unknown Scale and Offset

For data with an unknown global scale and/or offset — the canonical case being SAXS, where the calculated intensity curve carries an arbitrary scale and a flat background — `iCOPER` alternates two steps, the analogue of `iBME` for BME: (1) a by-default `1/σ²`-weighted linear regression of the ensemble-averaged calculated values against the experimental values yields scale `α` and offset `β`, applied as `calc → α·calc + β`; (2) a standard COPER step on the rescaled data. Because COPER pins χ² at the limit whenever the constraint binds, convergence *cannot* be judged on χ² as in iBME; iCOPER instead stops when the scale/offset update itself becomes negligible (`|α − 1| < ftol` and `|β| < ftol` × the spread of the experimental values), bounded by `max_icoper_iterations`.

Sources: [coper.rst](docs/modules/coper.rst#L181-L201), [sscoper.py](soursop/sscoper.py#L55-L64), [test_sscoper.py](soursop/tests/test_sscoper.py#L17-L19)

The returned `COPERResult` reports the **net** `scale` and `offset` relative to the original input (not the last iteration's values), plus a per-iteration log in `icoper_iterations` (each entry: `iteration`, `scale`, `offset`, `chi_squared`, `feasible`, `diff`). Set `fit_offset=False` for scale-only fitting and `lr_weights=False` for an unweighted regression. Dedicated accessors `get_icoper_weights()` and `get_icoper_stats()` expose the iteration trace. The motivating problem is the EROS-style SAXS scale ambiguity (Różycki et al. 2011), and the test suite verifies iCOPER recovers a planted `calc = α·true + β` relationship.

Sources: [coper.rst](docs/modules/coper.rst#L189-L201), [sscoper.py](soursop/sscoper.py#L318-L327), [coper.rst](docs/modules/coper.rst#L299-L309)

The bundled SAXS demo (`demo_examples/pnt_saxs_reweighting/coper_saxs_reweighting.ipynb`) shows the production pattern on a 600-conformer STARLING ensemble of PNT against a 76-point experimental curve (prior reduced χ² = 4.40): load per-frame scattering profiles, interpolate onto a common q-grid, then pre-scale the computed curves onto the experimental scale *once* using the prior average — because plain `COPER`, like BME, compares computed and experimental values directly. `iCOPER` is the drop-in choice when that pre-scaling is not possible.

Sources: [coper_saxs_reweighting.ipynb](demo_examples/pnt_saxs_reweighting/coper_saxs_reweighting.ipynb#L1-L120)

## Choosing the χ² Limit: `chi2_limit_scan`

The χ² limit plays the role BME's `θ` plays and is chosen the same way — scan it and look for the knee of the trade-off between fit quality (χ²) and ensemble diversity (KL / `φ`):

```python
scan = coper.scan_chi2_limit(chi2_limits=(0.25, 4.0), n_points=10)
scan.print_summary()
print("recommended limit:", scan.optimal_chi2_limit)
result = coper.fit(chi2_limit=scan.optimal_chi2_limit)
```

Sources: [coper.rst](docs/modules/coper.rst#L204-L213)

The scan utility is shared by both reweighters (`reweighter="coper"` or `"icoper"`), builds its grid via `build_scan_grid` (linear or log scale), and refuses to accept `chi2_limit`/`verbose` in `fit_kwargs` since the scan sets those itself. Knee selection (`find_optimal_theta`, reused from the BME L-curve machinery) is applied only over **feasible and successful** limits — an infeasible limit has no maximum-entropy solution (its weights are the χ² minimiser) and must not be selected while a feasible alternative exists. If some limits were infeasible, or *all* were, an `SSWarning` explains the consequence (the selected weights would be χ² minimisers, not max-entropy solutions); failed-but-feasible fits are likewise excluded, and all raw results remain inspectable in `scan.results`.

Sources: [sscoper.py](soursop/sscoper.py#L700-L787), [coper.rst](docs/modules/coper.rst#L204-L213)

## Common Pitfalls and Validation Checklist

The documentation codifies an interpretation discipline that the test suite enforces mechanically. The non-negotiables:

| Check | What it means | Action if violated |
|---|---|---|
| `result.feasible` first | no reweighting can reproduce the data at this limit | loosen limit/uncertainties — or improve sampling/force field; reweighting cannot create conformations the ensemble never sampled |
| `φ` not extreme | a handful of frames dominating ⇒ not an ensemble | loosen the limit; report `N_eff` alongside χ² |
| two effective sample sizes | entropy-based `Nφ` vs Rényi-2 `1/Σw²` disagree ⇒ skew distribution | trust the more pessimistic one |
| realistic σ_k | σ must include experimental *and* forward-model error | remember limit-scaling ≡ σ-scaling |
| validate out-of-sample | χ² on fitted observables only improves, by construction | predict *independent* observables via `result.predict`, or check `ΔS` reproducibility across independent ensemble subsets |

Sources: [coper.rst](docs/modules/coper.rst#L216-L226)

The behavioural invariants asserted by `soursop/tests/test_sscoper.py` — valid simplex, `χ²_final ≤ limit`, `φ ∈ (0, 1]`, `ΔS ≤ 0`, infeasible targets yielding `feasible=False` with weights at the χ²-minimiser, satisfied bounds barely perturbing weights, per-group constraints honoured, scan arrays with `|KL|` decreasing as the limit loosens, and iCOPER recovering planted scale/offsets — constitute the module's executable specification and are a useful reference when extending it.

Sources: [test_sscoper.py](soursop/tests/test_sscoper.py#L1-L22), [test_sscoper.py](soursop/tests/test_sscoper.py#L42-L45)

## Key References

The implementation is adapted from the COPER method and should be cited as: Leung, H. T. A., Bignucolo, O., Aregger, R., Dames, S. A., Mazur, A., Bernèche, S. & Grzesiek, *A Rigorous and Efficient Method To Reweight Very Large Conformational Ensembles Using Average Experimental Data and To Determine Their Relative Information Content*, J. Chem. Theory Comput. **12**, 383–394 (2016), doi:10.1021/acs.jctc.5b00759. Foundational context includes Kullback & Leibler (1951) for the relative entropy, Bottaro, Bengtsen & Lindorff-Larsen (2020) for the BME/iBME contrast, Hummer & Köfinger (2015) for Bayesian/replica refinement, and Różycki et al. (2011) for the EROS scale/offset problem motivating iCOPER.

Sources: [sscoper.py](soursop/sscoper.py#L82-L109), [coper.rst](docs/modules/coper.rst#L263-L275)

## Where to Go Next

For the penalty-formulation counterpart and its `theta`/L-curve workflow, read [Bayesian Maximum Entropy Reweighting](15-bayesian-maximum-entropy-reweighting); for how either reweighter's output weights flow into SOURSOP observables, see [Frame Weights System](14-frame-weights-system); for the complete end-to-end SAXS pipeline comparing BME, BME-custom and COPER on the same data, follow [SAXS Reweighting Workflow](17-saxs-reweighting-workflow). To judge whether a large `|ΔS|` reflects genuine data information or sampling deficiency, consult [Sampling Convergence Assessment](20-sampling-convergence-assessment).
