

Everything downstream of the two-exponent density — normalization, ⟨Rg⟩, σ, skewness, kurtosis, CDF and quantiles — is computed by trapezoid quadrature on a fixed log-space grid. This page dissects the single module that owns that machinery (`idprg/distribution.py`), its differentiable JAX twin, and the per-consumer variants in `mdfit.py` and `metrics.py`, closing with the accuracy guarantees that make fixed-grid quadrature viable here.

Sources: [distribution.py](idprg/distribution.py#L1-L11), [MODEL.md](MODEL.md#L15-L25)

## The Quadrature Domain: t = ln s

The module fixes a single working grid: `T = np.linspace(-3.0, 2.0, 4001)` on `t = ln s` with `s = Rg / S_m`, i.e. the relative radius spans e⁻³ ≈ 0.05 to e² ≈ 7.4 around the mode. Trapezoid weights `_W` are uniform with half-weights at the two endpoints and are stored once as `LOG_W` (line 22), so every downstream computation is a logsumexp-weighted sum rather than repeated `np.trapezoid` setup. Working in log space is not cosmetic: the s^δ stretched-chain tail and the s⁻ᵍ excluded-volume wall span extreme magnitudes, and a fixed *relative* resolution of Δt = 1.25·10⁻³ captures both ends of a density that varies over hundreds of nm of Rg across the proteome.

The parametrization `nu = 1/3 + (2/3)·expit(u)` (with the exact inverse `u_of`) confines ν to its physical interval (1/3, 1), which is precisely the domain where `exponents(nu)` is finite: the wall exponent `g = D/(νD − 1)` requires ν > 1/3 and the tail exponent `δ = 1/(1 − ν)` requires ν < 1. At s = 1 the two potential terms balance, which is why `S_m` is literally the mode of the distribution and can serve as the grid's anchor point.

Sources: [distribution.py](idprg/distribution.py#L19-L35), [MODEL.md](MODEL.md#L17-L22)

## From Parameters to a Normalized Density

Three small functions chain together to produce a normalized density. First `_f` evaluates the two-exponent potential, but with both exponentials' arguments capped at 700.0 via `xp.minimum` — beyond that, `exp` would overflow float64. Second, `_log_mass` assembles the per-grid-point unnormalized log mass `-exp(lnA)·f(T) + T + LOG_W`, where the `+ T` term is the Jacobian of the measure change ds = s·dt. Third, `logsumexp` over the grid axis yields `ln Z`, and `logpdf` returns `-exp(lnA)·f(ln Rg − ln S_m) − logz` — a density in Rg with units nm⁻¹. Note the `+ lnSm` folded into `logz`: it is the second half of that Jacobian, converting the s-space normalizer into an Rg-space one.

The numpy API's broadcasting convention is explicit and load-bearing: `logpdf(rg, lnA, lnSm, nu)` treats the parameters' leading shape as the protein batch and gives `rg` a trailing axis, achieved by appending `[..., None]` to `g, dl, lnA, lnSm, logz` (lines 55–56). One call scores any (proteins × points) block of Rg values.

> [!TIP]
> The `min(x, 700)` guard is deliberate: saturated arguments make the *outer* `exp` in `_log_mass` underflow those nodes to exactly zero mass, which is the correct limit — and because it is a plain `minimum` rather than a clip-into-range, it stays autodiff-friendly for the JAX twin.

Sources: [distribution.py](idprg/distribution.py#L38-L61)

## Moments by Trapezoid Integration

`grid(lnA, lnSm, nu)` is the pivot between density evaluation and everything else: it returns the Rg nodes `exp(lnSm + T)` together with normalized weights `w = exp(lm − logsumexp(lm)) / _W` — mass *per unit ln Rg* at each node. Dividing by `_W` is what makes the weights directly consumable by `np.trapezoid(·, T)`, which supplies the spacing internally. `moments` then computes the raw central moments `∫w·r dt`, `∫w·(r−m)² dt` and converts to `(mean, sigma, skewness, excess kurtosis)` with the standard `v^1.5` and `v²` normalizations — all in one vectorized pass over the protein batch (lines 71–78).

This function is the public prediction surface: `idprg.predict()` calls `distribution.moments` to fill the `mean_rg, std_rg, skew, exkurt` columns of its output table, and `cli evaluate --set benchmark` uses the same call to compare predicted means against SAXS and HPS1 reference values.

| Function | Inputs | Returns | Parameters | Broadcasting |
|---|---|---|---|---|
| `logpdf` / `pdf` | rg values | density in Rg (nm⁻¹) | `(lnA, lnSm, nu)` vectorized | trailing axis on rg |
| `grid` | `(lnA, lnSm, nu)` | nodes `(…, 4001)`, weights `(…, 4001)` | vectorized | batch dimension |
| `moments` | `(lnA, lnSm, nu)` | mean, σ, skew, excess kurtosis | vectorized | batch dimension |
| `cdf` / `quantiles` | rg / probabilities q | CDF / Rg quantiles | **scalar per call** | none |

Sources: [distribution.py](idprg/distribution.py#L64-L92), [\_\_init\_\_.py](idprg/__init__.py#L21-L34), [cli.py](idprg/cli.py#L74-L83)

## CDF and Quantiles

Both inverses of the distribution are built from one cumulative-trapezoid pass: `c = cumsum(0.5·(w[1:] + w[:-1])·diff(T))`, normalized by `c[-1]`. The CDF then interpolates `np.interp(log(rg), log(r), c/c[-1])` and `quantiles` runs the interpolation the other way — `np.interp(q, c/c[-1], log(r))` followed by `exp` (lines 88–92). Interpolating in *log* Rg in both directions preserves monotonicity and relative accuracy across the two decades of scale the grid covers.

The scalar-parameter restriction is a deliberate scoping choice: these functions serve per-protein consumers, chiefly `cmd predict --density`, which loops over proteins calling `dist.quantiles([1e-3, 1 − 1e-3], …)` to locate the 0.1%–99.9% mass window and then samples `dist.pdf` on 200 points inside it. Batched CDF needs have a separate solution in `metrics.py` (below).

Sources: [distribution.py](idprg/distribution.py#L81-L92), [cli.py](idprg/cli.py#L38-L44)

## The JAX Twin: Differentiable Quadrature

Lines 95–117 reimplement the same math under JAX with one interface change: the functions take `u` instead of `nu`, because training gradients must flow through `nu = 1/3 + (2/3)·sigmoid(u)`. `jax_terms` returns `(A, g, δ, ln Z)` per protein; `jax_logpdf` evaluates a `(proteins, points)` block of `x = ln Rg`; `jax_logpdf_flat` takes a flattened point array with `seg[i]` indexing each point's protein — the layout required for the closed-form fit's `jax.ops.segment_sum` over 30,000 frames per protein inside a `jax.jit`-ed `value_and_grad` objective. Importing the module also flips JAX to float64 (`jax.config.update("jax_enable_x64", True)`), and `__init__.py` imports `distribution` *first* for exactly that side effect.

| Consumer | Entry point | Role |
|---|---|---|
| `network.train` | `jax_logpdf` | training loss: mean −ln p per frame, 1,024 redrawn frames/batch |
| `closed_form.fit` | `jax_logpdf_flat` | jitted ML objective with segment-summed NLL + ridge penalty |
| `metrics.score` | `jax_logpdf` (via `logp`) | evaluation NLL over all 30,000 stored frames |

> [!TIP]
> The two parametrizations are a recurring trip hazard: **numpy functions take `(lnA, lnSm, nu)`, JAX functions take `(lnA, lnSm, u)`**. Mixing them silently shifts ν — always pass values through `nu_of`/`u_of` at the boundary, as `metrics.logp` and `cli.py` do.

Sources: [distribution.py](idprg/distribution.py#L95-L117), [\_\_init\_\_.py](idprg/__init__.py#L11), [network.py](idprg/network.py#L105-L111), [closed_form.py](idprg/closed_form.py#L150-L158)

## Implementation Variants and Consumers

The quadrature exists in four coordinated variants, each tuned to its caller rather than shared as one abstraction:

```mermaid
flowchart TB
    P["parameters: ln A, ln S_m, u / nu"] --> EX["exponents: g, delta"]
    EX --> F["_f potential, exp args capped at 700"]
    F --> LM["_log_mass: -exp(lnA)*f(T) + T + LOG_W"]
    LM --> Z["logsumexp over 4001-node grid"]
    Z --> LP["logpdf / pdf: density in Rg"]
    LM --> GR["grid: nodes + dm/d ln Rg weights"]
    GR --> MO["moments: mean, sigma, skew, exkurt"]
    GR --> CQ["cdf / quantiles: cumulative trapezoid + ln-space interp"]
```

```mermaid
flowchart LR
    D["distribution.py<br/>numpy API + jax twin"]
    D --> A["__init__.py predict<br/>moments"]
    D --> B["cli.py<br/>quantiles + pdf, benchmark moments"]
    D --> C["network.py train<br/>jax_logpdf loss"]
    D --> E["closed_form.py fit<br/>jax_logpdf_flat"]
    D --> G["metrics.py score<br/>jax_logpdf + own 10001-pt grid"]
    D --> H["mdfit.py<br/>scalar numpy trapezoid"]
    D --> I["proteome/rg_groups.py<br/>pdf of representative chains"]
```

| Implementation | File | Grid | Normalization | Differentiable | Used by |
|---|---|---|---|---|---|
| numpy vectorized API | `distribution.py` L19–92 | t = ln s, 4,001 pts, `LOG_W` | logsumexp | no | `predict`, CLI, proteome plots |
| JAX twin | `distribution.py` L95–117 | same `T_J`, u-parametrized | logsumexp | yes | network training, closed-form fit, NLL scoring |
| scalar per-protein | `mdfit.py` L22–29 | same `T`, `np.trapezoid` on shifted exp | shift + log | no (SciPy optimizers) | per-protein ML fits (`data/md_fits.csv`) |
| evaluation grid | `metrics.py` L16 | ln(Rg/MD ⟨Rg⟩), 10,001 pts, centered on MD mean | explicit `mass` | no | moments + exact W₁ per protein |

Two choices deserve notice. `mdfit.py::logpdf` trades the `LOG_W` logsumexp bookkeeping for a direct `np.trapezoid(exp(lg − max), T)` with the same `±700` clipping — an independent implementation for SciPy's L-BFGS-B/Nelder-Mead loop that must not share mutable JAX state. And `metrics.py` builds a *different* grid anchored at each protein's MD mean, dense enough (10,001 points) to support the exact Wasserstein-1 distance: `∫|F_pred − F_emp| dRg` with the empirical CDF from `searchsorted` over the sorted stored frames (lines 42–44).

Sources: [mdfit.py](idprg/mdfit.py#L18-L62), [metrics.py](idprg/metrics.py#L16-L53), [rg_groups.py](proteome/rg_groups.py#L112-L117)

## Accuracy and Numerical Discipline

The design trades generality for a provable budget: the model card states the density integrates to 1 within 2·10⁻¹³ on the 4,001-point grid — float64 precision territory, enabled module-wide by the JAX config side effect. Evaluation does not take this on faith: `metrics.summary` reports `max_mass_dev`, the largest |mass − 1| observed across the scored proteins on its own grid, so any parameter regime where the fixed window [e⁻³, e²]·S_m stopped capturing mass would surface immediately in `results/metrics.json`. Endpoint half-weights in `_W` make the trapezoid rule second-order accurate right to the truncation boundary, where both the wall and tail terms have already collapsed to negligible mass for the parameter ranges the models produce.

| Guarantee | Where verified |
|---|---|
| ∫p dRg = 1 within 2·10⁻¹³ | model card claim + `max_mass_dev` at scoring time |
| No overflow in the potential | `min(·, 700)` guards in both `_f` variants |
| Monotone CDF/quantiles | interpolation in ln Rg in both directions |
| Exact W₁ to stored frames | closed-form integral of |F − G| in `metrics.score` |

Sources: [MODEL.md](MODEL.md#L24-L25), [metrics.py](idprg/metrics.py#L56-L64), [distribution.py](idprg/distribution.py#L19-L22)

## Where to Go Next

The density being integrated here is derived in [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory); the parameters `(lnA, lnSm, u)` that feed it come from [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law), [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training) and [21-Parameter Closed Form](13-21-parameter-closed-form), with the scalar-variant fits covered in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits). How the W₁ and moment errors computed on the evaluation grid are aggregated is detailed in [Evaluation Metrics Reference](17-evaluation-metrics-reference), and end-to-end usage of `moments` through the public API is shown in [Python Prediction API](3-python-prediction-api).
