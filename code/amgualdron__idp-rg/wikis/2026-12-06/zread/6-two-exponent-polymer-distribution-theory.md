

This page documents the mathematical object at the heart of `idprg`: the **two-exponent probability density of the radius of gyration** $R_g$ that every predictor in the repository emits. It covers the physical origin of the law (Victor & Lhuillier, *J. Chem. Phys.* 92, 1362, 1990, in $d=3$), the exact parameterization used in code, the dual numpy/JAX implementations, the quadrature machinery that makes the density evaluable, and how the density is fitted to molecular-dynamics frames. Deep dives into quadrature engineering, the residue parameters feeding the predictors, or the training procedures belong to their own pages and are only bridged here.

Sources: [distribution.py](idprg/distribution.py#L1-L11), [MODEL.md](MODEL.md#L3-L10)

## The Output Density and Its Polymer-Lineage

Every model output is the equilibrium density of $R_g$ for a single intrinsically disordered chain, expressed in the **reduced variable** $s = R_g / S_m$:

```text
p(Rg) = 1 / (Z(A, ν) · S_m) · exp( −A [ s^δ/δ + s^−g/g ] )

δ = 1/(1 − ν)        g = 3/(3ν − 1)        ν = 1/3 + (2/3)·expit(u)
```

Here $Z(A,\nu)$ is the normalizer over $s \in (0, \infty)$ and $\mathrm{expit}(u) = 1/(1+e^{-u})$. The **three working parameters** are $\ln A$, $\ln S_m$ and $u$ — never $A$, $S_m$, $\nu$ directly — a choice that keeps all quantities positive-by-construction and the optimization landscape unconstrained.

Sources: [formulas.tex](paper/formulas.tex#L30-L36), [MODEL.md](MODEL.md#L14-L18)

The name *two-exponent* refers to the two power-law arms that bracket the mode. On the compressed side ($s < 1$) the density falls as the **excluded-volume wall** $s^{-g}$, the signature of the short-distance repulsion that prevents bead overlap; on the stretched side ($s > 1$) it decays as the **stretched-chain tail** $\exp(-s^{\delta}/\delta)$, the entropic cost of pulling a chain beyond its preferred size. The exponent $\nu \in (1/3, 1)$ — the familiar Flory scaling exponent — simultaneously controls both arms through $\delta$ and $g$, and therefore the entire **asymmetry** of the ensemble: one parameter spans ideal-chain, swollen and collapsed regimes.

```mermaid
flowchart LR
    NU["ν ∈ (1/3, 1)<br/>asymmetry"] -->|"g = 3/(3ν−1)"| WALL
    NU -->|"δ = 1/(1−ν)"| TAIL
    A["A > 0<br/>width"] --> WALL
    A --> TAIL
    subgraph shape["p(s) ∝ exp(−A[s^δ/δ + s^−g/g])"]
        WALL["s^−g / g<br/>excluded-volume wall<br/>compressed side, s < 1"] --- MODE["unique mode<br/>at s = 1<br/>(Rg = S_m)"] --- TAIL["exp(−s^δ/δ)<br/>stretched-chain tail<br/>stretched side, s > 1"]
    end
```

Sources: [distribution.py](idprg/distribution.py#L5-L7), [MODEL.md](MODEL.md#L18-L21)

The claim that $S_m$ is exactly the **mode** is provable from the formula rather than asserted: setting the $s$-derivative of $\ln p$ to zero gives $\partial_s \ln p = -A(s^{\delta-1} - s^{-g-1}) = 0$, which holds precisely at $s = 1$ since $\delta > 1$ and $g > 0$ guarantee each term dominates on its own side. This is verified numerically by the reproduction test, which asserts the density's argmax sits within $10^{-3}$ of $\exp(\ln S_m)$.

Sources: [formulas.tex](paper/formulas.tex#L37-L42), [test_reproduce.py](tests/test_reproduce.py#L64-L73)

## Parameter Coordinates: Mode, Width, and Unconstrained Exponent

The code never optimizes $\nu$ directly. Instead, the unconstrained scalar $u$ is mapped through a rescaled expit:

```python
nu_of(u) = 1/3 + (2/3) * expit(u)        # distribution.py
u_of(nu) = logit(1.5 * (nu - 1/3))       # exact inverse, for the numpy side
```

The map compresses the physically admissible open interval $(1/3, 1)$ onto all of $\mathbb{R}$. This is not cosmetic: $\delta = 1/(1-\nu)$ diverges as $\nu \to 1^-$ and $g = 3/(3\nu-1)$ diverges as $\nu \to 1/3^+$, so any optimizer wandering outside the interval would produce a non-integrable or degenerate density. By fitting $u$, both **regressors (network, closed form) and per-protein likelihood optimizations operate on an unbounded coordinate** while the density family remains guaranteed well-formed — no box constraints, penalties or rejections are needed for $\nu$.

> [!TIP]
> The expit parameterization is why you will never see a ν-clamp anywhere in the training code. The inverse `u_of(nu)` exists only for the numpy-side API and tests; everything gradient-based consumes `u` and lets autodiff flow through `sigmoid`.

Sources: [distribution.py](idprg/distribution.py#L25-L30), [formulas.tex](paper/formulas.tex#L33-L36)

| Parameter | Code coordinate | Constraint | Role in the density | Physical reading |
|---|---|---|---|---|
| Mode | $\ln S_m$ | free | Horizontal location; density peaks exactly at $R_g = S_m$ | Most probable chain size (nm) |
| Width | $\ln A$ | free, $A > 0$ | Global curvature of both exponent arms | Ensemble spread — larger $A$, narrower distribution |
| Asymmetry | $u$ | free, unbounded | $\nu \in (1/3,1)$ via expit; fixes $\delta$ and $g$ | Balance of collapsed wall vs stretched tail |

Sources: [distribution.py](idprg/distribution.py#L1-L11), [MODEL.md](MODEL.md#L18-L21)

The parameter pipeline is identical on both backends: $u$ produces $\nu$, $\nu$ produces the exponent pair $(g, \delta)$, and the triple $(\ln A, \ln S_m, u)$ fully determines the normalized density, its moments, CDF and quantiles.

```mermaid
flowchart TD
    u["u (unconstrained, fitted)"] -->|"expit"| nu["ν = 1/3 + (2/3)·expit(u) ∈ (1/3, 1)"]
    nu --> ex["exponents(nu)"]
    ex --> g["g = 3/(3ν−1)<br/>wall exponent"]
    ex --> dl["δ = 1/(1−ν)<br/>tail exponent"]
    lnSm["ln S_m"] --> var["s = Rg / S_m"]
    lnA["ln A"] --> p["normalized p(Rg)<br/>moments, CDF, quantiles"]
    g --> p
    dl --> p
    var --> p
```

Sources: [distribution.py](idprg/distribution.py#L33-L35), [distribution.py](idprg/distribution.py#L99-L105)

## Exponent Geometry: What ν Controls

Because $g$ and $\delta$ are reciprocal functions of $\nu$, the single asymmetry parameter sweeps through all classic polymer scaling regimes. The repository anchors its defaults at $\nu = 0.588$ — the value used to seed per-protein fits and to initialize $A$ from curvature — and the paper records the resulting pair $(g, \delta) = (3.93, 2.43)$. The network's mode law separately carries $\nu_F = 0.57874$, the Flory exponent fitted to the training proteins' mean $R_g$; note that $\nu_F$ lives in the *predictor's* mode scaling $S_m \propto N^{\nu_F}$, not in the distribution family itself (see [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law)).

Sources: [formulas.tex](paper/formulas.tex#L39-L41), [mdfit.py](idprg/mdfit.py#L1-L10), [MODEL.md](MODEL.md#L31-L34)

| Regime | ν | δ = 1/(1−ν) | g = 3/(3ν−1) | Shape signature |
|---|---|---|---|---|
| Ideal-chain-like (θ limit) | 0.500 | 2.00 | 6.00 | Symmetric-ish, heavy wall |
| Seed/anchor value | 0.588 | 2.43 | 3.93 | Typical IDP ensemble asymmetry |
| Strong excluded volume | 2/3 | 3.00 | 3.00 | Swollen chain, longer stretched tail |
| Collapse limit | ν → 1/3⁺ | → ~1.5 | → ∞ | Wall becomes a hard core |
| Stretching limit | ν → 1⁻ | → ∞ | → 1.5 | Tail steepens toward a sharp cutoff |

The table's boundary rows explain the open interval: at the extremes one arm degenerates (either $g \to \infty$ makes the wall an impenetrable barrier, or $\delta \to \infty$ collapses the tail onto the mode), which is exactly the pathology the expit map rules out by construction.

Sources: [distribution.py](idprg/distribution.py#L33-L35), [formulas.tex](paper/formulas.tex#L37-L42)

## One Law, Two Backends: The numpy and JAX APIs

`distribution.py` exposes the same mathematics twice, differing only in the asymmetry coordinate and the consumer. The **numpy functions** take $(\ln A, \ln S_m, \nu)$, broadcast over proteins, and serve direct evaluation: the public `predict` API, CDF/quantile lookups and the test suite. The **JAX functions** take $(\ln A, \ln S_m, u)$ — because every gradient-based consumer (network training, closed-form fit, scoring) differentiates through the expit map — and are internally shaped as `(proteins, grid_points)` matrices. Importing `idprg` immediately enables float64 in JAX, a hard requirement since the quadrature and likelihood sums are precision-sensitive.

Sources: [distribution.py](idprg/distribution.py#L9-L10), [distribution.py](idprg/distribution.py#L15-L17), [distribution.py](idprg/distribution.py#L95-L96)

| Concern | numpy API | JAX API |
|---|---|---|
| Asymmetry input | $\nu$ (post-expit) | $u$ (pre-expit, differentiable) |
| Entry points | `logpdf`, `pdf`, `grid`, `moments`, `cdf`, `quantiles` | `jax_terms`, `jax_logpdf`, `jax_logpdf_flat` |
| Normalization | `scipy.special.logsumexp` over the log-mass grid | `jax.scipy.special.logsumexp` |
| Broadcasting | Parameters broadcast against a trailing axis | Explicit `(proteins, points)` or flat + segment layout |
| Primary consumers | `idprg.predict`, `cdf`/`quantiles`, `tests/` | `network.train`, `closed_form.fit`, `metrics.score` |

Sources: [distribution.py](idprg/distribution.py#L25-L92), [distribution.py](idprg/distribution.py#L99-L117)

The flat variant exists for a specific data-layout reason: `closed_form.fit` evaluates the likelihood on **all 30,000 stored frames of every training protein at once** as a single flat array, where `seg[i]` tags each frame value with its protein; JAX's `segment_sum` then reduces per-protein mean NLLs without Python loops. The module-interaction picture below shows how every consumer funnel through the same `(lnA, lnSm, u)` triple — the distribution is the single point where physics, statistics and sequence descriptors meet.

```mermaid
flowchart LR
    DESC["descriptors"] --> NET["network.Net.params"]
    DESC --> CF["closed_form.parameters"]
    NET --> P3["(lnA, lnSm, u)"]
    CF --> P3
    P3 --> JAX["jax_logpdf / jax_logpdf_flat"]
    P3 --> NUOF["nu_of(u) → ν"]
    NUOF --> NP["logpdf · moments<br/>cdf · quantiles"]
    JAX --> TRAIN["network.train<br/>frame NLL loss"]
    JAX --> FIT["closed_form.fit<br/>+ ridge"]
    JAX --> SC["metrics.score<br/>NLL · W1"]
    NP --> PRED["idprg.predict<br/>mean, σ, skew, exkurt"]
```

Sources: [distribution.py](idprg/distribution.py#L114-L117), [closed_form.py](idprg/closed_form.py#L1-L14), [\_\_init\_\_.py](idprg/__init__.py#L21-L34)

## Numerical Realization on the Logarithmic Grid

Nothing in the two-exponent family has a closed-form normalizer, so `distribution.py` builds everything on a fixed **log-scale quadrature**: the variable $t = \ln s$ on a uniform grid $[-3, 2]$ with 4,001 points and trapezoid weights. The moment integral takes a particularly clean form on this grid — the $k$-th moment of $R_g$ is $S_m^k$ times a ratio of trapezoidal sums with integrands $e^{(k+1)t}\exp[-A(e^{\delta t}/\delta + e^{-gt}/g)]$, as written in the paper's Section 1.

Sources: [distribution.py](idprg/distribution.py#L19-L22), [formulas.tex](paper/formulas.tex#L44-L49)

> [!TIP]
> In `_log_mass`, the `+ T` term alongside the trapezoid log-weights is the change-of-variables Jacobian (mass per $t$-cell carries a factor $e^t = s$, since $\mathrm{d}s = s\,\mathrm{d}t$). This is why `logsumexp(_log_mass) + lnSm` yields the normalizer of the density **in Rg** — forgetting this factor would silently normalize in log-space instead.

Exponentials are capped at argument 700 — enough headroom to avoid overflow while keeping extreme arms finite — and the normalizer is assembled in log-space via `logsumexp`, so the density is evaluable for any admissible $(A, \nu)$ without special cases. Accuracy is quantified rather than assumed: the model card states every predicted density integrates to 1 within $2\times10^{-13}$ on its native grid, the reproduction test re-verifies integration, moment consistency, and the CDF/quantile round trip at tolerance $10^{-6}$, and scoring independently measures the mass deficit on a 10,001-point grid. The full engineering treatment of this grid — error control, moment extraction, CDF interpolation — is the subject of the next page, [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation).

Sources: [distribution.py](idprg/distribution.py#L38-L46), [MODEL.md](MODEL.md#L23-L24), [test_reproduce.py](tests/test_reproduce.py#L64-L73), [formulas.tex](paper/formulas.tex#L50-L52)

## Fitting the Law to Data: Frame-Level Maximum Likelihood

The density family earns its parameters from data through **maximum likelihood on stored MD frames**: since $p(R_g)$ is fully differentiable in its parameters, the negative log-likelihood $-\ln p(R_g^{\text{frame}})$ of simulation frames is the sole training signal everywhere in the repository — network loss, closed-form objective, and per-protein fits alike. Two fit flavors anchor the theory to the 4,609-protein HPS1 dataset: *free* fits estimate $(\ln A, \ln S_m, u)$ per protein from scratch, while *law-constrained* fits fix $\ln A$ to the amplitude law $\mathbf{a}\cdot[1, \nu, \nu^2, 1/N, \langle\lambda\rangle, s_+]$ and fit only $(\ln S_m, u)$. The likelihood is computed over **compressed frames** — unique frame values with multiplicity weights — making the per-protein objective an exactly weighted mean over the stored ensemble.

Sources: [mdfit.py](idprg/mdfit.py#L1-L10), [mdfit.py](idprg/mdfit.py#L23-L30), [mdfit.py](idprg/mdfit.py#L51-L63), [MODEL.md](MODEL.md#L37-L43)

Initialization exploits the distribution's geometry rather than generic heuristics: a log-normal is matched to the moments of $\ln R_g$, its mode seeds $S_m$, its curvature there seeds $A$ via $\ln A_0 = -\ln((g+\delta)\, s^2)$, and $\nu$ starts at 0.588 or 0.5. Optimizers then operate under modest boxes ($\ln A \in [-5, 12]$, $u \in [-8, 8]$) — a numerical safety net, since the expit map already makes $\nu$ intrinsically safe. The resulting table `data/md_fits.csv` is the theory's empirical fingerprint: it stores the free-fit parameters per protein, the NLL achieved, and law-constrained refits for each extrapolation split; from it are derived the network's fixed offsets $b_S, u_0$, the amplitude-law least-squares start, and the closed form's ridge start. The fitting procedure itself is documented in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits); the training pipelines built on these anchors are covered in [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training) and [21-Parameter Closed Form](13-21-parameter-closed-form).

```mermaid
flowchart TD
    FR["HPS1 MD frames<br/>30,000 per protein"] --> FF["mdfit.fit_free<br/>(lnA, lnSm, u) all free"]
    FR --> FL["mdfit.fit_law<br/>lnA on the amplitude law"]
    FF --> CSV["data/md_fits.csv<br/>lnA · lnSm · u · nll · per-split refits"]
    FL --> CSV
    CSV --> OFF["fixed offsets b_S, u_0"]
    CSV --> START["law / ridge starts"]
    OFF --> PRED["network & closed form<br/>emit (lnA, lnSm, u) per sequence"]
    START --> PRED
    PRED --> LOSS["jax_logpdf(frame) → NLL loss"]
```

Sources: [mdfit.py](idprg/mdfit.py#L51-L63), [mdfit.py](idprg/mdfit.py#L66-L77), [md_fits.csv](data/md_fits.csv#L1-L2), [network.py](idprg/network.py#L104-L107)

## How the Density Is Consumed Across the Codebase

The public API reduces a whole sequence to one $(\ln A, \ln S_m, u)$ triple and then reads the distribution's moments out: `idprg.predict` returns `mean_rg`, `std_rg`, `skew`, `exkurt` alongside the identifying parameters `nu`, `S_m`, `lnA` — and exposes the raw density itself as `distribution.pdf(rg, lnA, lnS_m, nu)` for users who want the full ensemble. Usage details live in [Python Prediction API](3-python-prediction-api).

Sources: [\_\_init\_\_.py](idprg/__init__.py#L1-L8), [\_\_init\_\_.py](idprg/__init\_\_.py#L21-L34)

Evaluation consumes the same three functions of the same triple, but always *against* the MD ensemble: NLL is the per-frame mean of $-\ln p$ over all 30,000 stored frames (density in nm⁻¹, hence comparable only within a fixed protein set); the moments used for the ⟨$R_g$⟩/σ/skew errors are re-integrated on an independent 10,001-point grid centered on the MD mean; and the Wasserstein-1 distance is computed exactly as the area between the predicted CDF and the empirical CDF of the frames, reported in percent of MD ⟨$R_g$⟩. A compactness flag compares each protein against the Flory baseline $0.8 \times e^{-1.56603} N^{0.57874}$. The full metric definitions are in [Evaluation Metrics Reference](17-evaluation-metrics-reference); how honestly these numbers were obtained is the subject of [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).

Sources: [metrics.py](idprg/metrics.py#L1-L8), [metrics.py](idprg/metrics.py#L23-L47), [MODEL.md](MODEL.md#L95-L104)

Finally, the theory is guarded by tests that re-derive its defining properties from scratch: the density integrates to 1, quadrature moments match direct integration, `cdf(quantiles(q))` returns $q$, and — the identity that gives the model its interpretable centerpiece — the argmax of the density equals $e^{\ln S_m}$. Released validation and benchmark parameters are reproduced against stored CSVs to $10^{-10}$, tying the shipped artifacts (`model/network.eqx`, `model/closed_form.json`) bit-for-bit to the theory on this page.

Sources: [test_reproduce.py](tests/test_reproduce.py#L39-L52), [test_reproduce.py](tests/test_reproduce.py#L64-L73)

## Where to Go Next

The natural continuation follows the data flow through the catalog. Continue with [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation) for the numerical machinery behind $Z$, moments, CDF and quantiles; then [HPS1 Residue Parameters](8-hps1-residue-parameters) through [Contact Energy Window Descriptor](10-contact-energy-window-descriptor) for the sequence side that produces $(\ln A, \ln S_m, u)$; the two regressors sit in [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) and [21-Parameter Closed Form](13-21-parameter-closed-form), and their data anchor in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits). For the broader system view first, see [Architecture Overview](5-architecture-overview).