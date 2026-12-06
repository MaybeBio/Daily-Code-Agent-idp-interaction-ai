

This page documents the per-protein maximum-likelihood fits of the two-exponent distribution to each protein's stored MD frames — the procedure implemented in `idprg/mdfit.py`, persisted in `data/md_fits.csv`, and regenerated with `idprg fit-md`. These fits are the statistical anchor of the entire predictor stack: they define the amplitude law the network learns, fix the network's two constant offsets, and provide the starting point of the closed-form fit. The page explains the likelihood objective, the two fit variants, the optimization protocol, the storage schema, and how downstream models consume the table.

Sources: [mdfit.py](idprg/mdfit.py#L1-L10), [README.md](data/README.md#L68-L80)

## Role in the Pipeline: From Raw Frames to Distributional Targets

Every protein contributes 30,000 stored `R_g` values to the frame store, but both released predictors are *distributions*, not point predictors: they emit `(ln A, ln S_m, u)` for the same two-exponent family. The per-protein fits invert that mapping for the MD data itself — for each protein they find the members of the model family that best explain that protein's frames. This yields a per-protein ground truth in *parameter space*, which is then used in three ways: the amplitude law's initial coefficients, the network's fixed offsets, and the closed form's initialization. The fits cover the 3,918 training and validation proteins only; test proteins are deliberately excluded so that the table can never leak into test-split ethics.

```mermaid
flowchart TB
    FS["MD frame store<br/>30,000 Rg values per protein"] --> C["compress<br/>unique values + counts"]
    C --> FF["fit_free<br/>ln A, ln S_m, u, NLL per frame"]
    FF -->|"start point"| LF["fit_law × 3 splits<br/>ln S_m, u with ln A on the law"]
    FF --> CSV["data/md_fits.csv<br/>3,918 rows"]
    LF --> CSV
    CSV --> LS["law_start: least squares<br/>→ amplitude law start c"]
    CSV --> OFF["means of law-constrained fits<br/>→ fixed offsets b_S, u_0"]
    CSV --> CF["ridge on free fits<br/>→ closed-form start θ_0"]
    LS --> NET["network training"]
    OFF --> NET
    CF --> CFFIT["closed-form maximum-likelihood fit"]
```

Sources: [mdfit.py](idprg/mdfit.py#L1-L10), [README.md](data/README.md#L68-L80), [MODEL.md](MODEL.md#L33-L38)

> [!TIP]
> The amplitude law coefficient vector is *re-derived per split* (`standard`, `length`, `sticky`) via `network.law_start` inside `fit-md`, using exactly the fit-protein ids that `idprg.data.split` would produce during training — so a refit of the table is consistent with any split's training run, not just the released one.

## The Likelihood Objective on Compressed Frames

Both fit variants maximize the same objective: the per-frame negative log-likelihood of the two-exponent density at the protein's frame values. Because stored `R_g` are rounded to 0.001 nm, `compress` first collapses each protein's frames to unique positive values with counts, and the NLL is the count-weighted mean — mathematically identical to averaging over all 30,000 frames but far cheaper to evaluate. The density normalizer is computed by the trapezoid rule on the fixed quadrature grid `t = ln s ∈ [−3, 2]` with 4,001 points, with all exponentials clipped at 700 to prevent overflow in the `s^δ` tail and the `s^−g` wall. The trailing `ln S_m` term is the Jacobian of the `s = R_g / S_m` change of variables, making `logpdf` a proper density in nm⁻¹.

Sources: [mdfit.py](idprg/mdfit.py#L22-L29), [data.py](idprg/data.py#L74-L78), [distribution.py](idprg/distribution.py#L20-L21)

## Two Fit Variants: Free vs Law-Constrained

For each protein, `md_fits.csv` stores one **free** fit and three **law-constrained** fits (one per training split). The free fit leaves all three parameters loose; the law-constrained fit pins `ln A` to the six-term amplitude law `a · [1, ν, ν², 1/N, ⟨λ⟩, s₊]` and adjusts only the mode and asymmetry. A subtle coupling makes the law-constrained problem nonlinear: since `ν = 1/3 + (2/3)·expit(u)` and `u` is being fitted, `ln A` is *recomputed inside every objective evaluation* from the current `u` — the amplitude is a function of the asymmetry, not a constant.

| aspect | free (`fit_free`) | law-constrained (`fit_law`) |
|---|---|---|
| fitted parameters | `ln A`, `ln S_m`, `u` | `ln S_m`, `u` |
| fixed parameter | — | `ln A = a·[1, ν, ν², 1/N, ⟨λ⟩, s₊]` |
| box bounds | `ln A ∈ [−5, 12]`, `u ∈ [−8, 8]` | `u ∈ [−8, 8]` |
| starts | ν = 0.588 with `S_m` at the matched log-normal's mode; ν = 0.5 with `S_m` at the mean of ln `R_g` | the free fit's `(ln S_m, u)` |
| optimizer | L-BFGS-B → Nelder-Mead per start | same, single start |
| returns | `(ln A, ln S_m, u, NLL/frame)` | `(ln S_m, u)` |
| columns in CSV | `lnA`, `lnSm`, `u`, `nll` | `lnSm_<split>`, `u_<split>` |

Sources: [mdfit.py](idprg/mdfit.py#L18-L19), [mdfit.py](idprg/mdfit.py#L50-L62), [mdfit.py](idprg/mdfit.py#L65-L77)

The free-fit starts are constructed analytically from the compressed log-frames: `m` and `s` are the count-weighted mean and standard deviation of ln `R_g`; `lnA₀ = −ln((g+δ)·s²)` comes from the curvature of a log-normal matched to those moments, and the two `u` starts map ν = 0.588 (the Flory exponent of the training proteins) and ν = 0.5 through `u = logit(1.5·(ν − 1/3))`. Two quite different starting asymmetries guard against the multi-modal likelihood of the compound tail-plus-wall shape.

Sources: [mdfit.py](idprg/mdfit.py#L50-L62), [distribution.py](idprg/distribution.py#L25-L35)

## Optimizer Protocol: Gradient Descent, Then Simplex Polish

`_minimize` runs each start through a deterministic two-stage recipe: first L-BFGS-B under the box bounds (fast gradient descent with analytic-bounds handling), then Nelder-Mead restarted *from the L-BFGS-B result* with tight tolerances (`xatol = 1e-8`, `fatol = 1e-12`, `maxiter = maxfev = 6000`). Among all candidates across all starts, the one with the best finite objective is kept; non-finite results (possible when the objective overflows far from the optimum) are silently discarded, with `np.errstate(all="ignore")` suppressing the warnings. This protocol is intentionally over-determined — reproducibility of the committed table depends on it being run identically.

```mermaid
flowchart TB
    subgraph starts["start points"]
        A1["free start 1: nu = 0.588, mode-matched"]
        A2["free start 2: nu = 0.5, mean-matched"]
        B1["law start: free fit's ln S_m, u"]
    end
    A1 --> LB["L-BFGS-B under box bounds"]
    A2 --> LB
    B1 --> LB
    LB --> NM["Nelder-Mead polish<br/>xatol 1e-8, fatol 1e-12, 6000 iters"]
    NM --> K["keep best finite NLL across all starts"]
```

Sources: [mdfit.py](idprg/mdfit.py#L36-L47)

> [!TIP]
> Clip starts to bounds *before* optimization (`_clip`) — a start violating the box would make L-BFGS-B fail immediately. This is why `u = logit(1.5·(0.588 − 1/3)) ≈ −0.17` and `ln A₀` are guaranteed inside `FREE_BOUNDS` for any plausible protein moments.

## The Storage Schema: `data/md_fits.csv`

The committed table holds 3,918 rows — one per training and validation protein, keyed by simulation `id`. Its eleven columns separate the free fit from the three law-constrained fits:

| column | content |
|---|---|
| `id` | simulation id, join key into `proteins.csv` |
| `lnA`, `lnSm`, `u`, `nll` | free fit: all three parameters, plus the NLL per frame |
| `lnSm_standard`, `u_standard` | law-constrained fit with `ln A` fixed to the standard training split's amplitude law |
| `lnSm_length`, `u_length` | law-constrained fit with the length-extrapolation split's law |
| `lnSm_sticky`, `u_sticky` | law-constrained fit with the sticky-extrapolation split's law |

The table is loaded wholesale by `idprg.data.md_fits()`; the split-specific columns are selected by name during network training via the `law_split` argument. Regeneration is a single command: `idprg fit-md --frames ... --out ...`.

Sources: [README.md](data/README.md#L68-L80), [md_fits.csv](data/md_fits.csv#L1-L2), [data.py](idprg/data.py#L30-L31)

## Reproducing the Fits: `idprg fit-md`

The CLI command re-derives the whole table from the frame store and verifies it against the committed copy. It computes each split's amplitude law exactly as training would (`network.law_start` over that split's fit proteins), dispatches one worker task per protein through a `ProcessPoolExecutor` (batched eight tasks per chunk), writes the refit CSV, and prints per-column maximum absolute deviation from `data/md_fits.csv` as the reproduction check. The `--sample` flag restricts work to a random subsample (seed 0) for a cheap spot-check.

| flag | default | purpose |
|---|---|---|
| `--out` | required | path of the refit CSV |
| `--jobs` | 4 | number of worker processes |
| `--sample` | none | refit only this many random proteins (seed 0) — a reproduction check |
| `--frames` | `$IDPRG_FRAMES` | path to the frame store `.npy` |

Sources: [cli.py](idprg/cli.py#L123-L155), [cli.py](idprg/cli.py#L203-L208)

## Downstream: How the Fits Anchor Both Predictors

The fits are not merely descriptive — they *parameterize* both predictors before any model training begins. The network's amplitude law `c` starts from least squares of the free fits' `lnA` on the law covariates over the fit proteins (`law_start`); its two fixed constants are the means of the law-constrained fits (`b_S = mean(lnSm_<split> − ν_F·ln N)`, `u₀ = mean(u_<split>)`). The closed form starts from ridge regressions (α = 1) of the free fits' `lnSm` and `u` on its standardized regressors, plus least squares of the free `lnA` on its four-term law. In each case the per-protein fits supply a statistically informed initialization that global maximum-likelihood fitting then refines.

| consumer | what it takes from `md_fits.csv` | code |
|---|---|---|
| network: amplitude law start `c` | least squares of free `lnA` on `[1, ν, ν², 1/N, ⟨λ⟩, s₊]` | `network.law_start` |
| network: fixed offsets `b_S`, `u₀` | means of `lnSm_<split>` (minus `ν_F·ln N`) and `u_<split>` over fit proteins | `network.train` |
| closed form: start `θ₀` | ridge α = 1 of free `lnSm`, `u`; least squares of free `lnA` on the law | `_Form.start` |

```mermaid
flowchart LR
    M["md_fits.csv<br/>per-protein fits"] --> A["free columns<br/>lnA, lnSm, u"]
    M --> B["law columns<br/>lnSm_split, u_split"]
    A --> A1["law_start → law c<br/>amplitude initialization"]
    A --> A2["ridge + lstsq → θ_0<br/>closed-form initialization"]
    B --> B1["means → b_S, u_0<br/>fixed network offsets"]
    A1 --> N["predictors<br/>trained on frames by NLL"]
    A2 --> N
    B1 --> N
```

Sources: [network.py](idprg/network.py#L77-L84), [network.py](idprg/network.py#L87-L99), [closed_form.py](idprg/closed_form.py#L26-L34), [closed_form.py](idprg/closed_form.py#L111-L125)

## Where to Go Next

The distribution family being fitted is derived in [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory), and the quadrature grid shared with the normalizer is covered in [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation). To see how these fits are consumed during optimization, continue to [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law), [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training), and [21-Parameter Closed Form](13-21-parameter-closed-form). The frame store itself and the full table inventory belong to [MD Frame Store and Tables](15-md-frame-store-and-tables), the exact command syntax to [CLI Command Reference](21-cli-command-reference), and why test proteins are absent from the table to [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).