

This page documents the `idprg/network.py` module: the Equinox `Net` class that maps nine standardized sequence descriptors to the three parameters of the two-exponent radius-of-gyration distribution. It covers the MLP topology, the fixed-offset anchoring scheme, the six-coefficient **amplitude law**, the parameter budget, zero-initialization semantics, and model persistence. Training procedure details are intentionally brief here — they belong to [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training); the distribution itself is treated in [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) and [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation).

The design principle underlying everything on this page is **law-anchored residual learning**: the network does not freely emit distribution parameters. Instead, each parameter is a deterministic polymer-physics law plus a learned residual, so the model starts life as an exact population-average polymer model and deviates from it only where sequence evidence justifies doing so.

Sources: [network.py](idprg/network.py#L1-L11), [MODEL.md](MODEL.md#L27-L38)

## The Net Module: One Parametric Unit, Three Roles

`Net` is a small `eqx.Module` with exactly three fields, each playing a distinct role in the parameterization:

| Field | Type | Role | Trained? |
|---|---|---|---|
| `mlp` | `eqx.nn.MLP` | Emits the two residuals `o₁(x)`, `o₂(x)` | Yes |
| `law` | `jax.Array` (6,) | Amplitude-law coefficients `c` | Yes |
| `off` | static tuple `(b_S, u₀)` | Fixed offsets from population fits | No — `eqx.field(static=True)` |

The MLP is constructed as `eqx.nn.MLP(n_in, 2, width, depth, activation=jax.nn.gelu)` with the released configuration `width=512, depth=2` — that is, 9 inputs → 512 → 512 → 2 outputs with GELU activations. The constructor immediately zeroes the final layer's weight and bias via `eqx.tree_at`, a detail whose consequences are developed in the initialization section below. The `off` tuple is declared static, which removes `b_S` and `u₀` from the differentiable and serialized-leaf sets entirely: only the MLP and the six law coefficients ever receive gradients.

Sources: [network.py](idprg/network.py#L28-L38), [network.json](model/network.json#L41-L46)

The forward pass composes the MLP residuals with the fixed constants and the raw (unstandardized) covariates `ln N`, `⟨λ⟩`, `s₊` into the three distribution parameters:

```mermaid
flowchart LR
    Z["z: 9 standardized<br/>descriptors"] --> MLP["MLP 9→512→512→2<br/>GELU, last layer zero-init"]
    MLP -->|"o₁"| SM["ln S_m = b_S + ν_F·ln N + o₁"]
    MLP -->|"o₂"| U["u = u₀ + o₂"]
    U --> SIG["ν = 1/3 + (2/3)·σ(u)"]
    RAW["raw: ln N, ⟨λ⟩, s₊"] --> SM
    SM --> OUT["(ln A, ln S_m, u)"]
    U --> OUT
    SIG --> X["X = [1, ν, ν², 1/N, ⟨λ⟩, s₊]"]
    RAW --> X
    LAW["law vector c (6,)<br/>learned"] --> DOT["ln A = X·c"]
    X --> DOT
    DOT --> OUT
    OUT --> DIST["two-exponent distribution<br/>p(s), s = R_g/S_m"]
```

Note the deliberate asymmetry in what the network receives and what the law receives: the MLP sees only **standardized** descriptors `z`, while the amplitude law consumes **raw** `ln N`, `⟨λ⟩`, `s₊` extracted by the `_raw` helper. This keeps the Flory anchor and the law in physically interpretable units, uncorrupted by standardization.

Sources: [network.py](idprg/network.py#L40-L52), [distribution.py](idprg/distribution.py#L1-L11)

## Parameterization Laws: Anchored Outputs

`Net.params` implements the three governing equations documented in the module docstring, each with a different anchoring strategy:

| Parameter | Equation | Anchor | Network's contribution |
|---|---|---|---|
| Mode scale | `ln S_m = b_S + ν_F·ln N + o₁(x)` | Flory scaling in chain length | Additive residual `o₁` |
| Asymmetry logit | `u = u₀ + o₂(x)` | Population mean `u₀` | Additive residual `o₂` |
| Width | `ln A = c·[1, ν, ν², 1/N, ⟨λ⟩, s₊]` | Quadratic law in the other parameters | None — no MLP output enters `ln A` directly |

The sigmoid reparameterization `ν = 1/3 + (2/3)·σ(u)` constrains the asymmetry exponent to the open interval `(1/3, 1)` without any penalty term: `ν = 1/3` is the ideal-chain lower bound (where the wall exponent `g = 3/(3ν−1)` diverges) and `ν → 1` is the rigid-rod limit. The same transform appears in both the numpy inference path (`nu_of` in `distribution.py`) and the JAX training path (`jax_terms`), guaranteeing identical semantics on both sides.

The three fixed constants are not hyperparameters chosen by hand — they are computed from data and then frozen:

| Constant | Released value | Origin |
|---|---|---|
| `ν_F` | 0.57874 | Flory exponent of the least-squares fit `ln⟨R_g⟩ = −1.56603 + ν_F·ln N` over the training proteins (`data.py`) |
| `b_S` | −1.6461683934 | Mean of `ln S_m − ν_F·ln N` over the law-constrained per-protein fits of the fit proteins |
| `u₀` | −0.3621995969 | Mean of `u` over the same law-constrained per-protein fits |

The per-protein fits that set `b_S` and `u₀` come from `data/md_fits.csv`, produced by the per-protein maximum-likelihood pipeline described in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits); the `train` function selects which columns (`lnSm_<split>`, `u_<split>`) to use via its `law_split` argument.

Sources: [network.py](idprg/network.py#L40-L48), [network.py](idprg/network.py#L87-L96), [data.py](idprg/data.py#L23), [distribution.py](idprg/distribution.py#L25-L35), [MODEL.md](MODEL.md#L31-L34)

> [!TIP]
> The most consequential architectural decision is the **quadratic parameter coupling**: `ln A` depends on `ν` and `ν²` rather than on any MLP output. This makes the width a deterministic function of the shape, so the network can only stretch or compress distributions *through* the physically valid `(ν, A)` manifold — it cannot produce, say, a narrow distribution with an extreme tail exponent that the MD ensembles never exhibit. The two MLP outputs effectively control "how big" and "how self-avoiding" the chain is, and the law fills in the rest.

## The Amplitude Law: Six Global Coefficients

The `LAW` tuple defines the covariate basis of the amplitude, and the learned vector `c` assigns a weight to each:

| Covariate | Released coefficient | Interpretation grounded in the model card's "A sets the width" role |
|---|---|---|
| `1` (intercept) | +0.53983 | Baseline log-width |
| `nu` | +2.08148 | Linear width–asymmetry coupling |
| `nu^2` | −1.34505 | Curvature of that coupling |
| `1/N` | +13.53413 | Finite-length broadening, vanishing as chains grow |
| `mean_hydro` (⟨λ⟩) | −0.35912 | Higher mean HPS1 hydropathy → narrower density |
| `scd_pos` (s₊) | +0.14554 | Positive charge-decoration regime slightly broadens the density |

Two structural facts about this law deserve emphasis. First, it is **global**: the same six numbers apply to every protein, which is why the model card attributes exactly 6 of the model's 268,808 parameters to the law. Second, its inputs `⟨λ⟩` and `s₊` are the raw values — not the standardized versions the MLP sees — so the law reads directly in physical units of HPS1 hydropathy and `asinh`-transformed SCD per residue.

Initialization of `c` is itself a least-squares problem: `law_start` joins the per-protein `ln A` values from `md_fits.csv` with the protein table, builds the same `[1, ν, ν², 1/N, ⟨λ⟩, s₊]` design matrix restricted to fit-protein rows, and solves with `np.linalg.lstsq`. Training then refines these six coefficients jointly with the MLP under the frame-level negative log-likelihood.

Sources: [network.py](idprg/network.py#L25), [network.py](idprg/network.py#L47-L48), [network.py](idprg/network.py#L77-L84), [network.json](model/network.json#L20-L29), [MODEL.md](MODEL.md#L35-L38)

## Parameter Budget and Initialization Behavior

The released model contains **268,808** parameters, decomposing exactly as:

| Component | Count | Arithmetic |
|---|---|---|
| Input layer 9→512 | 5,120 | 9·512 + 512 |
| Hidden layer 512→512 | 262,656 | 512·512 + 512 |
| Output layer 512→2 | 1,026 | 512·2 + 2 |
| Amplitude law | 6 | one per covariate |
| **Total** | **268,808** | matches `n_parameters` in `network.json` |

The zero-initialized final layer changes what the model *is* before the first gradient step. With `o = 0`, `params` reduces to the pure anchor laws: `ln S_m = b_S + ν_F·ln N`, `u = u₀`, and `ln A = X·c` with `c` from the least-squares start. The first evaluation of the model is therefore the population-average two-exponent distribution of the training proteins — not noise.

> [!TIP]
> This zero-init is a variance-control device, not merely a cosmetic choice: since training minimizes the mean per-frame negative log-likelihood starting from an already-fit baseline, the optimizer can only *decrease* loss by moving residuals away from zero, and the last epoch checkpoint (`train` keeps no best model) inherits a well-conditioned start. Combined with the static `off` field, the trainable surface is exactly the MLP plus six law coefficients — `b_S` and `u₀` are excluded from `eqx.filter(net, eqx.is_array)` automatically, so no explicit masking is needed to keep them fixed during AdamW updates.

Sources: [network.py](idprg/network.py#L33-L37), [network.py](idprg/network.py#L100-L111), [network.json](model/network.json#L48-L52), [MODEL.md](MODEL.md#L31-L38)

## Persistence: `network.eqx` and `network.json`

Serialization splits the model across two files with complementary responsibilities:

| File | Format | Contents | Written by |
|---|---|---|---|
| `model/network.eqx` | Equinox leaf tree (pickle) | All array leaves: MLP weights/biases, law vector | `save` via `eqx.tree_serialise_leaves` |
| `model/network.json` | JSON spec | Input order, standardization mean/sd, law covariates and coefficients, `b_S`, `u₀`, `ν_F`, topology (width/depth/activation), training metadata, SHA-256 of the `.eqx` file | `save` via `json.dumps` |

The split follows from the static-field design: because `off` is not an array leaf, it cannot round-trip through the `.eqx` tree, so `load` reconstructs it from the JSON spec. `load` builds a template `Net` with the spec's topology (`Net(len(inputs), (b_S, u₀), zeros(6), key, width, depth)`) and then overwrites the array leaves with `eqx.tree_deserialise_leaves` — the template's shapes must already match the stored ones, which the spec guarantees. The recorded SHA-256 in `network.json` is what the reproduction test in [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics) checks against.

The numpy inference path mirrors `params` exactly: `parameters(net, spec, table)` standardizes the descriptor columns with the **saved** `input_mean`/`input_sd` (not recomputed), feeds `net.params`, and returns `(ln A, ln S_m, u)` as numpy arrays for scoring and plotting. This is the function the prediction API and the scoring scripts call.

Sources: [network.py](idprg/network.py#L55-L74), [network.json](model/network.json#L1-L79), [MODEL.md](MODEL.md#L56-L62)

## The Training Entrypoint Lives in the Same Module

`train(proteins, md_fits, fit, F, law_split, inputs, ...)` is co-located with the architecture because it must assemble the model's fixed parts before constructing `Net`: it computes standardization statistics over fit rows, derives `(b_S, u₀)` as means of the law-constrained per-protein fit columns, obtains the law start via `law_start`, and only then instantiates the network. Each optimization step samples 1,024 frames per batch protein from the 30,000-frame store `F` and minimizes `dist.jax_logpdf` — the JAX distribution entry point that takes `u` (pre-sigmoid) directly, matching what `params` returns.

```mermaid
flowchart TB
    PT["data/proteins.csv"] --> TR["network.train"]
    MF["data/md_fits.csv<br/>(law-constrained fits)"] -->|"b_S, u₀ means"| TR
    MF -->|"law_start lstsq"| TR
    F["MD frame store F"] -->|"1,024 redrawn<br/>frames/batch"| STEP
    TR -->|"Net(off, law0)"| STEP["@eqx.filter_jit step<br/>AdamW + clip + cosine"]
    DIST["distribution.jax_logpdf"] --> STEP
    STEP --> OUT1["model/network.eqx"]
    STEP --> OUT2["model/network.json spec"]
```

The optimizer chain — global-norm clipping at 1.0, AdamW at learning rate 10⁻³ with cosine decay to zero and weight decay 10⁻⁴ — and the full training protocol are the subject of [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training); the frame store `F` itself is documented in [MD Frame Store and Tables](15-md-frame-store-and-tables).

Sources: [network.py](idprg/network.py#L87-L126), [distribution.py](idprg/distribution.py#L95-L111)

## Module Interaction Map

The architecture's collaborators form a clean dependency chain, with `network.py` as the consumer of physics and the producer of predictions:

```mermaid
flowchart LR
    DESC["descriptors.py<br/>(9 inputs)"] -->|"columns"| NET["network.Net"]
    DATA["data.py<br/>(NU_F, splits, tables)"] --> NET
    MFIT["md_fits.csv<br/>page 14"] -->|"offsets, law start"| NET
    NET -->|"ln A, ln S_m, u"| DIST["distribution.py<br/>page 6–7"]
    DIST -->|"logpdf / moments / quantiles"| METRICS["metrics.py, page 17"]
    NET -->|"eqx tree + json"| MODEL["model/network.eqx<br/>model/network.json"]
    MODEL --> CF["closed_form.py<br/>page 13 (same distribution,<br/>different head)"]
```

The closed form on [21-Parameter Closed Form](13-21-parameter-closed-form) reuses the identical distribution layer but replaces the MLP+law head with 21 explicit coefficients — a useful comparison point when evaluating whether the network's flexibility is paying for itself on your sequences.

Sources: [network.py](idprg/network.py#L12-L26), [distribution.py](idprg/distribution.py#L1-L11)

## Where to Go Next

For a complete understanding of this page's subject, the recommended reading order through the catalog is: first [Contact Energy Window Descriptor](10-contact-energy-window-descriptor) to understand the richest of the nine inputs, then [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) for the physics the `params` output feeds, then [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training) for the optimization loop sketched above. To call the trained model, see [Python Prediction API](3-python-prediction-api); to see how this architecture was validated against the MD ground truth, see [Evaluation Metrics Reference](17-evaluation-metrics-reference), and for the empirical payoff of the law-anchored design under distribution shift, see [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation).
