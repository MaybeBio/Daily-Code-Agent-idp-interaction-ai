

This page documents the **closed-form predictor**: the repository's interpretable alternative to the neural network. It shares the same two-exponent polymer distribution as the network ([Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory)) but replaces the learned nonlinear map with three explicit linear regressions plus a hinge on the contact-energy descriptor — 21 fitted numbers in total, each individually readable in `model/closed_form.json`. We cover the parameterization, the maximum-likelihood fit machinery, the CE-threshold selection protocol, the ablation switches, and the measured performance gap against the 268,808-parameter network.

Sources: [closed_form.py](idprg/closed_form.py#L1-L15), [closed_form.json](model/closed_form.json#L35-L36)

## Architecture: Same Distribution, Linear Parameter Map

The design principle is stated in the module docstring: *"the network's two-exponent distribution with the network replaced by linear regressions on four descriptors and ln N"*. The density evaluation, quadrature, and moment machinery are shared with the network path — only the descriptor→parameter function differs. At inference, `cli._model` dispatches on the model kind: `"network"` calls `network.parameters`, `"closed-form"` loads the JSON and calls `cf.parameters`, and both return the identical `(ln A, ln S_m, u)` triple, so downstream scoring code is model-agnostic.

```mermaid
flowchart LR
    SEQ["amino-acid sequence"] --> DESC["descriptor table<br/>descriptors.table"]
    DESC --> R1["ln S_m regression<br/>9 coefficients"]
    DESC --> R2["u regression<br/>6 coefficients"]
    R2 --> NU["ν = 1/3 + (2/3)·expit(u)"]
    NU --> R3["ln A law<br/>4 coefficients"]
    DESC --> CE["h = max(CE − c(N), 0)<br/>c0, c1"]
    CE --> R1
    CE --> R2
    R1 --> P["(ln A, ln S_m, u)"]
    R3 --> P
    P --> DIST["two-exponent density p(R_g)<br/>distribution.pdf / moments"]
```

```mermaid
flowchart TD
    MF["data/md_fits.csv<br/>per-protein ML fits"] -->|ridge α=1 start| LBFGS["L-BFGS-B, float64<br/>restarted until no improvement"]
    FR["MD frame store<br/>30,000 frames × 3,223 proteins"] -->|packed rows| OBJ["objective:<br/>mean per-protein frame NLL + ridge"]
    LBFGS --> OBJ
    OBJ -->|JAX value_and_grad, jitted| COEF["coef → closed_form.json<br/>19 coefficients + c0, c1"]
    COEF --> EVAL["per_protein.csv + summary.json<br/>scored on evaluation split"]
```

The four descriptors `DESC = ("scd_pos", "scd_neg", "mean_hydro", "h")` are the two SCD branches, mean hydropathy, and the CE excess; their construction is documented in [HPS1 Residue Parameters](8-hps1-residue-parameters), [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations), and [Contact Energy Window Descriptor](10-contact-energy-window-descriptor).

Sources: [closed_form.py](idprg/closed_form.py#L1-L15), [closed_form.py](idprg/closed_form.py#L26-L33), [cli.py](idprg/cli.py#L52-L58), [closed_form.tex](paper/closed_form.tex#L20-L32)

## The Three Regressions and the CE Threshold

With `L = ln N` (the `log_seq_length` column), the parameter map is:

| Regression | Formula | Coefficients | Role |
|---|---|---|---|
| `ln S_m` | `b + β·[s₊, s₋, ⟨λ⟩, h, L, s₋·L, ⟨λ⟩·L, L²]` | 9 | log of the **most probable R_g** (mode of the density) |
| `u` | `b + γ·[s₊, s₊/N, s₋, ⟨λ⟩, h]` | 6 | logit-scale shape, squashed to **ν ∈ (1/3, 1)** by `expit` |
| `ln A` | `a·[1, ν, 1/N, ⟨λ⟩]` | 4 | **width law**, no regression of its own |
| CE threshold | `c(N) = c₀ + c₁·L` | 2 | hinge point; `h = max(CE − c(N), 0)` |

Two structural choices deserve attention. First, the `s₊/N` term in `u` exists because like-charge repulsion raises ν more in short chains than in long ones — the paper rejects alternatives (`s₊N^{−Δ}`, saturation forms) that failed the out-of-fold selection rule. Second, the `s₋·L` and `⟨λ⟩·L` products in `ln S_m` (`PRODUCTS` in code) let the charge-block and hydropathy effects scale with length, while the `L²` term captures the sub-power-law curvature of R_g growth.

> [!TIP]
> The `ln A` regression is **not** a static linear map of descriptors: `parameters()` builds the covariate `ν` at runtime via `dist.nu_of(u)` from the `u` regression output (line 66). The amplitude is therefore *coupled* to the shape parameter — remove the `u` regression's inputs and the amplitude law moves with it. This is why the paper describes `ln A` as "has no regression of its own".

The released coefficients, at full precision in the JSON:

| Regression | Term | Coefficient |
|---|---|---|
| `ln_Sm` | intercept | −1.7395621 |
| | `scd_pos` | +0.1924328 |
| | `scd_neg` | −0.6633592 |
| | `mean_hydro` | −0.0020166 |
| | `h` | −0.0871931 |
| | `log_seq_length` | +0.6727719 |
| | `scd_neg·log_seq_length` | +0.2437140 |
| | `mean_hydro·log_seq_length` | −0.0792066 |
| | `log_seq_length²` | −0.0063239 |
| `u` | intercept | −0.2845987 |
| | `scd_pos` | +0.1288239 |
| | `scd_neg` | +1.7088618 |
| | `mean_hydro` | −0.1345950 |
| | `h` | −0.2340425 |
| | `scd_pos/N` | +23.5874053 |
| `ln_A` | `1` | −0.0973900 |
| | `nu` | +2.3628933 |
| | `1/N` | +11.5193781 |
| | `mean_hydro` | −0.3239792 |
| `ce_threshold` | `c0`, `c1` | −1.4318127, 0.25 |

**Parameter accounting** is exactly what the name advertises: 9 + 6 + 4 = 19 coefficients (`n_coefficients`) plus the two CE-threshold constants = `n_parameters: 21`. The code computes this independently of the count of stored values: `n_par = len(th) + ("h" in desc) * (1 + (c1 != 0))` — the optimizer's vector `th` holds only the regression coefficients, and the `h` descriptor contributes the two threshold constants on top. Constants *inside* the descriptors (the CE window normalizations μ_w, σ_w, etc.) were fixed before this fit and are deliberately not counted.

Sources: [closed_form.py](idprg/closed_form.py#L40-L53), [closed_form.py](idprg/closed_form.py#L56-L68), [closed_form.json](model/closed_form.json#L1-L36), [closed_form.tex](paper/closed_form.tex#L62-L78), [closed_form.tex](paper/closed_form.tex#L124-L137), [closed_form.py](idprg/closed_form.py#L177)

## Maximum-Likelihood Fit

The objective (`fit()` in `closed_form.py`) is the **mean over fit proteins of the per-frame NLL across all 30,000 stored frames**, plus a ridge penalty with λ = 1 on the squared slopes of `ln S_m` and `u` on z-scored regressors:

```python
lp  = dist.jax_logpdf_flat(lr, seg, *form.params(th, Z, law_raw))
nll = -segment_sum(c * lp, seg, n) / segment_sum(c, seg, n)
loss = mean(nll) + lam / n * sum(mask * th²)
```

The `penalty_mask` zeroes the intercepts and — critically — all `ln A` law coefficients; only the `ln_Sm` and `u` slopes are regularized. Frames are consumed via `data.packed(F, a.frame_row)` into flat `(log_rg, counts, segment_ids)` arrays, and the NLL is normalized per protein by frame counts, then averaged — so proteins with equal frame budgets contribute equally regardless of length.

Initialization is a **two-step warm start**: ridge regressions (α = 1) of the *per-protein maximum-likelihood fits* from `data/md_fits.csv` (columns `lnSm`, `u` per the `FREE` mapping) onto the standardized regressors, plus ordinary least squares for the amplitude law using the per-protein free-fit `lnA` against `[ν, 1/N, ⟨λ⟩]`. The `_Form` class stores per-regression column means/standard deviations (`mu`, `sd`) from the fit table, fits in standardized space, and converts back to raw-intercept form via `to_raw()` for the JSON layout.

Optimization is **L-BFGS-B in float64, restarted up to 6 times** until the objective improves by less than 1e-8; the routine raises `RuntimeError` if fewer than 20 iterations run (a silent-failure guard).

> [!TIP]
> Two implementation subtleties in `fit()` are load-bearing. (1) The frame data are passed as *arguments* to the jitted objective, not closed over as constants — the comment warns that XLA would otherwise fold them in and recompile per split. (2) `SCALE = 0.01`: L-BFGS-B's first trial step sends the objective to ~1e298 (overflow in the `exp(−s^{-g})` compressed tail), after which the line search falsely reports convergence at iteration 1. Rescaling the parameter step by 100× sidesteps this; gradients are unscaled by the same factor.

Sources: [closed_form.py](idprg/closed_form.py#L139-L156), [closed_form.py](idprg/closed_form.py#L97-L99), [closed_form.py](idprg/closed_form.py#L111-L136), [closed_form.py](idprg/closed_form.py#L158-L180), [md_fits.csv](data/md_fits.csv#L1-L3), [closed_form.tex](paper/closed_form.tex#L234-L243)

## Choosing the CE Threshold

The threshold constants are not free optimizer outputs: `c₀` is fixed *before* optimization as the median of `CE − c₁·ln N` over the fit set (line 143), and `c₁` is selected from the grid {−0.5, 0, 0.25, 0.5, 0.75, 1} by three-fold cross-validation on the training split. The acceptance rule was fixed in advance: the best `c₁` replaces the constant threshold (c₁ = 0) only if its pooled out-of-fold NLL is lower by more than two standard errors (paired per protein, one sequence cluster = one unit) *and* its NLL on the length and contact-energy extrapolation sets is not higher by more than 10⁻³.

Measured in `results/ce_threshold_cv.csv`:

| c₁ | CV NLL | Δ vs c₁=0 | SE | length NLL | sticky NLL |
|---|---|---|---|---|---|
| −0.5 | 1.153533 | +0.001004 | 0.000123 | — | — |
| 0 | 1.152529 | 0 | 0 | 1.664107 | 1.331173 |
| **0.25** | **1.152210** | **−0.000319** | 0.000067 | 1.662839 | 1.330488 |
| 0.5 | 1.152342 | −0.000187 | 0.000126 | — | — |
| 0.75 | 1.153058 | +0.000529 | 0.000213 | — | — |
| 1.0 | 1.154130 | +0.001601 | 0.000328 | — | — |

`c₁ = 0.25` wins by 0.000319 with SE 6.7×10⁻⁵ (~4.8 SE), and its extrapolation NLLs improve on c₁ = 0 rather than regress — both acceptance conditions hold. The fit then records the decision trail in the JSON's `fit` block: `"proteins": "training split (3,223 proteins), all 30,000 stored frames each"`, `"objective_end": 1.1517443482826863`, and the exact reproduction command `idprg fit-closed-form --split standard`.

Sources: [closed_form.py](idprg/closed_form.py#L139-L146), [closed_form.py](idprg/closed_form.py#L176-L179), [ce_threshold_cv.csv](results/ce_threshold_cv.csv#L1-L8), [closed_form.json](model/closed_form.json#L37-L43), [closed_form.tex](paper/closed_form.tex#L245-L264)

## Ablation Switches

The `fit()` signature exposes exactly three structural degrees of freedom, mirrored by CLI flags on `idprg fit-closed-form`:

| `fit()` kwarg | CLI flag | Effect |
|---|---|---|
| `drop=(...)` | `--drop` | Remove descriptors everywhere they enter (all three regressions + law) |
| `interactions=False` | `--no-interactions` | Drop the `s₋·L`, `⟨λ⟩·L` products in `ln S_m` |
| `law=False` | `--free-lnA` | `ln A` becomes a free linear regression on the descriptors instead of the coupled ν-law |

These are the rows of the closed-form ablation grid in `ablations.py` (`ablations.py#L40-L44`), each refit on the standard split's fit proteins and scored on its validation proteins via `metrics.summary`. Measured results from `results/ablations.csv` (all validation, n = 695):

| Ablation | Params | NLL | ⟨R_g⟩ err % | σ err % | W₁ median % |
|---|---|---|---|---|---|
| reference | 21 | 1.16201 | 2.532 | 5.813 | 1.791 |
| −scd_pos | 18 | 1.23201 | 6.177 | 12.588 | 4.649 |
| −scd_neg | 18 | 1.16437 | 2.674 | 6.325 | 1.864 |
| −mean_hydro | 17 | 1.16728 | 3.102 | 6.079 | 2.269 |
| −h | 17 | 1.19495 | 3.968 | 7.028 | 2.275 |
| no ln N interactions | 19 | 1.16320 | 2.611 | 5.990 | 1.834 |
| constant CE threshold | 20 | 1.16228 | 2.561 | 5.818 | 1.797 |
| free ln A | 23 | 1.16190 | 2.550 | 6.215 | 1.824 |

The reading: `s₊` is the single most load-bearing descriptor (removing it nearly triples the ⟨R_g⟩ error), `h` is what keeps compact/sticky chains calibrated (its removal pushes the compact-chain error from 12.6% to 24.4%), while the length interactions, the length-dependent threshold, and the free-`ln A` alternative are near-neutral on validation. Full methodology of the grid runner belongs to [Ablation Study Grid](19-ablation-study-grid).

Sources: [ablations.py](idprg/ablations.py#L1-L12), [ablations.py](idprg/ablations.py#L40-L44), [ablations.py](idprg/ablations.py#L62-L65), [ablations.csv](results/ablations.csv#L48-L55), [cli.py](idprg/cli.py#L192-L201)

## Measured Performance Against the Network

On the validation split both models are scored identically (`metrics.score` → `metrics.summary`; see [Evaluation Metrics Reference](17-evaluation-metrics-reference)):

| Model (validation, n=695) | Parameters | NLL | ⟨R_g⟩ err % | bias % | σ err % | skew MAE | W₁ median % |
|---|---|---|---|---|---|---|---|
| closed form | 21 | 1.16201 | 2.532 | 0.641 | 5.813 | 0.0983 | 1.791 |
| network, seed 42 | 268,808 | 1.15249 | 1.836 | 0.353 | 4.729 | 0.0933 | 1.471 |

The network retains a modest edge on every metric, but the 21-parameter form stays within ~0.7 percentage points of ⟨R_g⟩ error at a factor of ~12,800 fewer parameters — and it converges in ~239 s on CPU-class hardware versus the network's training budget (`seconds` column, `ablations.csv`). Per-protein rows of every split (`val`, `test`, `cv0`–`cv2`, `length`, `sticky`, `benchmark`) live in `results/closed_form_*.csv`, with columns `id, N, lnA, lnSm, nu, nll, mass, mean, std, skew, md_mean, md_std, md_skew, w1_pct, mean_err_pct, std_err_pct, skew_err, compact` — including a `mass` column verifying the trapezoidal normalization integrates to 1. Extrapolation behavior (length, stickiness) and split ethics are treated in [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation) and [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).

Sources: [ablations.csv](results/ablations.csv#L2-L49), [closed_form_val.csv](results/closed_form_val.csv#L1-L3), [closed_form.tex](paper/closed_form.tex#L267-L293)

## Using the Model

**Prediction** — `idprg predict --closed-form SEQUENCE` (or `--closed-form` with `--fasta`) routes through `cf.load()` + `cf.parameters()` and prints ⟨R_g⟩, σ, skewness, ν and S_m per sequence; `--density` additionally writes a 200-point p(R_g) grid using `dist.quantiles` for the support. The JSON schema has five keys: `ce_threshold` (`c0`, `c1`), `ln_Sm` and `u` (each `{intercept, coef}` on *raw* regressors — standardization is undone by `to_raw` at fit time), `ln_A` (a flat covariate→coefficient dict where the key `nu` denotes the runtime-computed ν), plus the `n_coefficients`/`n_parameters`/`fit` metadata.

**Evaluation and refit** — the command surface:

| Command | Key flags | Output |
|---|---|---|
| `idprg predict --closed-form` | `--fasta`, `--density`, `--out` | parameter/moment CSV |
| `idprg evaluate --model closed-form` | `--set val/test/length/sticky/cv0-2/benchmark`, `--path` (a custom JSON), `--frames` | `closed_form_<set>.csv` + `metrics.json` update |
| `idprg fit-closed-form` | `--split`, `--fold 0-2` (CV fits), `--c1`, `--drop`, `--no-interactions`, `--free-lnA` | `closed_form.json`, `per_protein.csv`, `summary.json` |
| `idprg ablations --only closed-form` | `--jobs` | appends to `results/ablations.csv`, resumable |

Two details matter for reproduction: the `cv0`–`cv2` evaluation sets are scored with `--path` pointing at a fold's fit directory (the fold model fitted on the other two folds), and `ablations.run` re-reads the CSV after every completed row so parallel runners can share one output file. Fold-based evaluation discipline is covered in [Cluster-Based Split Discipline](16-cluster-based-split-discipline); the full command reference is [CLI Command Reference](21-cli-command-reference).

Sources: [cli.py](idprg/cli.py#L34-L58), [cli.py](idprg/cli.py#L68-L91), [cli.py](idprg/cli.py#L109-L120), [cli.py](idprg/cli.py#L15-L16), [cli.py](idprg/cli.py#L163-L178), [ablations.py](idprg/ablations.py#L73-L90), [closed_form.py](idprg/closed_form.py#L36-L37), [closed_form.py](idprg/closed_form.py#L127-L136), [closed_form.tex](paper/closed_form.tex#L418-L433)

## Design History and Domain of Validity

The form was reached by **sequential model reduction from a 24-parameter predecessor**. The earlier variant had `ln N` in `u`, no `s₊/N`, the products `s₊·L` and `h·L` in `ln S_m`, and `s₊` in the amplitude law; it capped ν for short, like-charged chains. Terms were removed one at a time (and `s₊/N` added), each change judged by out-of-fold NLL — a removal may not raise it by more than two standard errors (paired per protein, one sequence cluster as one unit), an addition must lower it by more than two, and neither may regress the length/contact-energy sets by more than 10⁻³. The next candidate removal, of `γ₊`, failed; alternative shapes (`s₊N^{−Δ}`, saturation forms) and `h/N` terms did not pass. The paper is explicit that this choice was made after seeing the earlier form's training residuals and test score, so the reported gain is not a blind estimate.

Validity boundaries (the paper's Section "Domain of validity"): the form is HPS1-specific at 298 K / 150 mM with **no temperature or salt dependence**; it was fitted on chains up to N = 200 yet predicts N = 300–490 with low error (see `closed_form_length.csv`); it **overestimates the size of strongly sticky chains** (CE ≥ 90th percentile of training); and compact chains (⟨R_g⟩_MD < 0.8·R_F(N)) are the least reliable regime, with ⟨R_g⟩ overestimated on average. Experimental agreement is essentially inherited from the force field — its SAXS error is nearly identical to HPS1's own (details in [SAXS Experimental Benchmark](22-saxs-experimental-benchmark)).

Sources: [closed_form.tex](paper/closed_form.tex#L130-L137), [closed_form.tex](paper/closed_form.tex#L365-L392), [closed_form.tex](paper/closed_form.tex#L351-L363)

## Where to Go Next

The closed form is the analytic bookend of a three-model triad. Read it alongside:

- [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) — the shared density p(R_g) and the meaning of (A, S_m, ν);
- [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) — the flexible counterpart whose nonlinear map this form approximates with 9+6+4 coefficients;
- [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training) — the objective the network optimizes; the closed form optimizes the same NLL directly;
- [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits) — how `data/md_fits.csv`, the fit's warm start, is produced;
- [Contact Energy Window Descriptor](10-contact-energy-window-descriptor) — the CE score behind the `h` hinge and the c₁ threshold.

For hands-on use, start at [Quick Start](2-quick-start) and [Python Prediction API](3-python-prediction-api); for the fitting workflow end-to-end, [MD Frame Store and Tables](15-md-frame-store-and-tables) explains the frame inputs consumed by `fit()`.
