

The contact energy `CE` is the only sequence descriptor in this repository that is computed from **pairs of residue windows** rather than from individual residues or residue pairs. It condenses the multivalent attraction structure of a chain — where hydrophobic or oppositely charged segments sit, how far apart they are, and how likely the intervening loop is to close — into a single scalar. It is the fifth of the network's nine inputs and, in thresholded form, the excess `h` of the 21-parameter closed form. This page explains the physical derivation, the exact computation pipeline, the calibration of its length-dependent threshold, and its role as the repository's primary "stickiness" axis for error stratification and extrapolation testing.

Sources: [descriptors.py](idprg/descriptors.py#L1-L13), [descriptors.py](idprg/descriptors.py#L31), [MODEL.md](MODEL.md#L48)

## Where the Descriptor Sits in the Model

`contact_energy` is one of nine sequence-derived inputs (`INPUTS`, model order) that feed the network's MLP, and one of four descriptors (plus `ln N`) that drive the closed form's linear regressions. The two predictors consume it differently: the network takes the raw standardized value as an ordinary input, while the closed form uses only the part of CE above a length-dependent threshold. This asymmetry is deliberate — the closed form's designers found that low contact energy carries no usable signal about chain size, so the threshold zeroes out the descriptor's effect for ordinary chains and lets it act only on sticky ones.

Sources: [descriptors.py](idprg/descriptors.py#L30-L32), [closed_form.py](idprg/closed_form.py#L27-L28), [MODEL.md](MODEL.md#L66-L72)

```mermaid
flowchart TB
    S["Per-residue HPS1 charge q and hydropathy λ<br/>(encode, float32)"] --> W["Window means q̄_a, λ̄_a<br/>for widths w ∈ {5, 9, 15, N/8}"]
    W --> E["Pair energy E_ab = w·(e0 + α·q̄_a·q̄_b + β·(λ̄_a+λ̄_b)/2)<br/>virial-coefficient fit, R² = 0.979"]
    E --> K["Gaussian-chain contact weight K_ab<br/>fractional Rg² drop on joining window centres"]
    K --> L["S_w = ln Σ (b−a)^(−3/2) · K_ab · exp(−E_ab/τ)<br/>loop-closure weighted soft maximum, τ = 0.06"]
    L --> Z["Standardize per width: z_w = (S_w − μ_w)/σ_w<br/>μ_w, σ_w frozen from training proteins"]
    Z --> CE["CE = mean of z_w over usable widths"]
    CE --> N1["Network: standardized input #5 of 9"]
    CE --> H["Closed form: h = max(CE − c(N), 0)<br/>c(N) = −1.4318127 + 0.25·ln N"]
```

Sources: [descriptors.py](idprg/descriptors.py#L79-L102), [closed_form.tex](paper/closed_form.tex#L152-L207)

## Stage 1: Windowing the Sequence

For each window width `w ∈ {5, 9, 15, w_N}` with `w_N = max(3, round(N/8))`, the per-residue charge and hydropathy arrays are smoothed with a uniform box filter (`np.convolve` in `"valid"` mode), yielding window means `q̄_a` and `λ̄_a` at every 0-based start position `a = 0, …, N−w`. A width is skipped entirely when `2w > N` — no two non-overlapping windows would fit in the chain. This is why `w = 15` is unused for the 101 training chains with `N < 30`, and why the descriptor returns `CE = 0` when no width qualifies, which only happens below `N = 6`.

Sources: [descriptors.py](idprg/descriptors.py#L87-L93), [closed_form.tex](paper/closed_form.tex#L156-L196)

## Stage 2: Pair Energy from HPS1 Virial Coefficients

The attraction between two windows is not itself simulated. Instead, the HPS1 pair potential's **reduced second virial coefficient** `u_ij = B_ij/B_rep − 1` — the Debye-integral of the 298 K, 150 mM pair potential relative to its purely repulsive part — was fitted, over all 210 residue pairs, by a three-parameter linear form in mean charge product and mean hydropathy:

$$E_{ab} = w\,\big(e_0 + \alpha\,\bar q_a \bar q_b + \beta\,(\bar\lambda_a + \bar\lambda_b)/2\big),\qquad R^2 = 0.979$$

The signs encode the physics: `α > 0` means like-charge windows repel (raising E), `β < 0` means hydropathic windows attract (lowering E), and the fit quality of nearly 0.98 justifies compressing the entire residue-pair potential map into three scalars.

| Constant | Value | Physical role |
|---|---|---|
| `CE_C0` (e₀) | −0.018783755317377603 | baseline contact favourability |
| `CE_ALPHA` (α) | +0.45324834008573206 | charge-repulsion coefficient on `q̄_a·q̄_b` |
| `CE_BETA` (β) | −0.17632799639803304 | hydropathy-attraction coefficient |
| `CE_TAU` (τ) | 0.06 | softness of the contact maximum (Stage 4) |

Sources: [descriptors.py](idprg/descriptors.py#L37-L41), [closed_form.tex](paper/closed_form.tex#L201-L207)

## Stage 3: The Gaussian-Chain Contact Weight

Not every favourable pair matters equally — distant segments only feel each other if the loop between them can close. For each window pair, the centres are expressed as fractions of the chain, `x = (a + w/2)/N` and `y = (b + w/2)/N`, and the weight is the exact fractional drop of a Gaussian chain's mean-square radius of gyration when positions `x` and `y` are joined:

$$K_{ab} = 1 - 6\Big[\frac{\ell^3}{12} + \frac{\tau_\ell^3}{6} + \frac{\ell\,(x^2 + (1-y)^2)}{2} + \frac{\tau_\ell\,\ell^2}{6}\Big],\qquad \ell = y - x,\ \tau_\ell = 1 - \ell$$

The implementation floors `K` at 10⁻¹² before taking logs, so structurally impossible closures (near chain ends, where the bracket expression can exceed 1) contribute negligibly rather than crashing the sum.

Sources: [descriptors.py](idprg/descriptors.py#L95-L99), [closed_form.tex](paper/closed_form.tex#L164-L173)

## Stage 4: Soft Maximum over Entropy-Weighted Contacts

All pair contributions are combined by a single log-sum-exp:

$$S_w = \ln \sum_{b - a \ge w} (b-a)^{-3/2}\,K_{ab}\,\exp(-E_{ab}/\tau)$$

Three terms cooperate here. The pair energy `E_ab` enters in the exponent, so with `τ = 0.06` (inverse temperature scale ≈ 16.7) the sum is dominated by the strongest few contacts — a **soft maximum** with smooth gradients. The factor `(b−a)^(−3/2)` is the Gaussian loop-closure entropy, penalizing long loops. The weight `K_ab` from Stage 3 handles the chain-end geometry. The implementation shifts by `t.max()` before exponentiating, the standard numerically stable log-sum-exp pattern.

> [!TIP]
> Because `exp(−E/τ)` with τ = 0.06 turns the sum into a near-max, the descriptor effectively reads "how good is the single best entropy-feasible hydrophobic contact" — not an average contact density. A sequence with one long sticky block scores almost as high as one with many, which is the intended sensitivity to multivalent phase-separation-prone architectures.

Sources: [descriptors.py](idprg/descriptors.py#L99-L101), [closed_form.tex](paper/closed_form.tex#L173-L175)

## Stage 5: Frozen Standardization and Width Averaging

Each width's `S_w` has a different scale, so every width is standardized with its own constants `z_w = (S_w − μ_w)/σ_w`, where `μ_w` and `σ_w` are the mean and sample standard deviation (`ddof = 1`) of `S_w` over the 3,223 training proteins eligible for that width. These are **hard-coded, frozen constants** — never recomputed at prediction time — making CE a fixed function of the sequence alone. The final descriptor is the mean of `z_w` over the widths used.

| Width w | μ_w | σ_w | Skipped when |
|---|---|---|---|
| 5 | 18.34902013609721 | 5.978780467194333 | 2·5 > N |
| 9 | 26.102342172719517 | 7.617873214997021 | 2·9 > N |
| 15 | 37.972913187600774 | 10.166576667199715 | N < 30 (101 training chains) |
| N/8 = max(3, round(N/8)) | 55.82912431720738 | 31.535882252919006 | 2·w > N |

Note that the adaptive width `w_N` has by far the largest σ (31.5 versus ≈ 6–10 for fixed widths), reflecting both the wider spread of `S` at length-dependent scales and its availability on all but the shortest chains.

Sources: [descriptors.py](idprg/descriptors.py#L42-L46), [descriptors.py](idprg/descriptors.py#L101-L102), [closed_form.tex](paper/closed_form.tex#L182-L196)

## Consumers: Raw Input vs. Thresholded Excess

| Aspect | Network | Closed form |
|---|---|---|
| Consumed quantity | `contact_energy` standardized with training-split mean/sd | `h = max(CE − c(N), 0)` |
| Enters | MLP input vector, position 5 of 9 | `ln S_m` (coefficient −0.0871931) and `u` (coefficient −0.234043) |
| Behaviour at low CE | full dynamic range retained | identically zero below threshold — no effect |
| Coefficients | learned jointly with the MLP | fixed after the maximum-likelihood fit |

Both consumers agree on the physics: negative `h` (or standardized CE) coefficients mean stronger contacts shrink the mode `S_m` and pull `ν` toward compact-chain asymmetry. The closed form's worked example, α-synuclein (`N = 140`), lands below the threshold — `CE < c(140)` — so `h = 0` and the contact channel is silent for this sequence.

Sources: [MODEL.md](MODEL.md#L48), [MODEL.md](MODEL.md#L66-L72), [closed_form.py](idprg/closed_form.py#L46-L54), [closed_form.tex](paper/closed_form.tex#L209-L219)

## The CE Threshold: Calibration Protocol

The threshold `c(N) = c₀ + c₁ ln N` was not hand-picked. Its slope was selected from the grid `c₁ ∈ {−0.5, 0, 0.25, 0.5, 0.75, 1}` by **pooled out-of-fold NLL of three-fold cross-validation**, under a rule fixed before the comparison: the winner must beat the constant-threshold baseline `c₁ = 0` by more than two standard errors (paired per protein, with all proteins of one sequence cluster counted as one unit) and must not lose more than 10⁻³ NLL on the length and contact-energy extrapolation sets. `c₁ = 0.25` won; `c₀` is then simply the median of `CE − c₁ ln N` over the 3,223 fit proteins, computed at fit time (`closed_form.py` sets `c0` before optimization begins). The resulting threshold rises with chain length — following roughly 40% of CE's own growth with `ln N` — so a CE value that is "sticky" for a 140-residue chain may be unremarkable for a 490-residue one.

> [!TIP]
> The cluster-level pairing rule in the CV comparison (one sequence cluster = one unit for the standard error) is the same discipline that governs the train/test split. It prevents near-identical cluster mates from inflating the significance of the threshold choice — the reason the comparison table in `ce_threshold_cv.csv` sums per-cluster NLL differences before computing the SE.

Sources: [closed_form.tex](paper/closed_form.tex#L245-L264), [closed_form.py](idprg/closed_form.py#L106-L118), [ce_table.py](experiments/u_terms/ce_table.py#L1-L31)

## CE as Error Stratifier and Extrapolation Axis

Validation errors stratified by CE quantile show CE is the model's second weak axis after chain compactness. On the 695 validation proteins:

| CE band (training quantiles) | ≤ q75 = 0.333 (509) | q75–q90 (91) | ≥ q90 = 1.035 (95) |
|---|---|---|---|
| network (⟨R_g⟩ err / σ err) | 1.40% / 3.5% | 2.20% / 4.0% | 3.82% / 11.7% |
| closed form | 1.79% / 3.7% | 2.56% / 4.8% | 6.47% / 18.0% |

The same quantiles define the **sticky extrapolation protocol**: refit everything on proteins with `CE ≤ 0.333` and score on `CE ≥ 1.035`. Both predictors then overestimate chain size — network mean error 5.56% with bias +1.86%, closed form 5.83% with bias +2.42% — and the closed form's documentation states explicitly that beyond its fitted CE range it should be expected to overestimate `⟨R_g⟩`. The test split confirms the pattern independently (network 5.14%/12.5% σ error in the ≥ q90 band). This makes CE the axis to check first when a prediction looks too extended.

Sources: [MODEL.md](MODEL.md#L120-L127), [MODEL.md](MODEL.md#L160-L195), [closed_form.tex](paper/closed_form.tex#L283-L293), [closed_form.tex](paper/closed_form.tex#L383-L386)

## Reproducibility Guarantees

Three test-level guarantees pin this descriptor. `test_descriptors_reproduce_the_protein_table` recomputes every descriptor, CE included, for 300 randomly sampled proteins and requires agreement with the stored table to within 10⁻¹² — proving the released model's inputs are exactly the function documented here. The descriptor module rounds all outputs through `float32`, matching how the models were trained. Finally, `test_closed_form_tex_coefficients` verifies every coefficient typed in the paper — `c₀ = −1.43181` included — matches `model/closed_form.json` to six significant figures, so the published formula and the shipped model cannot drift apart silently.

Sources: [test_reproduce.py](tests/test_reproduce.py#L25-L29), [descriptors.py](idprg/descriptors.py#L84-L93), [test_reproduce.py](tests/test_reproduce.py#L92-L99)

## Summary of Design Decisions

The descriptor's architecture follows one principle throughout: **every constant is frozen before any model is fitted, so CE is a pure function of the sequence**. The virial fit (3 constants), the temperature scale τ, the four `(μ_w, σ_w)` pairs, and the threshold `(c₀, c₁)` were all fixed from training data and never adapted. This is what makes it legitimate to use CE both as a model input and as a *split axis* — selecting extrapolation sets by CE quantile cannot leak information into the descriptor itself, in the same spirit as the repository's cluster-based split discipline.

Sources: [descriptors.py](idprg/descriptors.py#L37-L46), [closed_form.tex](paper/closed_form.tex#L194-L196), [MODEL.md](MODEL.md#L81-L83)

## Where to Go Next

- For the other sequence descriptors CE is computed alongside: [HPS1 Residue Parameters](8-hps1-residue-parameters) (the `q`, `λ` tables feeding `encode`) and [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations) (SCD branches and SHD).
- For how the standardized input vector is consumed: [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law), and for the thresholded `h` regressions: [21-Parameter Closed Form](13-21-parameter-closed-form).
- For the sticky extrapolation protocol summarized above: [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation); for the metric definitions behind the stratification tables: [Evaluation Metrics Reference](17-evaluation-metrics-reference).