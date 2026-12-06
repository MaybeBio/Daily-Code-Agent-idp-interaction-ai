

This page documents the repository's two adversarial evaluation regimes — the **length** and **sticky** splits — which measure how the network and the closed form behave *outside* the support of their fitted data. Unlike the validation/test protocol (which measures interpolation across the whole descriptor space), these splits carve a contiguous regime out of the *training* split itself, retrain each model on what remains, and score on the held-out regime. The machinery spans `idprg/data.py` (split geometry), `idprg/cli.py` (the `--split`/`--set` contract), `idprg/network.py` and `idprg/closed_form.py` (self-consistent refitting), and terminates in `results/*_length.csv`, `results/*_sticky.csv` and the extrapolation numbers of the paper.

Sources: [data.py](idprg/data.py#L3-L9), [summary.tex](paper/summary.tex#L326-L343)

## Why Held-Out Regimes Instead of One Validation Split

The standard split discipline (covered in [Cluster-Based Split Discipline](16-cluster-based-split-discipline)) assigns whole MMseqs2 clusters to train/val/test, so validation and test proteins are novel sequences but drawn from the *same* joint distribution of chain length `N` and contact energy `CE` as the training proteins. A model can score well there while being badly wrong for a 400-residue chain or a hyper-sticky sequence — the two axes a practitioner most often varies in deployment. The design doc is explicit that model choices were made "on two extrapolation splits carved out of it" in addition to cross-validation inside the training split.

The repository therefore defines four splits (`SPLITS = ("standard", "test", "length", "sticky")` in `data.py:19`), where the last two are diagnostic instruments rather than generalization estimates: they answer "what happens past the fitted edge of this axis?", and their scores act as acceptance criteria for design decisions (see the guardrail section below).

Sources: [data.py](idprg/data.py#L19-L20), [summary.tex](paper/summary.tex#L85-L95)

## The Two Splits: Geometry on the Descriptor Axes

Both regimes are constructed inside `data.split()` from training rows only (`table.split == "train"`). The **length split** is a residue-count cliff: fit on `N ≤ 200`, evaluate on `N ≥ 300`, leaving the 200–300 band deliberately unscored as a buffer. The **sticky split** is a percentile cliff on the loop-entropy-weighted contact energy (the descriptor detailed in [Contact Energy Window Descriptor](10-contact-energy-window-descriptor)): fit on `CE ≤ q75`, evaluate on `CE ≥ q90`, where the quantiles are computed from the training split's CE distribution at split time and republished as `data.ce_q75` / `data.ce_q90` paper constants.

| Aspect | `length` | `sticky` |
|---|---|---|
| Extrapolation axis | chain length `N` | contact energy `CE` (stickiness) |
| Fit set | training rows with `N ≤ 200` | training rows with `CE ≤ q75` |
| Evaluation set | training rows with `N ≥ 300` | training rows with `CE ≥ q90` |
| Threshold source | fixed residue counts | quantiles of training-split CE |
| Unused buffer | `200 < N < 300` | `q75 < CE < q90` |
| Contamination guard | fit proteins in an eval cluster are dropped | same rule |
| Scored proteins (released study) | 602 | 323 |
| Compact chains in the scored set | 35 | 82 |

A derived constant quantifies how far the length regime reaches: `data.length.max_ratio` is computed as `P.N.iloc[ev].max() / P.N.iloc[fit].max()` — the scored chains' maximum length relative to the longest fitted chain — which the paper quotes to express the severity of the length extrapolation.

Sources: [data.py](idprg/data.py#L38-L59), [make_numbers.py](paper/make_numbers.py#L213-L219), [results/metrics.json](results/metrics.json#L27-L54)

## The Cluster Decontamination Guard

After the regime cut is applied, one more filter runs for both splits: `fit = fit[~table.cluster.iloc[fit].isin(set(table.cluster.iloc[ev]))]` (`data.py:58`). Any fit protein sharing an MMseqs2 cluster with an evaluation protein is expelled from the fit set. This is the same identity-based hygiene the standard split applies globally, but re-instantiated *locally per regime* — without it, a 350-residue chain and its 180-residue truncation in one cluster would let the fit set "see" the long-chain regime through a near-identical sequence. The data module's docstring states this contract in one line: "For length and sticky, fit proteins that share a sequence cluster with an evaluation protein are dropped."

Sources: [data.py](idprg/data.py#L7-L9), [data.py](idprg/data.py#L58)

## Retrain, Don't Just Re-Score: the Protocol

The defining property of this study is that the extrapolation rows in `results/metrics.json` come from **models retrained on the reduced fit set**, not from the released models re-scored on hard rows. `paper/summary.tex` states it directly: "Each model was retrained, or refitted, on part of the training split and scored on training proteins outside it." The CLI encodes this as a symmetric contract: every fitting command accepts `--split {standard, length, sticky}`, and `evaluate` accepts the matching `--set` names via the `SET_SPLIT` dispatch table, which maps `--set length`/`--set sticky` to their splits and `cv0–cv2` to folds of the standard split.

```mermaid
flowchart TD
    P["data/proteins.csv<br/>train rows + MMseqs2 clusters"] --> S["data.split(table, name)"]
    S --> FIT["fit rows: N<=200 or CE<=q75<br/>cluster-decontaminated"]
    S --> EV["eval rows: N>=300 or CE>=q90"]
    M["data/md_fits.csv<br/>per-protein max-likelihood fits"] --> LAW["idprg fit-md<br/>laws refit for standard/length/sticky"]
    FIT --> T1["idprg train --split length|sticky<br/>b_S, u_0, law start from fit rows only"]
    FIT --> T2["idprg fit-closed-form --split ...<br/>c0 = median(CE - c1*ln N) over fit rows"]
    LAW --> T1
    LAW --> T2
    T1 --> E["idprg evaluate --set length|sticky<br/>metrics.score vs stored MD frames"]
    T2 --> E
    EV --> E
    E --> CSV["results/&lt;model&gt;_&lt;set&gt;.csv<br/>per-protein scores"]
    E --> MJ["results/metrics.json<br/>&lt;model&gt;.&lt;set&gt;.&lt;metric&gt;"]
    CSV --> NUM["paper/make_numbers.py"]
    MJ --> NUM
    MJ --> ABL["results/ablations.csv<br/>val + length + sticky columns"]
```

| CLI surface | `length` | `sticky` | `standard` |
|---|---|---|---|
| `SET_SPLIT` maps `--set` to | `("length", -1)` | `("sticky", -1)` | `("standard", -1)` |
| `train --split` reduces fit to | `N ≤ 200` | `CE ≤ q75` | all training rows |
| `evaluate` scores against | `N ≥ 300` rows | `CE ≥ q90` rows | validation rows |
| Writes CSV | `results/network_length.csv` | `results/network_sticky.csv` | `results/network_val.csv` |

The subtle piece is what makes a reduced-fit retrain *self-consistent*. The network's output head is law-constrained: `ln S_m = b_S + ν_F ln N + o₁(x)` with `u = u₀ + o₂(x)`, where `b_S` and `u₀` are offsets and the amplitude coefficients start from least squares on per-protein fits. `network.train` accepts a `law_split` argument and reads the columns `lnSm_<law_split>` / `u_<law_split>` of `md_fits.csv` — meaning the MD frame store ships *per-split* law-constrained fits — and computes the offsets, the amplitude-law start (`law_start`), and the input standardization statistics from the fit rows of that split only. The companion `fit-md` command materializes those columns: it computes `laws = {s: network.law_start(P, M, P.id.iloc[data.split(P, s)[0]]) for s in ("standard", "length", "sticky")}` and refits each via `mdfit.fit_law`.

> [!TIP]
> The per-split `lnSm_length`/`u_sticky` columns in `md_fits.csv` are easy to mistake for a caching detail. They are what guarantees the retrain is honest: the law-constrained offsets `b_S`, `u₀` and the amplitude-law start are re-derived from the *reduced* fit set, so no statistic of the discarded regime leaks into the extrapolated model.

The closed form has an analogous re-derivation: `cf.fit()` recomputes the CE-threshold constant `c0` as the median of `contact_energy − c1·ln N` over its fit rows, and standardizes all regressors on the same rows before the L-BFGS-B maximum-likelihood fit with its ridge penalty on the slopes.

Sources: [cli.py](idprg/cli.py#L15-L16), [cli.py](idprg/cli.py#L68-L91), [cli.py](idprg/cli.py#L145-L146), [cli.py](idprg/cli.py#L180-L201), [network.py](idprg/network.py#L77-L96), [closed_form.py](idprg/closed_form.py#L139-L147)

## Scoring and Artifacts

Scoring is identical across all sets — `metrics.score()` aligns predicted parameters `(lnA, lnSm, u)` with each protein's 30,000 stored MD frames and computes per-protein NLL, quadrature moments with their relative errors, exact Wasserstein-1 as a percentage of MD ⟨Rg⟩, and the compactness flag (⟨Rg⟩ below 0.8× the Flory baseline). `metrics.summary()` aggregates them, and `cmd_evaluate` writes both the per-protein CSV (`{kind}_{set}.csv`) and a merged entry in `results/metrics.json` under the key convention `<model>.<set>.<metric>` — the exact convention `paper/make_numbers.py` consumes to produce `net.length.*`, `cf.sticky.*`, and so on.

The verified headline numbers of the released study:

| Model | Set | n | NLL | ⟨Rg⟩ err | bias | σ err | skew MAE | W₁ median |
|---|---|---|---|---|---|---|---|---|
| network | validation | 695 | 1.1525 | 1.84% | +0.35% | 4.73% | 0.093 | 1.47% |
| network | test | 691 | 1.1379 | 2.02% | −0.18% | 4.69% | 0.104 | 1.53% |
| network | **length** | 602 | 1.6510 | **2.38%** | −0.07% | 4.85% | 0.075 | 1.69% |
| network | **sticky** | 323 | 1.3195 | **5.56%** | **+1.86%** | **15.64%** | 0.171 | 3.94% |
| closed form | validation | 695 | 1.1620 | 2.53% | +0.64% | 5.81% | 0.098 | 1.79% |
| closed form | **length** | 602 | 1.6628 | **3.26%** | −0.98% | 5.56% | 0.100 | 2.48% |
| closed form | **sticky** | 323 | 1.3305 | **5.83%** | **+2.42%** | **19.25%** | 0.246 | 4.64% |

> [!TIP]
> Resist the temptation to compare NLL across sets: the metric definition notes that NLL per frame "grows with N, so it compares models only on the same proteins." The length split's higher NLL (1.65 vs 1.15) is dominated by chain size, not degradation — compare ⟨Rg⟩ and σ errors across sets, and NLL only within a set between models.

Sources: [metrics.py](idprg/metrics.py#L23-L63), [cli.py](idprg/cli.py#L84-L91), [results/metrics.json](results/metrics.json#L2-L122), [make_numbers.py](paper/make_numbers.py#L252-L256)

## What the Splits Revealed

**Length extrapolation is nearly free.** The network drops from 1.84% (validation) to 2.38% ⟨Rg⟩ error with essentially zero bias (−0.07%) on chains it never saw beyond N = 200 — and the paper benchmarks this against in-distribution validation chains with N > 300, where the error is comparable. The architectural reason is legible in `network.py`: length enters the model *structurally* through `ν_F ln N` with the Flory exponent `ν_F` fixed from training data, and through the `1/N` covariate of the amplitude law; the MLP only contributes bounded corrections `o₁, o₂`. Scaling behavior is partially baked in rather than learned, which is precisely what a length cliff tests.

**Sticky chemistry is the weak regime — even in distribution.** Beyond the q90 cliff both models over-predict ⟨Rg⟩ (network bias +1.86%, closed form +2.42%) and σ error triples relative to validation (15.6% / 19.3% vs ≈5%). Critically, the paper's CE-binned breakdowns of the *ordinary* validation and test sets show the network's σ error is already elevated on in-distribution chains with `CE ≥ q90` — the difficulty is intrinsic to sticky-chain physics as seen through the HPS1 force field, not merely an extrapolation gap. The sticky regime is also compactness-entangled: 82 of its 323 scored chains are compact (⟨Rg⟩ < 0.8× the Flory baseline), versus 37 of 695 in validation, which is why the sticky set's `compact_mean_err_pct` (≈11%) matters when reading its aggregate error.

The per-protein breakdown machinery (`per_protein_breakdown` in `make_numbers.py`) computes these N-binned (`N ≤ 50` … `> 300`) and CE-binned (`≤ q75`, `q75–q90`, `≥ q90`) slices from the same per-protein CSVs, giving the in-distribution complement to the two cliff experiments.

Sources: [results/metrics.json](results/metrics.json#L27-L122), [summary.tex](paper/summary.tex#L336-L343), [summary.tex](paper/summary.tex#L260-L263), [network.py](idprg/network.py#L3-L6), [make_numbers.py](paper/make_numbers.py#L119-L148)

## Extrapolation Splits as Design Guardrails

The splits are not passive diagnostics; they gate concrete design decisions. The clearest example is the CE-threshold slope `c1` of the closed form. The acceptance rule was fixed in advance: the non-constant threshold wins only if (a) its pooled out-of-fold NLL is lower by more than two cluster-paired standard errors, **and** (b) "it does not raise the extrapolation NLLs by more than 10⁻³" on the length and sticky splits. A decision is thus required to be simultaneously justified by in-distribution evidence and non-destructive at both extrapolation edges.

The same pattern extends across the whole ablation grid ([Ablation Study Grid](19-ablation-study-grid)): `make_numbers.py` assembles ablation rows for the sets `val`, `length`, and `sticky`, and the paper's network ablation table carries dedicated *length ⟨Rg⟩* and *sticky ⟨Rg⟩* columns for every configuration — so any dropped input descriptor is judged by its interpolation cost and its extrapolation cost at once. The resulting three-column profile turns the ablation table into a sensitivity map over the descriptor space: whichever input deletion hurts the sticky column most identifies the descriptor carrying stickiness information.

Sources: [summary.tex](paper/summary.tex#L160-L186), [make_numbers.py](paper/make_numbers.py#L297-L315), [summary.tex](paper/summary.tex#L388-L399)

## Reproducing the Extrapolation Study

The full protocol is four commands per model per regime, all requiring the MD frame store (`IDPRG_FRAMES` or `--frames`; see [MD Frame Store and Tables](15-md-frame-store-and-tables) and [CLI Command Reference](21-cli-command-reference)):

| Step | Command | Notes |
|---|---|---|
| 1. Materialize per-split laws | `idprg fit-md --out refit.csv --jobs 4` | refits `lnSm_<split>`, `u_<split>` for standard/length/sticky; `--sample` gives a reproduction check against `data/md_fits.csv` |
| 2. Retrain on the reduced fit set | `idprg train --split length --out runs/length` | defaults: 512×2 MLP, 40 epochs, seed 42; same call with `--split sticky` |
| 3. Refit the closed form | `idprg fit-closed-form --split sticky --out runs/cf_sticky` | `--c1`, `--drop`, `--no-interactions`, `--free-lnA` feed the ablation options |
| 4. Score on the held-out regime | `idprg evaluate --model network --path runs/length --set length` | writes `network_length.csv` + `metrics.json` entry into `--out` (default `results/`) |
| 5. Regenerate paper numbers | `python paper/make_numbers.py` (`--check` to verify freshness) | reads `results/`, `model/`, `data/`; no frames needed |

Step 4 is model-agnostic: `evaluate` scores whatever model `--path` points at against the regime's held-out rows, which is also how you would measure the released model's raw performance on long or sticky chains — but the paper's extrapolation table pairs each set with the model retrained on that set's fit rows, per the protocol above. The determinism guarantees backing steps 1–3 (bit-exact retraining, test-split handling) are covered in [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics), and the metric definitions behind step 4 in [Evaluation Metrics Reference](17-evaluation-metrics-reference).

Sources: [cli.py](idprg/cli.py#L135-L155), [cli.py](idprg/cli.py#L171-L178), [cli.py](idprg/cli.py#L180-L201), [make_numbers.py](paper/make_numbers.py#L1-L23), [summary.tex](paper/summary.tex#L326-L336)

## Where to Go Next

A logical reading path from here: the descriptor that defines the sticky axis is dissected in [Contact Energy Window Descriptor](10-contact-energy-window-descriptor), the frame-level fitting that produces `md_fits.csv` (including its per-split law columns) in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits) and [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training), the closed form whose CE threshold these splits guard in [21-Parameter Closed Form](13-21-parameter-closed-form), and the grid that consumes the splits as three scoring columns in [Ablation Study Grid](19-ablation-study-grid). For the surrounding split machinery and its ethics, continue with [Cluster-Based Split Discipline](16-cluster-based-split-discipline) and [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).
