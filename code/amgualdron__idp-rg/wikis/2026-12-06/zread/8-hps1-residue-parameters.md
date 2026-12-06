

Every sequence-driven prediction in this repository reduces to two numbers per amino acid: a charge **q** (in units of e) and a hydropathy **λ** (dimensionless, 0–1). Both come from the HPS1 coarse-grained protein model of Dignon et al. (PLoS Comput. Biol. 14, e1005941, 2018) and are defined once, in a single 20-entry table in [idprg/descriptors.py](idprg/descriptors.py). This page documents that table, its ingestion contract (`encode`), the single-precision convention that makes outputs bit-reproducible, and the map from these two per-residue arrays to every descriptor the predictors consume. The descriptor mathematics themselves (SCD/SHD decompositions, contact-energy windows) are covered in depth by sibling pages and only summarized here.

Sources: [descriptors.py](idprg/descriptors.py#L1-L15), [formulas.tex](paper/formulas.tex#L55-L57)

## The parameter table: two values, twenty residues

The `RESIDUES` dictionary is the sole source of residue physics in the codebase — no other module redefines q or λ. Its structure is deliberately minimal: each amino acid maps to a `(q, λ)` tuple, which is then split into two precomputed float32 lookup arrays, `_Q` and `_LAM` (line 27–28), indexed by a one-letter-code → integer map. Three design facts are worth internalizing from the table itself. First, only five residues carry charge — R and K at +1, D and E at −1, and **histidine at +0.5**, a fractional charge that distinguishes HPS1 from scales that treat H as fully neutral or fully protonated. Second, λ spans the full [0, 1] interval with R anchoring zero and both F and P pinned at 1.000 — proline being the maximum is unusual among hydropathy scales. Third, the sticky threshold `STICKY = 0.85` (line 35) carves out exactly seven residues — I, L, F, P, W, Y, V — while M (λ = 0.838) misses the cut by 0.012.

| Residue | q (e) | λ | Charge class | Sticky (λ ≥ 0.85) |
|---------|-------|-------|--------------|-------------------|
| A | 0 | 0.730 | neutral | no |
| R | +1 | 0.000 | positive | no |
| N | 0 | 0.432 | neutral | no |
| D | −1 | 0.378 | negative | no |
| C | 0 | 0.595 | neutral | no |
| Q | 0 | 0.514 | neutral | no |
| E | −1 | 0.459 | negative | no |
| G | 0 | 0.649 | neutral | no |
| H | +0.5 | 0.514 | partial positive | no |
| I | 0 | 0.973 | neutral | **yes** |
| L | 0 | 0.973 | neutral | **yes** |
| K | +1 | 0.514 | positive | no |
| M | 0 | 0.838 | neutral | no |
| F | 0 | 1.000 | neutral | **yes** |
| P | 0 | 1.000 | neutral | **yes** |
| S | 0 | 0.595 | neutral | no |
| T | 0 | 0.676 | neutral | no |
| W | 0 | 0.946 | neutral | **yes** |
| Y | 0 | 0.865 | neutral | **yes** |
| V | 0 | 0.892 | neutral | **yes** |

Sources: [descriptors.py](idprg/descriptors.py#L19-L35), [formulas.tex](paper/formulas.tex#L59-L72)

## From table to tensors: the `encode()` contract

`encode(sequence)` is the validated gateway from raw sequence text to the q/λ arrays. Its contract has four clauses: whitespace is stripped and the sequence is uppercased; any character outside the 20 standard codes raises `ValueError` listing the offending residues (no gaps, B, Z, X, or lowercase surprises); sequences shorter than two residues are rejected, since every pairwise descriptor is undefined for N < 2; and the return is a tuple of per-residue float32 arrays `(q, λ)` built by index lookup rather than by re-deriving values — the table is consulted exactly once per residue. A dedicated reproduction test pins the rejection behavior: a sequence containing a non-standard residue must fail, never silently degrade.

> [!TIP]
> Hydrogen's neighbors matter here: because FCR counts any residue with q ≠ 0, histidine contributes **full weight** to FCR and the patch statistics, but its q = +0.5 gives it **half weight** in every SCD-style pair sum q_i·q_j. If you port this table to another toolchain, preserve that asymmetry — collapsing H to 0 or to +1 changes both descriptor families in different directions.

Sources: [descriptors.py](idprg/descriptors.py#L26-L28), [descriptors.py](idprg/descriptors.py#L49-L59), [test_reproduce.py](tests/test_reproduce.py#L31-L36)

## The single-precision contract

The header states the reproducibility rule outright: the model was trained on descriptors rounded to float32, so `descriptors()` returns them rounded the same way — every derived value is computed in float64 and then cast through `np.float32` at the last step (line 114). The only exception is `log_seq_length`, which stays in double precision because it is exactly reproducible anyway. This is not a stylistic choice; it is part of the model's interface. The test suite samples 300 proteins from `data/proteins.csv` and asserts that a fresh `descriptors.table()` run reproduces every stored column to within 1e-12 — a bound that only holds if the rounding point is identical. Anyone recomputing descriptors for training or fine-tuning must replicate the cast, or the standardized network inputs will drift at the fourth significant figure and propagate into predictions.

Sources: [descriptors.py](idprg/descriptors.py#L4-L5), [descriptors.py](idprg/descriptors.py#L106-L114), [formulas.tex](paper/formulas.tex#L73-L74), [test_reproduce.py](tests/test_reproduce.py#L24-L28), [data.py](idprg/data.py#L26-L27)

## What the parameters feed: the descriptor inventory

Eight of the nine network inputs (plus the law covariate) are aggregate functions of the q and λ arrays; the ninth is `ln N`. The module's constants `INPUTS` (the network's model-order input tuple) and `COLUMNS` (the same descriptors plus `mean_hydro`) define exactly what lands in the protein table and in what order. The two decoration statistics and the window contact score have their own pages — [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations) and [Contact Energy Window Descriptor](10-contact-energy-window-descriptor) — so the table below is an orientation map, not the full mathematics.

```mermaid
flowchart TB
    S["one-letter sequence"] --> E["encode(): validate + index lookup"]
    E --> Q["q[i], float32 charges"]
    E --> L["lambda[i], float32 hydropathies"]
    Q --> A["scd_pos, scd_neg<br/>fcr, patch_neg, patch_neu"]
    L --> B["shd, frac_sticky,<br/>mean_hydro"]
    Q --> C["contact_energy"]
    L --> C
    A --> N["network MLP inputs z:<br/>8 sequence features + ln N"]
    B --> N
    C --> N
    B --> W["amplitude law covariates:<br/>mean_hydro, scd_pos"]
    W --> N
    W --> F["21-parameter closed form"]
    A --> F
    B --> F
    C --> F
```

| Descriptor | Built from | One-line definition | Consumed by |
|------------|-----------|---------------------|-------------|
| `scd_pos`, `scd_neg` | q | asinh(5·SCD/N) split at zero, SCD = Σ_{i<j} q_i·q_j·√(j−i)/N | network MLP + closed form |
| `shd` | λ | Σ_{i<j} (λ_i+λ_j)/(j−i) / N | network MLP |
| `contact_energy` | q, λ | loop-entropy-weighted window contact score (HPS1-virial fit, below) | network MLP + closed form (as h) |
| `fcr` | q | fraction of residues with q ≠ 0 | network MLP |
| `patch_neg`, `patch_neu` | q | fraction of adjacent pairs with both q = −1 / both q = 0 | network MLP |
| `frac_sticky` | λ | fraction of residues with λ ≥ 0.85 | network MLP |
| `mean_hydro` | λ | ⟨λ⟩ = mean hydropathy | amplitude law + closed form only — **not** the MLP |
| `log_seq_length` | (N) | ln N | network MLP + closed form |

The `mean_hydro` row carries the most structurally important distinction in the table: it is deliberately excluded from the MLP's nine inputs and routed instead into the amplitude law's κ_λ term and the closed form's linear terms. The paper's formula sheet states this explicitly — ⟨λ⟩ "enters the amplitude law and the closed form, not the network's MLP" — a hand-designed inductive bias that ties overall distribution width directly to average stickiness.

Sources: [descriptors.py](idprg/descriptors.py#L30-L32), [descriptors.py](idprg/descriptors.py#L62-L76), [descriptors.py](idprg/descriptors.py#L106-L114), [formulas.tex](paper/formulas.tex#L76-L86), [formulas.tex](paper/formulas.tex#L111), [formulas.tex](paper/formulas.tex#L117-L119), [formulas.tex](paper/formulas.tex#L170-L173)

## HPS1 physics beyond the table: the contact-energy fit

The residue parameters are not merely per-residue feature sources; they are reused as an actual physical model. The contact-energy coefficients `CE_C0, CE_ALPHA, CE_BETA` (line 40) are a least-squares linear fit — c₀ + α·q_a·q_b + β·(λ_a+λ_b)/2 — to the **HPS1 pair potential's reduced second virial coefficients** at 298 K and 150 mM across all 210 residue pairs, achieving R² = 0.979 (formulas.tex, §Sequence descriptors). In other words, the window descriptor distills pairwise interactions from the same force field that defines the residues themselves, with the fitted constants frozen alongside the standardization constants `CE_WIDTHS` so the descriptor remains a pure function of sequence. The consequence reaches beyond features: the repository's *sticky* evaluation split is defined by this descriptor's quantiles over the training set (contact energy ≤ 75th percentile vs ≥ 90th), meaning the HPS1 table indirectly shapes how generalization is stress-tested — see [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation). The same HPS1 force field also serves as ground truth in benchmarking, where predictor R_g distributions are compared against HPS1 MD trajectories with Wasserstein distances ([STARLING Comparison Study](23-starling-comparison-study)).

Sources: [descriptors.py](idprg/descriptors.py#L37-L46), [descriptors.py](idprg/descriptors.py#L79-L103), [formulas.tex](paper/formulas.tex#L87-L103), [data.py](idprg/data.py#L53-L55), [plot_vs_hps1.py](experiments/starling/plot_vs_hps1.py#L1-L14)

## Verification and the public API surface

The module exposes three functions, and all three are covered by the no-frames reproduction suite: `encode` (validated q/λ arrays), `descriptors` (the full dict including `N` and `log_seq_length`), and `table` (a batch wrapper that returns a `pandas.DataFrame`, one row per sequence, re-raising `ValueError` with the offending sequence index for fast triage of malformed FASTA input). Because descriptors depend only on the sequence, the entire prediction path from `idprg.predict(sequence)` down to R_g quantiles is deterministic and testable without the MD frame store — the benchmark test regenerates predictions from raw sequences in `data/benchmark.csv` and matches stored results to 1e-9.

> [!TIP]
> When debugging descriptor mismatches between environments, check array dtypes first: `_Q` and `_LAM` are float32 at construction, `encode` propagates that, and `descriptors` re-rounds every output. A pipeline that computes SCD or SHD in pure float64 without the final `np.float32` cast will agree numerically but fail the 1e-12 reproduction bound — the test is the executable specification of this page.

To go deeper, follow the flow downstream: the decoration statistics are unpacked in [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations), the window score in [Contact Energy Window Descriptor](10-contact-energy-window-descriptor), and the consumers in [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) and [21-Parameter Closed Form](13-21-parameter-closed-form). For the user-facing prediction path that calls all of this, see [Python Prediction API](3-python-prediction-api).
