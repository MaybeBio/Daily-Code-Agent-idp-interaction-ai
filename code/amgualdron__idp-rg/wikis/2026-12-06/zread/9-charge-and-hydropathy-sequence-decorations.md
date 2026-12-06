

The idp-rg predictors map an amino-acid sequence — nothing else — to the equilibrium distribution P(R_g) of a chain's radius of gyration. The bridge between the raw string of residues and both predictors is a fixed set of scalar sequence statistics, the *sequence decorations*: quadratic charge-correlation measures, local charge-patching statistics, and long-range hydropathy scores. This page explains what each decoration measures, exactly how `idprg/descriptors.py` computes it, and which predictor consumes it. It sits between [HPS1 Residue Parameters](8-hps1-residue-parameters) (the per-residue q and λ values the decorations are built from) and [Contact Energy Window Descriptor](10-contact-energy-window-descriptor) (the one windowed descriptor covered separately).

Sources: [descriptors.py](idprg/descriptors.py#L1-L15), [MODEL.md](MODEL.md#L40-L54)

## The Sequence-to-Scalar Interface

Every path from sequence to prediction funnels through one function: `descriptors.descriptors(sequence)` returns ten values — `N`, `log_seq_length`, and eight sequence decorations (`scd_pos`, `scd_neg`, `shd`, `contact_energy`, `fcr`, `patch_neg`, `patch_neu`, `frac_sticky`, `mean_hydro`). The network standardizes the first nine of these (`INPUTS`) as its MLP inputs; the closed form uses a subset (`scd_pos`, `scd_neg`, `mean_hydro`, plus contact-energy excess). Because a single module owns all of this, a change to any decoration is simultaneously a change to both models — the reason the reproducibility tests pin this file against the stored protein table.

```mermaid
flowchart LR
    SEQ["amino-acid sequence"] --> ENC["encode() → float32 q, λ"]
    ENC --> SCDC["scd(): quadratic charge kernel"]
    ENC --> PATCH["patch(): adjacent-pair concordance"]
    ENC --> FCR["fcr"]
    ENC --> SHD["shd(): inverse-distance hydropathy kernel"]
    ENC --> MH["mean_hydro = ⟨λ⟩"]
    ENC --> FS["frac_sticky (λ ≥ 0.85)"]
    SCDC --> SPLIT["s = asinh(5·SCD/N)<br/>s₊ = max(s,0)  s₋ = min(s,0)"]
    SPLIT --> NET["Network: 9 standardized MLP inputs"]
    FCR --> NET
    PATCH --> NET
    SHD --> NET
    FS --> NET
    SPLIT --> LAW["Amplitude law (raw): ⟨λ⟩, s₊"]
    MH --> LAW
    SPLIT --> CF["Closed form: ln Sₘ and u regressions"]
    MH --> CF
    CE["contact_energy<br/>(page 10)"] -.-> NET
    CE -.-> CF
```

Sources: [descriptors.py](idprg/descriptors.py#L31-L32), [descriptors.py](idprg/descriptors.py#L106-L114), [closed_form.py](idprg/closed_form.py#L26)

## Encoding: From String to Residue Arrays

`encode()` is the validation gate. It strips whitespace, uppercases, and rejects any character outside the 20 standard residues — raising a `ValueError` naming the offending letters — and refuses sequences shorter than two residues. It then looks up each residue's HPS1 charge q (with histidine at **+0.5**, neither fully charged nor neutral) and hydropathy λ, returning two float32 arrays. The full parameter table is documented in [HPS1 Residue Parameters](8-hps1-residue-parameters); the decorations here are pure functions of those two arrays and the chain length N.

Sources: [descriptors.py](idprg/descriptors.py#L20-L28), [descriptors.py](idprg/descriptors.py#L49-L59), [test_reproduce.py](tests/test_reproduce.py#L31-L36)

## Charge Decorations

### SCD and Its Signed Branches s₊ / s₋

The **sequence charge decoration** is the global second moment of the charge pattern:

```
SCD = (1/N) Σ_{i<j} q_i q_j · |i − j|^{1/2}        (Sawle & Ghosh 2015)
s   = asinh(5 · SCD / N)
s₊  = max(s, 0)        s₋  = min(s, 0)
```

The `√|i−j|` kernel weights all charge pairs by a sublinear function of separation, so SCD grows positive when like charges dominate (net-charge repulsion) and negative when opposite charges are segregated into blocks; a well-mixed sequence sits near zero. The implementation builds the full pairwise distance matrix with `np.subtract.outer`, forms the outer product of charges, and sums the strict lower triangle — O(N²) time and memory, unproblematic for chains in the hundreds of residues.

> [!TIP]
> The `asinh`-compression with split at zero is the key design move: a single signed statistic cannot distinguish "stretched by like-charge repulsion" from "stretched by opposite-charge blockiness" with one regression coefficient, because *both* regimes enlarge the chain. Splitting s into non-overlapping branches s₊ and s₋ lets each physical regime earn its own coefficient in the downstream regressions — and both do, with opposite-signed roles in ln Sₘ and u.

The branches propagate asymmetrically through the closed form: ln Sₘ takes s₊ linearly but s₋ with an additional s₋·ln N interaction, while the shape parameter u takes s₊, s₋ *and* a short-chain correction s₊/N (like-charge repulsion raises ν more in short chains). In the paper's worked example, α-synuclein (N = 140) lands with s₊ = 0 and s₋ < 0 — a blocky-charge, not net-charge, sequence.

Sources: [descriptors.py](idprg/descriptors.py#L7-L8), [descriptors.py](idprg/descriptors.py#L62-L65), [closed_form.tex](paper/closed_form.tex#L161-L168), [closed_form.py](idprg/closed_form.py#L40-L53), [closed_form.tex](paper/closed_form.tex#L209-L219)

### Local Charge Texture: FCR and the Patch Descriptors

Where SCD is global, three descriptors capture local composition. **`fcr`** is the fraction of charged residues, `#{i : q_i ≠ 0} / N` — note histidine (q = +0.5) *counts* as charged here. **`patch_neg`** and **`patch_neu`** are the fractions of the N−1 adjacent residue pairs whose two residues *both* have exactly charge −1, or exactly charge 0. Exact equality matters: histidine's +0.5 matches neither branch, and an R–K pair (+1/+1) matches neither `patch_neg` nor `patch_neu`, so these descriptors specifically measure runs of like-negative charge and stretches of neutral residues at nearest-neighbor scale — a blockiness signal complementary to SCD's long-range view.

Sources: [descriptors.py](idprg/descriptors.py#L11-L12), [descriptors.py](idprg/descriptors.py#L74-L76), [descriptors.py](idprg/descriptors.py#L112)

## Hydropathy Decorations

### Mean Hydropathy ⟨λ⟩ — the Amplitude Covariate

**`mean_hydro`** is simply ⟨λ⟩ = (1/N) Σ λᵢ. Its role is distinct from the others: it never enters the network's standardized MLP input vector — instead it is passed *unstandardized* (with s₊ and ln N) to the amplitude law, whose six coefficients multiply `[1, ν, ν², 1/N, ⟨λ⟩, s₊]`. The closed form uses it even more heavily: linearly in ln Sₘ (with a ⟨λ⟩·ln N interaction), in u, and in the ln A law. In other words, mean hydropathy primarily controls *distribution width*, not the mode.

Sources: [descriptors.py](idprg/descriptors.py#L14), [descriptors.py](idprg/descriptors.py#L113), [network.py](idprg/network.py#L25), [network.py](idprg/network.py#L51-L52), [closed_form.tex](paper/closed_form.tex#L62-L78)

### Sequence Hydropathy Decoration (SHD)

**`shd`** is the hydropathic analogue of SCD with an inverted kernel:

```
SHD = (1/N) Σ_{i<j} (λ_i + λ_j) · |i − j|^{−1}     (Zheng et al. 2020)
```

The inverse-distance decay makes SHD dominated by *nearby* hydrophobic pairs, so it rewards sequences in which hydrophobic residues cluster (their pair contributions accumulate) over ones where hydrophobics are evenly diluted. This is the mirror image of SCD's `√|i−j|` kernel, which weights distant charge pairs more heavily. The implementation guards the zero-separation diagonal only to avoid division by zero before the strict lower-triangle sum excludes it anyway.

Sources: [descriptors.py](idprg/descriptors.py#L9), [descriptors.py](idprg/descriptors.py#L68-L71)

### Sticky-Residue Fraction

**`frac_sticky`** is the fraction of residues with λ ≥ 0.85, with the threshold frozen as the constant `STICKY = 0.85`. Against the residue table this selects exactly **I, L, F, P, W, Y, V** (λ from 0.865 to 1.000); the nearest miss is M at 0.838, so the threshold is unambiguous. This is a coarse but interpretable measure of hydrophobic content that pairs with the network's `shd` input.

Sources: [descriptors.py](idprg/descriptors.py#L13), [descriptors.py](idprg/descriptors.py#L34-L35), [descriptors.py](idprg/descriptors.py#L113)

## Descriptor Catalog

| Descriptor | Formula | Range | Interpretation |
|---|---|---|---|
| `scd_pos` / `scd_neg` | s₊ = max(asinh(5·SCD/N), 0), s₋ = min(·, 0) | [0, ∞) / (−∞, 0] | like-charge repulsion / opposite-charge blockiness |
| `shd` | (1/N) Σ_{i<j} (λᵢ+λⱼ)/\|i−j\| | ≥ 0 | hydropathic clustering, near-neighbor weighted |
| `fcr` | #{qᵢ ≠ 0} / N | [0, 1] | total charged fraction (H counts) |
| `patch_neg` | #{(qᵢ, qᵢ₊₁) = (−1, −1)} / (N−1) | [0, 1] | adjacent negative-charge runs |
| `patch_neu` | #{(qᵢ, qᵢ₊₁) = (0, 0)} / (N−1) | [0, 1] | adjacent neutral runs |
| `frac_sticky` | #{λᵢ ≥ 0.85} / N | [0, 1] | fraction of I L F P W Y V |
| `mean_hydro` | ⟨λ⟩ = Σ λᵢ / N | [0, 1] | mean hydropathy; width covariate |
| `contact_energy` | windowed log-sum-exp contact score | — | see [Contact Energy Window Descriptor](10-contact-energy-window-descriptor) |

Sources: [descriptors.py](idprg/descriptors.py#L1-L15), [descriptors.py](idprg/descriptors.py#L106-L114)

## Consumer Matrix: Who Uses What

The two predictors do not share the descriptor set symmetrically — this is the sharpest architectural distinction between them:

| Descriptor | Network MLP input (standardized) | Network amplitude law (raw) | Closed form ln Sₘ | Closed form u | Closed form ln A |
|---|:---:|:---:|:---:|:---:|:---:|
| `scd_pos` | ✓ | ✓ | ✓ | ✓ (+ s₊/N) | — |
| `scd_neg` | ✓ | — | ✓ (·ln N) | ✓ | — |
| `mean_hydro` | — | ✓ | ✓ (·ln N) | ✓ | ✓ |
| `shd` | ✓ | — | — | — | — |
| `fcr` | ✓ | — | — | — | — |
| `patch_neg` / `patch_neu` | ✓ | — | — | — | — |
| `frac_sticky` | ✓ | — | — | — | — |
| `contact_energy` | ✓ | — | via h | via h | — |
| `log_seq_length` | ✓ | ✓ | ✓ (+ (ln N)²) | — | via 1/N |

The network's MLP consumes all nine standardized inputs, letting it learn arbitrary interactions; the closed form is deliberately parsimonious, regressing on only four decorations plus length — which is why `patch`, `fcr`, `shd` and `frac_sticky` are effectively *network-only* descriptors. The amplitude law of *both* predictors is anchored by the same two raw covariates, ⟨λ⟩ and s₊.

Sources: [descriptors.py](idprg/descriptors.py#L31-L32), [network.py](idprg/network.py#L25), [network.py](idprg/network.py#L40-L48), [closed_form.py](idprg/closed_form.py#L26), [MODEL.md](MODEL.md#L64-L78)

## Determinism, Rounding, and Verification

The descriptors are not just features — they are a **reproducibility contract**. Three properties are deliberately engineered:

1. **float32 rounding.** The released models were trained on descriptors rounded to float32, so `descriptors()` rounds its outputs identically. Skipping this step shifts predictions even with a perfect model.
2. **Fixed-constant design.** Every constant (`SCD_K = 5`, `STICKY = 0.85`, the CE standardization moments) is frozen in source, making each descriptor a pure function of the sequence — no dataset-dependent preprocessing at inference time.
3. **Table persistence.** All decorations for the 4,609-protein corpus are precomputed into `data/proteins.csv`, which training, evaluation and split logic read directly.

> [!TIP]
> The test suite enforces this contract from both ends: it recomputes `descriptors.table()` for 300 random proteins and asserts agreement with `proteins.csv` to below 10⁻¹², then asserts that the released network and closed form reproduce the stored per-protein parameters to below 10⁻¹⁰. Break the rounding or reorder `INPUTS` and both tests fail — the descriptor code is the keystone of the bit-for-bit reproduction guarantee.

Sources: [descriptors.py](idprg/descriptors.py#L4-L5), [descriptors.py](idprg/descriptors.py#L114), [data.py](idprg/data.py#L26-L27), [test_reproduce.py](tests/test_reproduce.py#L24-L28), [test_reproduce.py](tests/test_reproduce.py#L47-L52)

## Valid Ranges and Interpretation Caveats

Both predictors interpolate within the descriptor distribution of the 3,223 training proteins and extrapolate outside it. The paper records the training ranges of s₊, s₋, ⟨λ⟩ and CE explicitly (with 1st–99th percentiles) in its domain-of-validity section; predictions on sequences whose decorations fall outside these ranges should be treated as extrapolation, not interpolation. Two regimes deserve particular caution regardless: strongly sticky chains (high contact energy) and compact chains — but note that the length/sticky evaluation splits are defined on `contact_energy` quantiles, not on `frac_sticky`, so the sticky-residue fraction itself is a feature, not a split criterion.

Sources: [closed_form.tex](paper/closed_form.tex#L366-L379), [data.py](idprg/data.py#L50-L55), [MODEL.md](MODEL.md#L120-L127)

## Reading Progression

You now know how a sequence becomes ten numbers. Continue the chain of custody in order: [Contact Energy Window Descriptor](10-contact-energy-window-descriptor) dissects the remaining, most intricate decoration; [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) shows how the nine standardized inputs drive the MLP; [21-Parameter Closed Form](13-21-parameter-closed-form) develops the linear regressions on s₊, s₋ and ⟨λ⟩; and [Python Prediction API](3-python-prediction-api) shows the end-to-end call from raw sequence to P(R_g).