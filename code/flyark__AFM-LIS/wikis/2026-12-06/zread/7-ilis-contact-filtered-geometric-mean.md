

iLIS (integrated Local Interaction Score) is the repository's flagship single-number interaction confidence metric. It answers one architectural question: *how do we keep LIS's sensitivity to flexible interfaces while guaranteeing that a high score implies actual physical contact?* This page explains the metric's design rationale, its exact mathematical definition, and how `lis.py` assembles it from the PAE matrix and predicted coordinates. It sits between the historical dual-metric framework and the companion metrics that reuse the same interface machinery.

Sources: [README.md](README.md#L7-L14), [lis.py](lis.py#L1-L7)

## Design Rationale: Closing the Non-Contact Loophole

The original LIS metric averages PAE-derived confidence over the *entire* confidently predicted interface (all residue pairs with PAE ≤ cutoff). This is what makes it robust on flexible interactions — SLiMs and IDRs that global ipTM dilutes. But LIS alone carries a specific failure mode documented in the README: a few residue pairs could be confidently predicted by PAE yet remain physically distant in the predicted structure, yielding a high LIS for a pair that never actually touches. The 2024 framework patched this externally — a prediction passed only if **LIS** (score) *and* **LIA** (area) jointly cleared their thresholds, forcing the analyst to judge two numbers at once. iLIS internalizes that judgment into a single value by multiplying the confidence signal with a direct structural contact filter before aggregation.

Sources: [README.md](README.md#L25-L34), [README.md](README.md#L37-L43)

## The Metric Definition

iLIS is the geometric mean of two interface-confidence averages over the same chain pair, differing only in their support sets:

- **LIS** — mean transformed confidence over all residue pairs with **PAE ≤ 12 Å** (the broad interface, the support of LIA).
- **cLIS** — the same mean, but restricted to residue pairs that **additionally** satisfy **Cβ–Cβ ≤ 8 Å** in the predicted structure (a direct physical contact).

Formally, for a chain pair with confident set `C = {(i,j) : PAE[i,j] ≤ 12}` and contact set `C′ = C ∩ {(i,j) : d(Cβ_i, Cβ_j) ≤ 8}`:

```
LIS  = mean over C  of (1 − PAE/cutoff)
cLIS = mean over C′ of (1 − PAE/cutoff)
iLIS = √(LIS × cLIS)
```

The choice of a **geometric mean rather than an arithmetic one is the load-bearing decision**: it is a zero-annihilator. If the model predicts confidence in the broad interface but zero confident contacts (`cLIS = 0`), then `iLIS = √(LIS × 0) = 0` regardless of how high LIS climbs. This is exactly the "confident-but-distant" false-positive class the 2024 dual-metric threshold pair was designed to catch — now eliminated inside the score itself.

Sources: [README.md](README.md#L41-L49)

The README's Figure 1 (from Kim et al., 2026) sketches this scheme: the LIA map is filtered by direct contacts into a cLIA map, and LIS and cLIS are combined as iLIS = √(LIS × cLIS).

![Figure1_FlyPredictome](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

Sources: [README.md](README.md#L17-L21)

The concept relationships are easiest to see as a dependency graph — each derived quantity is a strict restriction of the one above it:

```mermaid
graph TD
    PAE["PAE matrix (asymmetric)"] --> TR["Transformed confidence<br/>1 − PAE/12, PAE ≤ 12"]
    COORDS["Predicted coordinates<br/>Cβ / CA / P / C4'"] --> CM["Binary contact map<br/>distance ≤ 8 Å"]
    TR --> LIS["LIS: mean over PAE ≤ cutoff"]
    CM --> CSET["Contact set C′ = PAE ≤ cutoff AND contact"]
    TR --> CSET
    CSET --> CLIS["cLIS: mean over C′"]
    LIS --> ILIS["iLIS = √(LIS × cLIS)"]
    CLIS --> ILIS
```

Sources: [README.md](README.md#L12-L14), [lis.py](lis.py#L2153-L2159)

## Computation Flow in lis.py

Every metric in the iLIS family is produced inside `analyze_single_model()`, the per-model kernel that runs once per discovered structure+PAE pair. The function first resolves chain boundaries (preferring AF3's `token_chain_ids` when available so PAE tokens align with coordinates), then builds the two ingredient maps — the transformed PAE matrix and the contact map — and finally iterates over every ordered chain pair `(i, j)`, `i ≠ j`, computing LIS, cLIS, LIA, and cLIA per direction.

```mermaid
flowchart TD
    A["Structure text + PAE matrix"] --> B["Resolve chain boundaries<br/>(token_chain_ids or structure parse)"]
    B --> C["transform_pae_matrix<br/>PAE → 1 − PAE/12 (asymmetric)"]
    B --> D["parse_structure_coords<br/>one Cβ per residue/token"]
    D --> E["compute_contact_map<br/>Cb–Cb ≤ 8 Å (−4 Å if P)"]
    C --> F["For each ordered chain pair (i,j)"]
    E --> F
    F --> G["t_pos = PAE block ≤ cutoff<br/>lis_sum = Σ transformed where t_pos"]
    G --> H["ct_pos = t_pos AND contact_block<br/>clis_sum = Σ transformed where ct_pos"]
    H --> I["Symmetrize (i,j)/(j,i) → one CSV row"]
```

Sources: [lis.py](lis.py#L2104-L2160), [lis.py](lis.py#L2191-L2230)

Two implementation details in this loop deserve precision. First, the confident-cell mask is taken **from the raw PAE values, not from the transformed matrix**: `t_pos = pae[si:ei, sj:ej] <= pae_cutoff`. A cell sitting exactly at the cutoff transforms to confidence 0 but still *counts* toward the denominator — the code comments explicitly warn that deriving the mask from `transformed > 0` would drop such boundary cells. Second, cLIS is computed by an element-wise AND of that PAE mask with the contact block (`ct_pos = t_pos[...] & contact_block`), then summing transformed values only where both conditions hold — this is the contact filter applied at the *cell* level, before any averaging, not a post-hoc rescaling.

Sources: [lis.py](lis.py#L2202-L2230)

> [!TIP]
> Reading `t_pos` from the PAE matrix rather than the transformed matrix is deliberate cutoff-inclusive semantics: PAE == 12 contributes 0 confidence but 1 to the count. If you replicate iLIS in your own code and filter on `transformed > 0` instead, boundary cells silently vanish from both numerator and denominator, biasing LIS upward for near-cutoff interfaces.

## The PAE Confidence Transform

The numerator ingredient comes from `transform_pae_matrix()`: every PAE entry at or below the cutoff is mapped linearly to `1 − PAE/cutoff`, everything above it to 0. The transform is applied to the raw matrix **without symmetrization** — `PAE[i,j]` and `PAE[j,i]` remain independent. This per-direction independence is what recovers the documented identity `LIS = 1 − mean(PAE ≤ cutoff)/cutoff` for each direction separately; the averaging between directions happens once, downstream, in the symmetrize step (next section). This ordering — transform asymmetrically, symmetrize at the chain-pair level — is a core architectural pattern of the whole `lis.py` metric family, shared by LIS, cLIS, and the PAE-based fallbacks.

Sources: [lis.py](lis.py#L1901-L1912)

## The Contact Filter Mechanics

The structural half of the AND gate is `compute_contact_map()`, an N×N binary map built from one representative coordinate per PAE token: **Cβ** for standard residues, **CA for glycine**, **P** (or 5'-terminal **C4′**) for nucleic acids, and one coordinate per non-polymer HETATM atom (ions, glycans, ligands). Pairwise distances come from `scipy.pdist`, and a contact is declared when distance ≤ threshold (default 8 Å via `--cb-cutoff`). Nucleic-acid phosphorus tokens get a **−4 Å distance adjustment**, since P sits far from the base interface geometry — this keeps nucleic chains competitive under the same 8 Å constant.

Sources: [lis.py](lis.py#L1874-L1894), [lis.py](lis.py#L1428-L1435)

The per-atom HETATM tokenization is not cosmetic. AF3 emits one PAE token per glycan/ligand atom, so the parser must emit one coordinate per such atom for the contact map to stay index-aligned with the PAE matrix; the code notes that otherwise every chain downstream of a glycan loses its contact-based metrics — explicitly naming **cLIS → iLIS** as the casualty. Coordinate/PAE alignment is therefore a precondition for the contact filter to mean anything.

Sources: [lis.py](lis.py#L1432-L1435)

If the coordinate array is shorter than the PAE dimension (some platforms under-emit tokens), the contact block is simply clipped via `n_use = min(n_total, n_coords)` before the AND, so out-of-range PAE cells can never fabricate contacts.

Sources: [lis.py](lis.py#L2157-L2159)

## Interface-Area Counters: LIA and cLIA

Alongside the two confidence averages, the same loop accumulates the two *area* counters that give iLIS its diagnostic surface: **LIA** counts confident PAE cells per direction (`(pae_ij ≤ cutoff).sum()`), and **cLIA** counts the contact-filtered subset (`((pae_ij ≤ cutoff) & contact_block).sum()`). These are the raw cardinalities `|C|` and `|C′|` from the definition above — LIS is their weighted mean and cLIS its contact-restricted counterpart. Keeping both visible in the output lets you distinguish a *small-but-solid* interface from a *large-but-loose* one even when their iLIS values coincide.

Sources: [lis.py](lis.py#L2251-L2264)

## Symmetrization: From Asymmetric Directions to One Row

Because PAE is direction-sensitive, the loop computes both `(i,j)` and `(j,i)` blocks independently. The function's contract — stated in its docstring — is to return "one dict per **symmetrized** chain pair," and the transform's docstring confirms the mechanism: the `(i,j)` and `(j,i)` chain-pair entries are **averaged downstream in analyze_single_model's symmetrize step**. So each CSV row's LIS/cLIS/iLIS for a chain pair is the directional average of two asymmetric computations, not a symmetrized matrix collapsed at the input stage.

Sources: [lis.py](lis.py#L2104-L2110), [lis.py](lis.py#L1902-L1907)

## Output Schema and the iLIS Family Columns

The CSV header emitted by the CLI shows where iLIS sits relative to its ingredients — it leads the row, followed by two sibling integrated aggregates (`iLIA`, `iLISA`) and then every intermediate quantity needed to audit the computation:

| Column(s) | Meaning in the iLIS pipeline |
|---|---|
| `iLIS` | Final integrated score, √(LIS × cLIS) |
| `iLIA`, `iLISA` | Companion integrated aggregates emitted alongside iLIS |
| `LIS` / `cLIS` | The two geometric-mean factors (broad vs. contact-filtered confidence) |
| `LIA` / `cLIA` | Confident-cell counts, before vs. after contact filtering (\|C\| and \|C′\|) |
| `ipSAE`, `actifpTM`, `ipTM` | Companion/global metrics sharing the same chain-pair loop |
| `LIR_*`, `cLIR_*` | Residue sets of the confident / contact-qualified interface |

Sources: [lis.py](lis.py#L65-L72)

## Parameter Surface

The two cutoffs defining the confident set and the contact set are first-class CLI options, with defaults matching the published framework:

| Parameter | Default | Controls | Code touchpoint |
|---|---|---|---|
| `--pae-cutoff` | 12 | Confident set `C` (PAE ≤ cutoff) and transform slope | passed to `transform_pae_matrix`, `t_pos` mask |
| `--cb-cutoff` | 8 | Contact set threshold for Cβ–Cβ distance | passed to `compute_contact_map` |

Note a deliberate decoupling inside `analyze_single_model`: the **pDockQ2** metric always uses its own CA-based 8 Å contact map regardless of `--cb-cutoff`, because its fitted logistic constants are only valid for the exact interface definition they were calibrated against. In other words, changing `--cb-cutoff` moves the cLIS→iLIS contact filter but must never perturb pDockQ2 — an explicit isolation boundary between metrics sharing one loop.

Sources: [lis.py](lis.py#L14-L24), [lis.py](lis.py#L2161-L2165), [lis.py](lis.py#L2266-L2267)

## Benchmark Threshold and Interpretation

The validated operating point for the single-metric framework is **iLIS ≥ 0.223** for a high-confidence interaction, established on large-scale Y2H reference sets (yeast, fly, human) in Kim et al., 2026. Because iLIS collapses the old two-condition rule (`Best LIS ≥ 0.203 AND Best LIA ≥ 3432` etc.) into one number, a single threshold sweep replaces the joint-threshold grid of the 2024 framework — this is the practical payoff of the geometric-mean design.

Sources: [README.md](README.md#L56-L76)

## Positioning Among Interface Metrics

iLIS is best understood against its neighbors, which share the same PAE/contact machinery but differ in their support sets and aggregation. This comparison clarifies what is unique to the geometric mean: only iLIS *requires* physical contact for a nonzero score.

| Metric | Support set | Aggregation | Contact required? |
|---|---|---|---|
| **LIS** | PAE ≤ 12 (broad) | Mean of 1 − PAE/cutoff over `C` | No |
| **cLIS** | PAE ≤ 12 **AND** Cβ ≤ 8 Å | Same mean over `C′` | Yes (but standalone, not integrated) |
| **iLIS** | Both (via product) | √(LIS × cLIS) — zero-annihilating | **Yes, structurally** |
| **ipSAE** | PAE < cutoff, **no distance filter** | Max per-residue TM-score (d0res) | No |
| **actifpTM** | Contact-weighted cells | Max per-residue contact-weighted TM-score | Implicitly (as weights) |

Sources: [lis.py](lis.py#L1971-L1978), [lis.py](lis.py#L2059-L2065), [README.md](README.md#L41-L49)

> [!TIP]
> When auditing borderline predictions, don't read iLIS in isolation — the row carries LIS, cLIS, LIA, and cLIA precisely so you can decompose a low score. iLIS ≈ LIS with cLIA ≈ 0 means "confident but non-contacting" (the zero-annihilator at work); LIS ≈ 0 with substantial LIA means "contacting but low-confidence." These are different model failures with different remedies.

## Where to Go Next

For the historical context that iLIS streamlined — the LIS + LIA dual-threshold system and why global metrics fail on flexible interfaces — continue with [Why Global Metrics Fail on Flexible Interfaces](5-why-global-metrics-fail-on-flexible-interfaces) and [LIS and LIA: Original Dual-Metric Framework](6-lis-and-lia-original-dual-metric-framework). For the other metrics produced inside the same chain-pair loop, see [Companion Metrics: ipSAE and actifpTM](8-companion-metrics-ipsae-and-actifptm). The mathematical depth of the two ingredient maps is covered in [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math), the practical cutoff usage in [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds), and the full column semantics in [CSV Output Column Reference](17-csv-output-column-reference).