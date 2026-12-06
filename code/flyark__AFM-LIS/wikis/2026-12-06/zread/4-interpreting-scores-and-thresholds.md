

This page teaches you how to read the numbers that AFM-LIS produces and, most importantly, how to decide whether a predicted protein–protein interaction is "real." You will learn what each score in the output CSV means, how score values are derived from the PAE matrix, which validated thresholds to apply, and — critically — when those thresholds may not apply to your data. This is the practical bridge between running the tool ([Quick Start](2-quick-start)) and understanding the deeper math ([iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean)).

Sources: [README.md](README.md#L56-L77), [lis.py](lis.py#L2104-L2110)

## The Score Family at a Glance

Every row of the `lis.py` output CSV describes one **chain pair** (e.g., chain A vs chain B) in one predicted model. The metrics form a small family built from two ingredients: a *confidence* signal (the PAE, Predicted Aligned Error) and a *geometry* signal (a physical contact map). Scores live in the range **0 to 1** (higher = more confident), while "Area" metrics are **counts of residue pairs** (bigger = larger interface).

| Metric | What it measures | Range | Definition |
|--------|-----------------|-------|------------|
| **LIS** | Average confidence of the broad interface | 0–1 | Mean confidence over residue pairs with PAE ≤ 12 Å |
| **cLIS** | Same, but only for physically touching pairs | 0–1 | PAE ≤ 12 Å **AND** Cβ–Cβ distance ≤ 8 Å |
| **iLIS** | Geometric mean of LIS and cLIS — the recommended headline score | 0–1 | `√(LIS × cLIS)` |
| **LIA** | Interface size: count of confident residue pairs (both PAE directions) | integer | `LIA = confident(A→B) + confident(B→A)` |
| **cLIA** | Contact-filtered interface size | integer | Confident pairs that are also in direct contact |
| **iLIA** | Geometric mean of the areas | number | `√(LIA × cLIA)` |
| **iLISA** | Score × area combined | number | `iLIS × iLIA` |
| ipSAE, actifpTM, ipTM | Companion metrics from other methods (kept for comparison) | 0–1 | Computed alongside, not thresholded by this repo |

Sources: [README.md](README.md#L190-L215), [lis.py](lis.py#L2332-L2335), [lis.py](lis.py#L65-L72)

## How a Score Value Is Produced (the 30-Second Version)

For beginners, it helps to know that "PAE ≤ 12 Å" is the repository's definition of a *confident* residue pair: the model claims those two residues are consistently positioned relative to each other. "Cβ–Cβ ≤ 8 Å" (with a 4 Å adjustment for nucleic-acid phosphorus atoms) is the definition of *physical contact*. LIS averages confidence over all confident pairs; cLIS averages over only the confident pairs that also touch; iLIS combines both with a geometric mean. Each cell with PAE exactly at the cutoff scores zero confidence but still counts toward the average — so scores are pulled down by "borderline" pairs.

```mermaid
flowchart LR
    PAE["PAE matrix"] -->|"confidence = 1 − PAE/12<br/>(only where PAE ≤ 12)"| CONF["Confidence map"]
    COORDS["Structure coordinates"] -->|"Cβ–Cβ distance"| CM["Contact map<br/>(≤ 8 Å)"]
    CONF -->|"average over all confident pairs"| LIS["LIS"]
    CONF -->|"keep only confident ∧ contact"| CLIS["cLIS"]
    CM --> CLIS
    LIS -->|"√(LIS × cLIS)"| ILIS["iLIS"]
    CLIS --> ILIS
    CONF -->|"count confident pairs"| LIA["LIA"]
    CM -->|"count confident ∧ contact"| CLIA["cLIA"]
    LIA -->|"√(LIA × cLIA)"| ILIA["iLIA"]
    ILIS -->|"iLIS × iLIA"| ILISA["iLISA"]
```

The geometric mean in `iLIS = √(LIS × cLIS)` has a deliberate, powerful property: if **no direct physical contact** is confidently predicted (`cLIS = 0`), then `iLIS = 0` regardless of how high LIS is. This single line of math eliminates the classic false positive — "confident but spatially distant" residue pairs — which is exactly the failure mode the original LIS metric could not catch alone.

Sources: [lis.py](lis.py#L1901-L1912), [lis.py](lis.py#L2300-L2302), [lis.py](lis.py#L1874-L1894), [README.md](README.md#L41-L49)

The final CSV value you read is **symmetrized**: the tool computes the metrics in both directions (A→B and B→A), averages the score-type metrics, and recomputes iLIS from the averaged values — so the number in your CSV is direction-independent.

Sources: [lis.py](lis.py#L2380-L2430)

## The Two Validated Threshold Frameworks

The repository ships two published decision rules. Both were calibrated against experimental **yeast two-hybrid (Y2H)** reference sets — curated lists of interactions that were verified in the lab — not arbitrary round numbers.

| Framework | Decision rule | Calibration data | Status |
|-----------|--------------|------------------|--------|
| **iLIS** (Kim et al., 2026) | `iLIS ≥ 0.223` → high-confidence interaction | Y2H sets from yeast (Yu et al., 2008), fly (Tang et al., 2023), human (Braun et al., 2009) | **Recommended** — single metric |
| **LIS + LIA** (Kim et al., 2024) | `Best LIS ≥ 0.203` AND `Best LIA ≥ 3432` **OR** `Avg LIS ≥ 0.073` AND `Avg LIA ≥ 1610` → positive PPI | Fly (Tang et al., 2023) and human (Braun et al., 2009) Y2H sets | Original — dual-metric system |

Sources: [README.md](README.md#L60-L76)

For the original framework, "Best" means the maximum value across all predicted models (ranks) for that pair, while "Average" means the mean across ranks. Since `lis.py` writes one row per model per chain pair, applying the LIS+LIA rule requires you to group rows by prediction name first — whereas the iLIS rule can be checked per row. A full schematic of how iLIS is calculated and benchmarked is Figure 1 of the FlyPredictome paper:

![Figure1_FlyPredictome](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

Sources: [README.md](README.md#L17-L21), [Figure1_FlyPredictome.svg](Figure1_FlyPredictome.svg)

## Thresholds Are Platform-Specific — Read This Before Trusting 0.223

The 0.223 cutoff corresponds to a 10% false-positive rate on the **ColabFold (AlphaFold-Multimer)** calibration data. Different predictors score the same biology differently: an AlphaFold3, Boltz-2, Chai-1, or OpenFold3 run may produce lower iLIS values for a genuinely interacting pair. The repository's own visualization tool states this explicitly in its filtering documentation, and its CLI examples show loosening the cutoff to `0.15` for cross-platform work. If your predictions come from a non-ColabFold pipeline, treat 0.223 as a starting point, not gospel — inspect borderline pairs manually ([ChimeraX Visualization Script Generation](16-chimerax-visualization-script-generation) can help) and, as the README emphasizes, experimental validation is highly recommended.

> [!TIP]
> When screening across mixed platforms, rank candidates **within** each platform's results (e.g., top decile by iLIS) instead of comparing raw iLIS values across platforms — this sidesteps the calibration mismatch entirely.

Sources: [lis_to_cxc.py](lis_to_cxc.py#L51-L58), [lis_to_cxc.py](lis_to_cxc.py#L67-L72), [README.md](README.md#L76)

## Where Thresholds Act in the Toolchain

Interpretation happens in three places, and they behave differently — a common beginner confusion:

| Tool | Threshold behavior | Control |
|------|-------------------|---------|
| `lis.py` | **Computes scores only** — it never filters or labels results; the two cutoffs it accepts (PAE 12 Å, Cβ 8 Å) define *what a confident contact is*, not pass/fail | `--pae-cutoff`, `--cb-cutoff` |
| `lis_to_cxc.py` | **Filters** chain-pair rows below iLIS 0.223 by default; folds where every pair is below cutoff are skipped entirely | `--ilis-cutoff 0.223` (default), `--ilis-cutoff 0` disables |
| `old/*.xlsx` | Threshold calibration artifacts (`metrics_optimal_threshold.xlsx`, `thresholds_data_yfh_keep_iLIS.xlsx`) preserved as historical evidence of how the published cutoffs were derived | Read-only reference |

Sources: [lis.py](lis.py#L3018-L3021), [README.md](README.md#L179), [lis_to_cxc.py](lis_to_cxc.py#L51-L58)

A useful decision flow when you first look at a CSV:

```mermaid
flowchart TD
    START["Open *_lis_analysis.csv"] --> Q1{"iLIS ≥ 0.223?"}
    Q1 -->|"Yes"| HIGH["High-confidence interaction<br/>(ColabFold calibration)"]
    Q1 -->|"No, but close (0.15–0.223)"| Q2{"Non-ColabFold platform?"}
    Q2 -->|"Yes"| INSPECT["Loosen cutoff / inspect visually<br/>in LIVIA or ChimeraX"]
    Q2 -->|"No"| LOW["Likely negative<br/>check cLIS: is it 0?"]
    LOW --> ZERO{"cLIS = 0?"}
    ZERO -->|"Yes"| FP["Confident but no contact —<br/>treat as false positive"]
    ZERO -->|"No"| BORDERLINE["Borderline —<br/>compare LIA, pDockQ, ipSAE"]
```

Sources: [lis_to_cxc.py](lis_to_cxc.py#L51-L58), [README.md](README.md#L149-L155)

## Common Interpretation Pitfalls

Beginners most often misread results in a handful of predictable ways. This table is your safety net:

| Pitfall | Symptom | Correct reading |
|---------|---------|-----------------|
| High LIS, zero iLIS | `LIS` looks good but `iLIS = 0` | No confident *physical* contact exists — the geometric mean forced the score to zero. This is the design working, not a bug ([lis.py](lis.py#L2300-L2302)) |
| Trusting 0.223 on AF3/Boltz/Chai | Many true pairs fall below cutoff | Cutoff is ColabFold-calibrated; other platforms may need lower thresholds ([lis_to_cxc.py](lis_to_cxc.py#L51-L58)) |
| Reading one row as the whole answer | One model among many | Scores are per-model per-chain-pair; check the best and average across ranks for the LIS+LIA rule ([README.md](README.md#L68-L76)) |
| Assuming thresholds are universal | Borderline biology missed | "Optimal thresholds may vary by dataset" — recalibrate if you have a reference set ([README.md](README.md#L76)) |
| Comparing ipSAE values to iLIS cutoffs | Wrong pass/fail logic | ipSAE and actifpTM are companion metrics from other methods with their own scales; only iLIS (and the LIS+LIA pair) have repo-validated cutoffs ([README.md](README.md#L200-L205)) |

Sources: [README.md](README.md#L60-L76), [lis.py](lis.py#L2300-L2302), [lis_to_cxc.py](lis_to_cxc.py#L51-L58)

> [!TIP]
> The CSV stores residue positions of the interface too: `LIR_indices_i/j` (confident interface residues) and `cLIR_indices_i/j` (contact-filtered ones) in compact range format like `1-4,10-11,13`. A large gap between LIR and cLIR counts is a quick visual red flag that confidence outpaces actual contact.

Sources: [README.md](README.md#L208-L214), [lis.py](lis.py#L2456-L2460)

## Where to Go Next

You now know how to turn a CSV of numbers into biological decisions. Deepen your understanding in this order: first, why global metrics like ipTM fail on flexible interfaces and motivated this whole framework ([Why Global Metrics Fail on Flexible Interfaces](5-why-global-metrics-fail-on-flexible-interfaces)); then the precise math behind the recommended score ([iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean)) and the original dual-metric system ([LIS and LIA: Original Dual-Metric Framework](6-lis-and-lia-original-dual-metric-framework)); and finally, every column of the output file ([CSV Output Column Reference](17-csv-output-column-reference)).
