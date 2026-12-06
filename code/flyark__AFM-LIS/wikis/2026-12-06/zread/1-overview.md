

AFM-LIS (AlphaFold-Multimer Local Interaction Score) is a repository of tools for calculating the **Local Interaction Score (LIS)** family of metrics from structure-prediction outputs, built to enhance protein-protein interaction (PPI) discovery. Its defining purpose is to accurately identify *transient and flexible* interactions — those involving short linear motifs (SLiMs) or intrinsically disordered regions (IDRs) — where global confidence metrics such as ipTM frequently fail. The framework currently supports AlphaFold3, ColabFold/AlphaFold-Multimer, Boltz, Chai-1, and OpenFold3 outputs. This page maps the repository at a beginner level; deeper conceptual, mathematical, and pipeline details are delegated to the linked pages in the Deep Dive catalog.

Sources: [README.md](README.md#L1-L9)

## The Problem: Why Local Scores Exist

Standard AlphaFold metrics like **ipTM** are computed across the entire complex, so confidently-folded-but-non-interacting disordered regions can *dilute* the score on genuinely interacting pairs that possess flexible interfaces. LIS solves this by focusing only on the confidently-predicted interface region — all residue pairs with a PAE (Predicted Aligned Error) ≤ 12 Å — rather than the whole complex. If you want the full rationale and failure modes of global metrics, the dedicated explanation page covers them.

Sources: [README.md](README.md#L25-L30)

![iLIS calculation scheme and benchmark data from FlyPredictome paper](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

The schematic above (**Figure 1** from the FlyPredictome paper) shows the core idea of the newest metric: a broad Local Interaction Area (LIA) map is filtered down by direct physical contacts (cLIA), and the two derived scores are combined into **iLIS = √(LIS × cLIS)**. Panels B–I demonstrate that iLIS separates positive from negative PPIs on benchmark data.

Sources: [README.md](README.md#L12-L21)

## Two Validated Metric Frameworks

The repository ships two approaches. For most analyses the **iLIS single metric** is recommended; the original dual-metric system remains validated and supported.

| Aspect | iLIS (2026, recommended) | LIS + LIA (2024, original) |
|--------|--------------------------|----------------------------|
| **Nature** | Single robust score | Dual-metric system (score + area) |
| **Formula** | `iLIS = √(LIS × cLIS)` | LIS ≥ cutoff **AND** LIA ≥ cutoff |
| **Contact filter** | Built-in (Cβ–Cβ ≤ 8 Å) | Applied manually via LIA pairing |
| **High-confidence rule** | iLIS ≥ 0.223 | Best LIS ≥ 0.203 **AND** Best LIA ≥ 3432, *or* Average LIS ≥ 0.073 **AND** Average LIA ≥ 1610 |
| **Reference sets** | Yeast, fly, human Y2H (large-scale) | Fly (Tang 2023) and human (Braun 2009) sets |
| **Citation** | Kim et al., 2026 | Kim et al., 2024 |

The geometric mean in iLIS is critical: if no direct physical contacts are confidently predicted (`cLIS = 0`), the final score collapses to zero, which robustly eliminates that entire class of false positives that the original two-metric check was designed to catch.

Sources: [README.md](README.md#L56-L76), [README.md](README.md#L41-L49)

> [!TIP]
> Thresholds are dataset-calibrated, not universal laws. The `old/metrics_optimal_threshold.xlsx` and `thresholds_data_yfh_*.xlsx` files in this repo preserve the calibration data — but the README explicitly notes optimal thresholds may vary by dataset and recommends experimental validation.

## Repository Architecture

The codebase follows a **pipeline + satellite-tools** architecture: one consolidated scoring engine (`lis.py`) produces the canonical CSV, and every other tool either feeds, extends, or visualizes that output. Interactive notebooks in the root (and archived versions in `old/`) document how the metrics evolved — they are historical reference implementations, not the production path.

```mermaid
flowchart LR
    subgraph inputs ["Prediction Inputs"]
        F1["AlphaFold3<br/>(local & server layouts)"]
        F2["ColabFold /<br/>AlphaFold-Multimer"]
        F3["Boltz / Chai-1 /<br/>OpenFold3"]
        M["lis.json manifest<br/>(custom layouts)"]
    end

    subgraph core ["Core Engine"]
        LIS["lis.py CLI<br/>~3,000 lines<br/>auto-detect · zip/folder ·<br/>.gz/.xz · parallel · resumable"]
    end

    subgraph outputs ["Canonical Output"]
        CSV["*_lis_analysis.csv<br/>~45 columns:<br/>iLIS, LIS, cLIS, LIA,<br/>ipSAE, actifpTM, LIR..."]
    end

    subgraph downstream ["Downstream Tools"]
        CXC["lis_to_cxc.py<br/>ChimeraX scripts"]
        LIVIA["LIVIA web tool<br/>(browser, local-only)"]
        PANDA["pandas / notebooks<br/>statistical analysis"]
    end

    F1 --> LIS
    F2 --> LIS
    F3 --> LIS
    M --> LIS
    LIS --> CSV
    CSV --> CXC
    CSV --> LIVIA
    CSV --> PANDA
```

Sources: [lis.py](lis.py#L1-L25), [README.md](README.md#L79-L113)

## Tool Ecosystem

| Tool | Role | Input → Output | Beginner use case |
|------|------|----------------|-------------------|
| `lis.py` | **Core CLI scorer** (recommended) | Prediction folder/zip → CSV | Score any batch of predictions in one command |
| `lis_to_cxc.py` | Visualization generator | `lis.py` CSV + structures → ChimeraX `.cxc` scripts | Make paper figures from scored predictions |
| `lis_analysis_colabfold.py` | Legacy ColabFold analyzer | ColabFold PDB + JSON → metrics | Reference for older workflows |
| `seq_extract.py` | Sequence utility | ColabFold PDBs → deduplicated FASTA | Prepare FASTA inputs for new predictions |
| `tests/` | Regression suite | AF3 fixtures → pass/fail | Verify installation, understand expected behavior |
| LIVIA (external) | Interactive web tool | Drag & drop files → PAE/LIS maps + scripts | Zero-install visual exploration; runs fully in-browser |
| Notebooks (root + `old/`) | Metric evolution history | — | Trace the math from v0.1 to v0.31 |

Sources: [README.md](README.md#L149-L179), [seq_extract.py](seq_extract.py#L1-L13), [lis_to_cxc.py](lis_to_cxc.py#L1-L25), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L1-L8), [tests/test_local_af3.py](tests/test_local_af3.py#L1-L7)

The typical end-to-end workflow is deliberately simple. Score everything: `python lis.py /path/to/predictions/` (platform detection, compressed files, and resumable output are automatic). Then visualize: feed the resulting CSV to `lis_to_cxc.py` to emit one `.cxc` script per (fold, rank, model), which opens in ChimeraX with interface residues pre-colored — LIR residues in light shades, contact-filtered cLIR residues in full shades, plus an annotation panel with scores and ranks.

Sources: [README.md](README.md#L81-L113), [README.md](README.md#L157-L179), [lis_to_cxc.py](lis_to_cxc.py#L44-L49)

## Project Structure at a Glance

```
AFM-LIS/
├── lis.py                        # ★ Core CLI: scoring engine (~3,000 lines)
├── lis_to_cxc.py                 # ChimeraX script generator (~1,700 lines)
├── lis_analysis_colabfold.py     # ColabFold-specific analyzer
├── seq_extract.py                # PDB → FASTA sequence extractor
├── alphafold3_local_interaction_score.ipynb        # Current AF3 notebooks
├── alphafold3_lis_contact_v0.2.ipynb
├── alphafold_interaction_scores_..._v0.31.ipynb
├── integrated_local_interaction_score_20250514.ipynb
├── thresholds_data_yfh_lipdockq.xlsx     # Threshold calibration data
├── Figure1_FlyPredictome.svg             # iLIS schematic (shown above)
├── tests/
│   ├── test_local_af3.py                 # Regression: AF3 local output (issue #14)
│   └── make_local_af3_fixture.py         # Test fixture builder
└── old/
    ├── alphafold_interaction_scores_..._v0.1–v0.31.ipynb  # Metric evolution archive
    ├── description                        # Archive marker
    └── *.xlsx                             # Historical threshold/metrics data
```

Only three runtime dependencies are needed for the core tool: **Python ≥ 3.8, NumPy, and SciPy** — no heavyweight structural-biology stack is required (`lis_analysis_colabfold.py` is the exception, using Bio.PDB and pandas for its legacy workflow).

Sources: [lis.py](lis.py#L24-L24), [README.md](README.md#L218-L223), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L5-L8)

> [!TIP]
> The notebooks are versioned archaeology, not documentation. The filenames encode the metric's history — from `alphafold_interaction_scores_..._v0.1` (the 2024 dual-metric era, now in `old/`) through `integrated_local_interaction_score_20250514` — mirroring the LIS→iLIS evolution described in the README's "Evolution" section. Use `lis.py` for real work.

## The Broader Ecosystem

Two community resources built on this framework are worth knowing. **LIVIA** (Local Interaction Visualization and Analysis) is a browser-based companion tool: you drag & drop prediction files and it renders PAE/LIS/cLIS maps and generates ChimeraX/PyMOL scripts — entirely locally, with no data leaving your device. **FlyPredictome** applies the LIS framework at scale to *Drosophila*, currently covering over 1.5 million predicted PPIs.

Sources: [README.md](README.md#L149-L155), [README.md](README.md#L233-L237)

## Where to Go Next

The reading order below follows the documentation catalog, each step building on the last:

1. **[Quick Start](2-quick-start)** — run `lis.py` on real data in minutes.
2. **[Supported Platforms and Input Formats](3-supported-platforms-and-input-formats)** — what prediction outputs can be fed in, and how the `lis.json` manifest handles unrecognized layouts.
3. **[Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds)** — turn CSV numbers into biological calls.

When you are ready for depth, the **Scoring Concepts** track ([Why Global Metrics Fail](5-why-global-metrics-fail-on-flexible-interfaces) → [LIS and LIA](6-lis-and-lia-original-dual-metric-framework) → [iLIS](7-ilis-contact-filtered-geometric-mean) → [Companion Metrics](8-companion-metrics-ipsae-and-actifptm)) explains the mathematics, while the **CLI Pipeline Architecture** track ([From Inputs to CSV](9-from-inputs-to-csv-pipeline-overview), [Platform Auto-Detection](10-platform-auto-detection-strategies)) covers how `lis.py` works internally.
