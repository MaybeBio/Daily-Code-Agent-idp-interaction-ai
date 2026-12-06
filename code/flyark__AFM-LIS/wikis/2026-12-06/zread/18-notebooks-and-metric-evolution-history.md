

This page documents the Jupyter notebook layer of AFM-LIS — five working notebooks at the repository root and ten archived snapshots in `old/` — and reconstructs how the Local Interaction Score framework evolved from raw PAE statistics (February 2024) to the single-metric iLIS formulation (2025). For intermediate developers, this history matters practically: the notebooks define the exact metric vocabulary and cutoff conventions that the production CLI inherits, and the archived versions explain why older CSVs or published thresholds may not match current output.

## Why the Notebooks Exist: The Research-Prototype Layer

The repository follows a deliberate two-track architecture. The notebooks are interactive, cell-by-cell research instruments: they mount Google Drive, parse a single prediction folder, print per-protein statistics, and plot PAE matrices — optimized for exploratory analysis of one complex at a time. The Python scripts (`lis.py`, `lis_analysis_colabfold.py`) are the production descendants of that exploration, built for batch processing across hundreds of folders. Two of the root notebooks are Colab-ready (they embed `colab.research.google.com` badges and Google Drive mount cells), signaling their role as the public, zero-install entry point for the community ([alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb#L26), [alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb#L26), [alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb#L80-L103)).

The README's own framing confirms this split: the CLI is labeled "Recommended for batch analysis" while the notebooks remain the reference implementations of the math. Understanding the notebook history therefore means understanding both *why* the metrics changed and *which* metric generation any given notebook computes. The README's "Evolution from LIS to iLIS" section is the narrative backbone of this page ([README.md](README.md#L25-L49), [README.md](README.md#L79-L113)).

## The Metric Vocabulary: Three Verifiable Generations

Every notebook header defines its metric vocabulary, and comparing these headers across versions reveals three distinct generations. Generation 1 is the original 2024 dual-metric system: **LIA** counts PAE cells below the cutoff "regardless of distance," and **LIS** averages inverse-scaled PAE (0–1) within that area — a score/area pair that must be interpreted together ([alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb#L44-L70)). Generation 2 adds the contact-filtered family: **cLIA/cLIS/cLIR** restrict the same computations to residue pairs that are also within physical contact distance — visible in the frozen `v0.15` Colab notebook, which lists exactly six metrics and no iLIS ([alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb#L43-L63)). Generation 3 collapses the pair into one number: **iLIS = √(LIS × cLIS)**, explicitly annotated "(Updated in v0.2)" in the current notebook ([alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb#L52-L56)).

| Metric | Definition | Generation | First appears |
|---|---|---|---|
| LIA | # PAE cells < 12 Å cutoff, distance-agnostic | 1 — dual metric | original 2024 framework |
| LIS | mean inverse-scaled PAE (0–1) within LIA | 1 — dual metric | original 2024 framework |
| LIR | residue count within LIA | 1 | original 2024 framework |
| cLIA | LIA cells restricted to ≤ 8 Å contact interface | 2 — contact filter | contact lineage (v0.14/v0.15) |
| cLIS | mean inverse-scaled PAE within cLIA | 2 — contact filter | contact lineage (v0.14/v0.15) |
| cLIR | residue count within cLIA | 2 — contact filter | contact lineage (v0.14/v0.15) |
| iLIS | √(LIS × cLIS) | 3 — integrated | `alphafold3_lis_contact_v0.2.ipynb` (2025/03/14) |
| LIR/cLIR indices | residue coordinate lists per chain | 3 — integrated | v0.2 |

Sources: [alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb#L44-L70), [alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb#L43-L63), [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L7-L12)

```mermaid
flowchart LR
    G0["Gen 0 (Feb 2024)<br/>raw thresholded-PAE counts<br/>and regional PAE means"] --> G1["Gen 1: LIS + LIA<br/>inverse-scaled PAE mean (LIS)<br/>PAE lt 12 Angstrom cell count (LIA)<br/>interpreted as a pair"]
    G1 --> G2["Gen 2: contact filter<br/>LIA intersect 8 Angstrom contacts<br/>yields cLIA, cLIS, cLIR"]
    G2 --> G3["Gen 3: iLIS<br/>geometric mean sqrt(LIS x cLIS)<br/>single robust score"]
```

> [!TIP]
> The geometric mean is not cosmetic: since cLIS ∈ [0, 1], a prediction with zero confidently-contacted residue pairs forces cLIS = 0 and therefore iLIS = 0, eliminating the "confident but non-contacting" false-positive class that the 2024 framework could only catch with the second LIA gate ([README.md](README.md#L41-L49)).

## Two Parallel Lineages: ColabFold/Multimer and AlphaFold3

The version history splits into two branches that evolved in parallel, each with its own input format. The **ColabFold/AlphaFold-Multimer branch** starts with `old/alphafold_interaction_scores_github_20240209.ipynb`, whose header states it is "designed for ColabFold-derived outputs (json and pdb files)" and already imports `multiprocessing.Pool` — a batch mindset from day one ([old/alphafold_interaction_scores_github_20240209.ipynb](old/alphafold_interaction_scores_github_20240209.ipynb#L9-L22)). This is Generation 0: it computes raw counts of thresholded PAE cells per region and regional PAE means, but has not yet named anything LIS or LIA ([old/alphafold_interaction_scores_github_20240209.ipynb](old/alphafold_interaction_scores_github_20240209.ipynb#L76-L94)). The **AlphaFold3 branch** runs from archived `alphafold3_lis_v0.11`/`v0.12` snapshots through the contact versions `v0.14`/`v0.15` (May 2024) to `v0.2` (March 2025), preserved as frozen snapshots in `old/` ([old/description](old/description#L1)).

```mermaid
flowchart TD
    subgraph CF["ColabFold / AlphaFold-Multimer branch (2024)"]
        GH1["github_20240209<br/>raw PAE stats, JSON input"] --> GH2["github_20240421"]
        GH2 --> MV["multimer v0.1 to v0.3<br/>archived in old/"]
        MV --> M31["multimer v0.31 (current)<br/>pkl input, LIS/LIA gate, Excel export"]
    end
    subgraph AF3["AlphaFold3 branch (2024-2025)"]
        A11["lis v0.11 / v0.12<br/>archived"] --> A14["lis_contact v0.14<br/>archived"]
        A14 --> A15["lis_contact v0.15 (2024/05/17)<br/>CSV saving added"]
        A15 --> A2["lis_contact v0.2 (2025/03/14)<br/>iLIS + LIR/cLIR indices"]
    end
    M31 --> CLI["lis.py CLI pipeline"]
    A2 --> CUR["alphafold3_local_interaction_score.ipynb<br/>current Colab notebook"]
    A15 --> FROZEN["..._v0.15.ipynb<br/>frozen pre-iLIS Colab"]
    A2 --> INT["integrated_local_interaction_score_<br/>20250514.ipynb"]
    CUR --> CLI
    INT --> CLI
```

Sources: [old/alphafold_interaction_scores_github_20240209.ipynb](old/alphafold_interaction_scores_github_20240209.ipynb#L9-L10), [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L7-L12), [old/description](old/description#L1)

## The AlphaFold3 Update Log: What v0.15 and v0.2 Changed

The `alphafold3_lis_contact_v0.2.ipynb` notebook opens with an explicit changelog, which is the most reliable chronological record in the repository. It documents two dated milestones: **v0.15 (2024/05/17)** "allows saving result csv in alphafold output folder" as `{folder_name}_lis_analysis.csv` — the notebook origin of the CSV-output convention that `lis.py` later industrialized — and **v0.2 (2025/03/14)**, which "added integrated LIS, LIR_indices and cLIR indices" ([alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L7-L12)). The same cell pins the tested environment (json 2.0.9, numpy 1.24.3, matplotlib 3.8.0, BioPython 1.78, VSCode on macOS 15), useful for reproducing the notebook's numerical behavior ([alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L14-L21)).

The v0.2 code itself shows two structurally important additions. First, `transform_pae_matrix` implements the canonical inverse scaling — PAE 0 maps to score 1, PAE at the cutoff maps to 0, and anything above the cutoff is clamped to 0 — which is the exact LIS foundation reused everywhere in the framework ([alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L74-L83)). Second, `calculate_mean_lis` generalizes beyond two chains: it builds an N×N mean-LIS matrix by iterating cumulative subunit lengths, meaning v0.2 is the first notebook prepared for higher-order complexes, not just A/B pairs ([alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L85-L111)). The contact layer comes from `calculate_contact_map`, which reads mmCIF `ATOM` lines and keeps CB atoms (CA for glycine) at the default 8 Å threshold ([alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L113-L120)).

Sources: [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L7-L21), [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L74-L120)

## The AlphaFold-Multimer Lineage: v0.31 Anatomy

The current multimer notebook (`alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb`) is the living representative of Generation 1 and documents its own input-format history in header comments: it loads `iptm`, `ptm`, and `plddt` from `.pkl` files, and since **2024/03/28** it reads the PAE matrix itself from the pickle — with the older JSON-loading lines explicitly commented out and disabled ([alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L9-L12), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L90-L99)). Its driver function `process_alphafold_output` sweeps a full AlphaFold-Multimer run — 5 models × 5 recycling iterations — and takes the 2024 framework's decision gates directly as parameters: `pae_cutoff=12.0`, `lis_threshold=0.203`, `lia_threshold=3432.0` ([alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L41-L54), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L250-L259)).

Two outputs of this notebook are historically significant. The per-prediction `pd.Series` emits the Generation-1 column set — `LIS`, `LIA`, `ipTM`, a composite `Confidence` of `0.8·ipTM + 0.2·pTM`, `pTM`, `pLDDT`, plus model/recycle provenance — and rows are then filtered by the LIS/LIA dual gate ([alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L206-L228)). The notebook also *embeds* the original optimal-threshold benchmark table as a DataFrame — Average LIS 0.0734 / Best LIS 0.203 / Average LIA 1610.4 / Best LIA 3432, alongside ipTM, Confidence, pDockQ, and pDockQ² baselines with Specificity, Sensitivity, AUC, and Youden's Index — and exports everything to a three-sheet Excel file (`Positive_PPI`, `Total_Prediction`, `Optimal Thresholds`) ([alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L231-L238), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L268-L291)).

> [!TIP]
> The `Confidence = 0.8·ipTM + 0.2·pTM` column is a fossil of the 2024 ranking convention, kept alongside modern metrics for comparability with earlier FlyPredictome results; if you are reproducing older analyses, this — not raw ipTM — is the score those runs ranked by ([alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L206-L220)).

Sources: [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L9-L12), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L206-L259), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L268-L291)

## The Root Notebooks Today: A Four-Entry Inventory

The repository root holds five notebooks, each occupying a distinct role rather than being redundant copies. The table below maps them to their input platform, metric generation, and maintenance status — all verifiable from their headers and docstrings.

| Notebook | Input format | Metric generation | Interface | Status |
|---|---|---|---|---|
| `alphafold3_local_interaction_score.ipynb` | AlphaFold3 JSON + CIF | 3 (iLIS + indices) | Colab badge | **current** AF3 walkthrough |
| `alphafold3_local_interaction_score_v0.15.ipynb` | AlphaFold3 | 2 (c-metrics, no iLIS) | Colab badge + Drive mount | frozen pre-iLIS reference |
| `alphafold3_lis_contact_v0.2.ipynb` | AlphaFold3 CIF + JSON | 3 (iLIS + N-subunit matrix) | local/VSCode | current source of the Colab notebook |
| `alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb` | AF-Multimer PDB + pkl | 1 (LIS + LIA dual gate) | local | current AF2/Multimer workflow |
| `integrated_local_interaction_score_20250514.ipynb` | PDB + PAE JSON | 3 (iLIS) | local, function library | reusable computation module |

Sources: [alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb#L32-L37), [alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb#L32-L37), [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L7-L12), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L9-L12), [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L279-L299)

The "based on" chain is explicit and self-documenting: the current Colab notebook states "The current note is based on alphafold3_lis_contact_v0.2.ipynb," while the frozen v0.15 Colab notebook points back to `alphafold3_lis_contact_v0.15.ipynb` — so any auditor can walk the lineage without git history ([alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb#L32-L37), [alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb#L32-L37)). Both AF3 Colab notebooks also enforce the directional-averaging convention — results for P1→P2 and P2→P1 are averaged — which carries into every downstream CSV ([alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb#L58-L60)).

## The Integrated Notebook: iLIS Math in Standalone Form

`integrated_local_interaction_score_20250514.ipynb` is architecturally different from the walkthrough notebooks: it is a self-contained function library with inline dated annotations, functioning as the bridge between notebook prototyping and the `lis.py` module structure. Its pipeline composes small, single-purpose functions — `create_structure_interaction_map` builds a binary contact map from the first two PDB chains using CB atoms (CA fallback) at 8 Å, and `load_pae_data` validates that the JSON contains all four required keys (`plddt`, `ptm`, `iptm`, `pae`) before parsing ([integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L20-L57), [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L125-L143)).

The Generation-3 integration happens in two cooperating functions. `calculate_interaction_areas` thresholds the PAE at the cutoff, slices the off-diagonal AB/BA blocks, pads the 8 Å interaction map up to the PAE token dimensions, and intersects both to produce the contact maps ([integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L146-L167)). Then `calculate_pae_values` averages PAE within LIA and contact regions (defaulting to the cutoff when a region is empty — a deliberate pessimistic choice), and `calculate_inversed_pae` applies the `1 − PAE/cutoff` scaling to yield LIS and cLIS components ([integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L179-L197)). The result row assembles the full Generation-3 column set, with the headline `'integrated Local Interaction Score (Interface)'` computed exactly as `np.sqrt(inversed_mean_domain_pae_both * inversed_mean_contact_pae_both)` ([integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L279-L299)).

The file also preserves its own debugging archaeology through dated inline comments — a `2024/05/25` guard that skips predictions with missing PDB/PAE files, and a `2024/10/24` fix adding `+1` to residue indices to switch from 0-based numpy to 1-based residue numbering ([integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L207), [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L235-L240)). Note that its filename parser still expects the legacy ColabFold naming (`protein1___protein2_unrelaxed_rank_00...`), a constraint that `lis.py`'s platform auto-detection later removed ([integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L242-L258)).

![Figure1_FlyPredictome](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

Sources: [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L20-L167), [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L179-L299), [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L207-L258)

## The old/ Archive and Threshold Calibration Artifacts

The `old/` directory is a deliberate time capsule: ten notebooks plus a two-line `description` file that reads simply "old files" — a minimal provenance marker rather than documentation ([old/description](old/description#L1)). The archive preserves every generation: the two dated GitHub snapshots (2024/02/09, 2024/04/21) of the ColabFold-era analysis, multimer iterations v0.1 through v0.3, and the AF3 progression v0.11 → v0.12 → contact v0.14 → contact v0.15, alongside a previous copy of `alphafold3_local_interaction_score.ipynb`. For developers, this archive's value is **behavioral archaeology**: if an older publication or collaborator dataset was produced with a v0.x notebook, the exact code that generated those numbers is still here.

Alongside the notebooks sit the threshold calibration spreadsheets that justify the cutoffs quoted in every README and notebook: `old/metrics_optimal_threshold.xlsx` (the benchmark table also embedded in the multimer v0.31 notebook), `old/thresholds_data_yfh_keep_iLIS.xlsx` (iLIS-era calibration), and the root-level `thresholds_data_yfh_lipdockq.xlsx` (newest calibration). The embedded DataFrame in v0.31 shows precisely what these files contain per metric — Optimal Threshold, Specificity, Sensitivity, AUC, and Youden's Index — which is the statistical evidence chain behind the "Best LIS ≥ 0.203 AND Best LIA ≥ 3432" decision rule ([alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L231-L238), [README.md](README.md#L68-L76)).

| Archive artifact | Content type | Role in the history |
|---|---|---|
| `alphafold_interaction_scores_github_20240209.ipynb` | notebook | Gen 0 raw PAE statistics, ColabFold JSON input |
| `alphafold_interaction_scores_github_20240421.ipynb` | notebook | second dated snapshot of Gen 0 |
| `alphafold_interaction_scores_..._v0.1/v0.2/v0.3.ipynb` | notebooks | Gen 1 dual-metric iterations |
| `alphafold3_lis_v0.11.ipynb`, `v0.12.ipynb` | notebooks | earliest AF3 LIS snapshots |
| `alphafold3_lis_contact_v0.14.ipynb`, `v0.15.ipynb` | notebooks | Gen 2 contact-filtered predecessors |
| `alphafold3_local_interaction_score.ipynb` | notebook | previous Colab copy |
| `description` | text | archive marker ("old files") |
| `metrics_optimal_threshold.xlsx` | spreadsheet | 2024 framework threshold benchmark |
| `thresholds_data_yfh_keep_iLIS.xlsx` | spreadsheet | iLIS threshold calibration |
| `thresholds_data_yfh_lipdockq.xlsx` (root) | spreadsheet | newest threshold calibration |

Sources: [old/description](old/description#L1), [old/alphafold_interaction_scores_github_20240209.ipynb](old/alphafold_interaction_scores_github_20240209.ipynb#L9-L22), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb#L231-L238)

## From Notebooks to lis.py: What Actually Changed

The evolution from notebook to CLI is a story of removing the constraints that the notebooks tolerated. The comparison below contrasts the two paradigms using only behaviors verifiable in the examined code and the README.

| Dimension | Notebook layer | `lis.py` CLI |
|---|---|---|
| Execution model | manual cell-by-cell, interactive plots | single command, headless |
| Input layouts | fixed per notebook (AF3 JSON+CIF, AF2 pkl, legacy `___` naming) | auto-detects 6+ platforms, zip/gz/xz, manifest escape hatch |
| Batch scope | one folder / one complex per run | recursive folder trees, parallel `--workers` |
| Output | CSV in AF output folder (v0.15+) or 3-sheet Excel | incremental, resumable CSV |
| Failure handling | print-and-skip guards (2024/05/25) | error logging with `-v` verbosity |
| Metric generation | all three generations, by notebook | current Generation 3 |

Sources: [README.md](README.md#L79-L113), [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L7-L12), [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L235-L258)

The mathematical core, however, did not change during this migration — and that is the key insight for auditing. The inverse-PAE transform, the 12 Å PAE cutoff, the 8 Å contact distance, and the iLIS geometric mean in `lis.py` are the same operations you can trace to `transform_pae_matrix` in v0.2 and `calculate_inversed_pae` in the integrated notebook. The notebooks therefore remain the authoritative reference implementations: when in doubt about what a CLI output column means, reading the corresponding notebook function is the ground truth. For the column-by-column mapping, see [CSV Output Column Reference](17-csv-output-column-reference).

```mermaid
flowchart LR
    NB["Notebook layer<br/>prototype + reference math"] -->|same transform,<br/>cutoffs, iLIS formula| CLI["lis.py<br/>auto-detect, parallel, resumable"]
    NB -->|v0.15 CSV convention| CSV["incremental CSV output"]
    NB -->|threshold xlsx| THR["README thresholds<br/>iLIS ge 0.223 / LIS+LIA gates"]
    CLI --> CSV
```

Sources: [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb#L74-L83), [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb#L190-L197), [README.md](README.md#L56-L76)

## Recommended Reading Path

To continue from this history into practice, the natural progression is: first, the conceptual foundations — [Why Global Metrics Fail on Flexible Interfaces](5-why-global-metrics-fail-on-flexible-interfaces), then the formal definitions of both generations in [LIS and LIA: Original Dual-Metric Framework](6-lis-and-lia-original-dual-metric-framework) and [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean), with threshold interpretation in [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds). Next, see how the notebook math was productionized in [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview) and its column semantics in [CSV Output Column Reference](17-csv-output-column-reference). Finally, the modern verification layer that replaces notebook eyeballing lives in [Testing with AF3 Fixtures](19-testing-with-af3-fixtures), and turning per-residue indices (a v0.2 innovation) into visualizations is covered in [ChimeraX Visualization Script Generation](16-chimerax-visualization-script-generation).