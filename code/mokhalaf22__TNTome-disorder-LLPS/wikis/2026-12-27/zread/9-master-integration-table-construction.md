

Script `11_build_master_table.py` is the terminal integration point of Part 1 of the TNTome pipeline: it merges every upstream result — RIDAO disorder metrics, D2P2 consensus disorder, FuzDrop LLPS predictions, STRING network statistics, and the source proteomics Excel — into a single 1,177-row × 43-column annotated master table, then derives classification columns, runs a ten-section statistical analysis, and exports four publication-ready artifacts. This page explains the construction mechanics: what is loaded, how the joins behave, which derived columns are computed, and how the outputs are consumed downstream.

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L1-L20), [SCRIPTS.md](SCRIPTS.md#L29)

## Architectural Role: The Pipeline's Fan-In Hub

The script sits at the confluence of the first eleven numbered steps. Scripts 01–10 each produce one focused output file; script 11 reads all of them at once and produces the unified artifact that every later stage — figures, AFflecto analysis, and the entire Part 2 control suite — depends on. It is also fully offline: every input is a stored file in the archive, so no network access is required, which makes it part of the reproduction harness that `check_reproduction.py` re-runs automatically.

```mermaid
flowchart LR
    subgraph IN["Upstream outputs (read-only)"]
        A["elife99172supp1v1.xlsx<br/>source proteomics"]
        B["protein_summary.csv<br/>1177-protein base"]
        C["results/uniprot/<br/>annotations.tsv"]
        D["ridao_summary.tsv"]
        E["d2p2_output/<br/>d2p2_summary.tsv"]
        F["fuzdrop_drivers.csv<br/>(+ errors)"]
        G["string_results/ 4 files"]
    end
    subgraph S["11_build_master_table.py"]
        L["load_all_data<br/>11 DataFrames"]
        M["build_master<br/>left joins on UniProt_ID"]
        DV["derived columns<br/>quadrants, flags, quartiles"]
        ST["run_statistics<br/>10-section report"]
        XL["write_excel<br/>4-sheet workbook"]
    end
    subgraph OUT["tables_results/"]
        T1["master_integration_table.tsv"]
        T2["master_compact.tsv"]
        X["TNTome_Master_Integration.xlsx"]
        R["statistical_report.txt"]
    end
    A --> L
    B --> L
    C --> L
    D --> L
    E --> L
    F --> L
    G --> L
    L --> M --> DV
    DV --> T1
    DV --> T2
    DV --> ST --> R
    DV --> XL --> X
```

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L1-L20), [SCRIPTS.md](SCRIPTS.md#L11), [SCRIPTS.md](SCRIPTS.md#L29)

## The Data Loading Layer: Eight Files, Eleven DataFrames

`load_all_data(proj)` reads every input into a dictionary of pandas DataFrames, printing row counts as a quick sanity check on each. Three normalization moves happen at load time: column headers are renamed to a common `UniProt_ID` join key (Excel `Entry`, RIDAO `Protein_ID`, STRING `query_id` all become `UniProt_ID`), a `Gene_Name_Primary` is extracted as the first token of UniProt's multi-gene-name field, and `fuzdrop_errors.csv` is loaded conditionally — an empty DataFrame substitutes if the file is absent, so a partially failed FuzDrop run never crashes the builder.

| # | Input path | Dict key | Content loaded | Code anchor |
|---|---|---|---|---|
| 1 | `elife99172supp1v1.xlsx` (sheet 0) | `excel` | Source proteomics incl. GO term columns | #L42-L46 |
| 2 | `protein_summary.csv` | `psum` | Base protein universe (1,177 rows) | #L48-L50 |
| 3 | `results/uniprot/annotations.tsv` | `annot` | Gene names, sequence length | #L52-L59 |
| 4 | `ridao_summary.tsv` | `ridao` | Disorder metrics, CH-CDF values | #L61-L65 |
| 5 | `d2p2_output/d2p2_summary.tsv` | `d2p2` | Consensus disorder summary | #L67-L69 |
| 6 | `fuzdrop_drivers.csv` | `fuzdrop` | pLLPS scores, driver flags | #L71-L73 |
| 7 | `fuzdrop_errors.csv` | `fuzdrop_errors` | Failure log (optional) | #L75-L78 |
| 8–11 | `string_results/*.tsv` (4 files) | `string_metrics`, `string_hubs`, `string_enrich`, `string_edges` | Degree/hub metrics, hub list, significant enrichment, edges | #L80-L102 |

Note that `string_hubs`, `string_enrich`, and `string_edges` are not merged into the table itself; they feed the statistical report (edge counts, hub lists, top enrichment terms).

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L38-L104)

## Merge Semantics: Left Joins Over a Fixed Protein Universe

`build_master(data)` starts from `protein_summary.csv` — the complete 1,177-protein universe extracted from the eLife supplementary file — and performs seven sequential `merge(..., on='UniProt_ID', how='left')` operations. This is the single most important design decision in the script: no row is ever dropped for lacking a particular analysis. A protein with no RIDAO data, no D2P2 entry, or a failed FuzDrop scrape simply carries `NaN` in those columns while remaining a first-class row of the master table. Column collisions are prevented proactively — D2P2 columns are namespaced with a `D2P2_` prefix (`D2P2_Disorder_Pct`, `D2P2_Longest_IDR`, `D2P2_Found`) and STRING columns with a `STRING_` prefix, so each predictor's identically-named statistic (e.g., percent disordered, longest IDR) survives side-by-side comparison.

> [!TIP]
> The `how='left'` join order means the master table's row count is invariant at 1,177 regardless of upstream coverage. Missing analyses are made *visible* rather than silent: the derived `FuzDrop_Analyzed` and `STRING_Analyzed` provenance flags (below) are computed directly from `notna()` on merged scores, so any consumer can distinguish "analyzed and negative" from "never analyzed" — a distinction that matters for every control comparison in Part 2.

The FuzDrop merge deserves a closer look because the input is web-scraped rather than API-generated. The merge filters to `Status == 'Success'` rows only, then maps the `is_LLPS_driver` column through both native booleans and their string equivalents (`'True'`/`'False'`), defensively normalizing whatever representation the scraped CSV happens to contain.

| Order | Merged source | Columns contributed | Pre-merge transform |
|---|---|---|---|
| 1 | `annot` | `Gene_Name_Primary`, `Gene_Names`, `Seq_Length` | Primary gene = first token of `Gene_Names` |
| 2 | `ridao` | 15 columns incl. `Mean_Disorder_MDP`, `Percent_Disordered`, `Disorder_Classification`, `dCDF`, `dCH`, `Rank_MDP` | `Protein_ID` → `UniProt_ID` |
| 3 | `d2p2` | `D2P2_Disorder_Pct`, `D2P2_Longest_IDR`, `D2P2_Length`, `D2P2_Found` | All columns prefixed `D2P2_` |
| 4 | `fuzdrop` | `pLLPS_Score`, `is_LLPS_driver` | Success rows only; boolean coercion |
| 5 | `string_metrics` | `STRING_Degree`, `STRING_Is_Hub` | `query_id` → `UniProt_ID`, prefix `STRING_` |
| 6 | `excel` | `GO_BP`, `GO_CC`, `GO_MF` | Long UniProt GO headers shortened |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L110-L165), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L141-L147)

## Derived Metrics: Flags, Quartiles, and Compartments

Beyond raw merges, the builder computes three families of derived columns directly on the merged frame. **Provenance flags** mark analysis coverage (`FuzDrop_Analyzed`, `STRING_Analyzed`, `Is_Highly_Disordered`). **Abundance features** transform the raw proteomics values: `Log10_iBAQ` (with zeros mapped to `NaN` to avoid a negative-infinity artifact) and `iBAQ_Quartile`, a `pd.qcut` binning into `Q1_Low`–`Q4_High` used later for the Kruskal–Wallis test across abundance strata. **Compartment flags** are substring matches over the `GO_CC` string — six booleans (`Is_Membrane`, `Is_Nuclear`, `Is_Cytoskeletal`, `Is_Exosome`, `Is_Ribosomal`, `Is_Mitochondrial`) with case-insensitive regex like `cytoskeleton|actin|microtubule`. This is deliberately lightweight: a boolean per broad compartment, sufficient for the Fisher's exact enrichment test in the statistical report, without importing a full ontology expansion.

| Derived column | Construction rule | Purpose |
|---|---|---|
| `Is_Highly_Disordered` | `Disorder_Classification == 'Highly Disordered'` | Boolean shortcut for the ≥50% disorder class |
| `FuzDrop_Analyzed` / `STRING_Analyzed` | `notna()` on merged score columns | Provenance: analyzed vs. never attempted |
| `Log10_iBAQ` | `np.log10` with zeros → `NaN` | Scale-safe abundance for correlations |
| `iBAQ_Quartile` | `pd.qcut(q=4)` into Q1_Low…Q4_High | Stratification for Kruskal–Wallis |
| `Is_Membrane` … `Is_Mitochondrial` | case-insensitive substring over `GO_CC` | Compartment enrichment denominators |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L167-L183)

## CH-CDF Quadrant Classification

The final derived column classifies each protein into the CH-CDF plot quadrant, the classification scheme whose disorder-scoring background is covered in [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification). The implementation shows a careful `NaN`-handling pattern: the frame is first filtered to rows where both `dCDF` and `dCH` are present, `np.select` assigns quadrant labels only within that `valid` subset, and the result is re-joined with `how='left'`. Proteins lacking CH-CDF values end up as `NaN` rather than being coerced into a quadrant — which keeps the quadrant distribution denominators honest in the statistical report.

| Condition (`dCDF`, `dCH`) | Label | Interpretation |
|---|---|---|
| `dCDF < 0` and `dCH > 0` | `Q1_Disordered` | Negative CDF + positive CH: strong disorder signal |
| `dCDF < 0` and `dCH ≤ 0` | `Q2_Mixed` | Negative CDF, non-positive CH |
| `dCDF ≥ 0` and `dCH ≤ 0` | `Q3_Ordered` | Both signals indicate order |
| `dCDF ≥ 0` and `dCH > 0` | `Q4_Unusual` | Positive CDF + positive CH: contradictory signals |
| either value missing | `NaN` | Excluded from quadrant statistics |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L185-L195)

## The Statistical Harness: Ten-Section Publication Report

`run_statistics(master, data, out_dir)` accumulates report lines in a list and writes them to `statistical_report.txt` as plain text — a format chosen so the file is diff-friendly under the reproduction harness and readable without Excel. The ten sections map onto specific SciPy routines: concordance between the two disorder predictors uses `pearsonr`, `spearmanr`, and mean absolute deviation; disorder-vs-abundance adds a `kruskal` test across the four iBAQ quartiles; hub-vs-non-hub contrasts use `mannwhitneyu`; and compartment enrichment of LLPS drivers builds 2×2 contingency tables per compartment flag for `fisher_exact` with odds ratios. The report closes with two curated views: the top five most-significant STRING enrichment terms per category (Process, Function, Component, KEGG), drawn from the enrichment file loaded at startup, and a status lookup for eight manually-selected key TNT membrane and structural proteins (CD9, CD81, CD63, CD151, MYH10, CDH2, ACTG1, ERp29).

| Section | Content | Statistical method |
|---|---|---|
| 1 | Dataset overview counts | Row/column coverage tallies |
| 2 | Disorder class distribution | Frequencies, mean/median/IQR |
| 3 | RIDAO vs D2P2 concordance | Pearson r, Spearman ρ, MAD |
| 4 | Disorder vs abundance | Pearson/Spearman, Kruskal–Wallis by quartile |
| 5 | LLPS driver vs non-driver | Group stats, Spearman vs disorder/length/abundance |
| 6 | PPI network | Mann–Whitney U, degree correlations |
| 7 | Compartment enrichment of drivers | Fisher's exact, odds ratios |
| 8 | CH-CDF quadrant distribution | Frequencies over classified rows |
| 9 | Top enriched terms (FDR < 0.05) | Top-5 per STRING category |
| 10 | Key TNT proteins status | 8 hard-coded UniProt IDs |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L201-L400)

## Excel Workbook: A Four-Sheet Formatted Deliverable

`write_excel(master, out_dir)` builds `TNTome_Master_Integration.xlsx` with openpyxl, applying a shared `_write_sheet` helper that handles the pandas-to-Excel type friction explicitly: `NaN` becomes an empty cell, NumPy floats round to four decimals, NumPy integers coerce to native `int`, and booleans stringify. Every sheet gets a colored header row, frozen top row, auto-filter across the full range, and column widths sampled from the first fifty rows. The four sheets are progressively narrower views of the same master frame: the full compact view, the LLPS drivers sorted by descending pLLPS score, the network hubs sorted by descending degree, and a human-readable statistical summary. One detail worth knowing before you trust Sheet 4 blindly: the "KEY CORRELATIONS" block embeds hard-coded result strings (e.g., RIDAO vs D2P2 Spearman ρ = 0.8425) — it is a publication snapshot of the recorded run, not a live recomputation, whereas the plain-text `statistical_report.txt` is always computed fresh from the data in memory.

| Sheet | Header color | Content | Selection rule |
|---|---|---|---|
| `Master_Table` | Blue | 26 compact columns | All 1,177 proteins |
| `LLPS_Drivers` | Green | 15 columns | `is_LLPS_driver == True`, sorted by pLLPS ↓ |
| `Hub_Proteins` | Orange | 8 columns | `STRING_Is_Hub == True`, sorted by degree ↓ |
| `Statistical_Summary` | — | Key counts + correlation snapshot | Hard-coded headline numbers |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L403-L528)

## CLI Contract, Outputs, and Downstream Consumers

The `main()` entry point defines two arguments: `--project_dir` (default `.`, the root holding all pipeline outputs) and `--out_dir` (default `tables_results/`). Execution is strictly sequential — load, build, write both TSVs, run statistics, write the workbook — so a failure in any stage aborts before partial artifacts are produced. The full TSV carries all 43 columns; `master_compact.tsv` projects 20 key columns for quick inspection. All four artifacts are verified present in the archive under `01_protein_table/tables_results/`, together with the STRING enrichment tables produced later by script 15.

The master table is the single hand-off point between Part 1 and everything that follows. Within Part 1, script 18 reads it to compute AFflecto radius-of-gyration metrics and script 19 draws eleven manuscript figures from it — see [AlphaFold Models and AFflecto Ensembles](15-alphafold-models-and-afflecto-ensembles). In Part 2, the U2OS control fetch is the first script in the chain and takes the master table as its entry input — see [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching). This one-table contract is why the row-universe invariant matters: every downstream analysis assumes the 1,177-protein frame, enriched with `NaN` rather than filtered.

| Artifact | Content | Key consumers |
|---|---|---|
| `master_integration_table.tsv` | Full 1,177 × 43 table | Scripts 18, 19; `02_analyses/scripts/01` |
| `master_compact.tsv` | 20-column projection | Quick inspection |
| `TNTome_Master_Integration.xlsx` | 4-sheet formatted workbook | Human review, manuscript tables |
| `statistical_report.txt` | Fresh 10-section statistics | Reproduction diffing |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L531-L579), [SCRIPTS.md](SCRIPTS.md#L34-L37), [SCRIPTS.md](SCRIPTS.md#L40-L47)

## Where to Go Next

To understand the provenance of the columns this script merges, read the upstream pages in order: [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification) (RIDAO parsing and the `ridao_summary.tsv` format), [D2P2 Consensus and Missing Recovery](7-d2p2-consensus-and-missing-recovery), and [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation) (why `fuzdrop_errors.csv` exists at all). For what happens to the master table afterward, continue to [STRING Network Analysis and Enrichment](13-string-network-analysis-and-enrichment), then [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching), and finally [Reproducibility Verification Harness](16-reproducibility-verification-harness) to see how the offline rebuild of this table is verified against the stored artifacts.