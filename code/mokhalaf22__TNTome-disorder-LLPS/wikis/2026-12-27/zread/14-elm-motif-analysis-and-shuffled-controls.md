

This page documents how the TNTome archive extracts Eukaryotic Linear Motif (SLiM) annotations for the 15 most disordered TNTome proteins and, more importantly, how it validates them against a **composition-matched shuffled-sequence control**. The work spans both halves of the two-part pipeline: a *network tier* (`01_protein_table/`, scripts 12–14) that retrieves and tabulates ELM server output, and an *offline tier* (`02_analyses/scripts/17_motifs.py`) that computes motif densities, overlap statistics, and the shuffle-based null distribution that underpins Table 7 and Supplementary Table S1 (Section 3.6 of the paper).

The design principle throughout is **decoupling retrieval from analysis**: because `elm.eu.org` was repeatedly unavailable during the reproduction tests, every server-dependent artifact is stored in the archive, and all statistics are computed offline from those stored files.

Sources: [17_motifs.py](02_analyses/scripts/17_motifs.py#L1-L9), [SCRIPTS.md](SCRIPTS.md#L84-L115), [check_reproduction.py](check_reproduction.py#L112-L113)

## Two-Tier Pipeline Architecture

The ELM workflow is a textbook example of the repository's numbered-pipeline philosophy: fragile network operations come first and write durable artifacts; everything downstream is deterministic and offline. Script 12 queries the ELM REST endpoint once per protein, script 13 repairs gaps idempotently, script 14 assembles the publication table, and script 17 — running in Part 2 — consumes the stored server output plus locally downloaded ELM class definitions to produce the shuffled-control statistics.

```mermaid
flowchart TD
    subgraph P1["Part 1 · 01_protein_table/ — network tier"]
        A["tnt_15_extremes.csv<br/>15 most disordered proteins"] --> B["12_run_elm_analysis.py<br/>REST queries · retry · throttle"]
        B --> C["elm_results/<br/>detailed motifs + summary counts"]
        C --> D["13_recover_elm_missing.py<br/>set-difference recovery"]
        D --> C
        C --> E["14_generate_elm_table.py<br/>+ batched UniProt gene names"]
        E --> F["Table_1_ELM_Enrichment.xlsx<br/>(Table 7)"]
    end
    subgraph P2["Part 2 · 02_analyses/scripts/ — offline tier"]
        C --> G["17_motifs.py Part A<br/>density · overlap · disorder colocalisation"]
        H["elms_index.tsv<br/>353 ELM regex classes"] --> I["17_motifs.py Part B/C<br/>composition-matched shuffle control"]
        G --> J["results/motif_*.tsv<br/>+ motif_report.txt"]
        I --> J
        K["ridao_manual/MDP_MODE<br/>per-residue PPIDR"] --> G
        L["sequences/tnt_proteins.fasta"] --> I
    end
```

`check_reproduction.py` encodes this split explicitly: scripts 12–14 are classified as `network` (never executed by the harness), while `17_motifs.py` is classified as `run` (fully offline, requiring only the raw RIDAO output archive and the ELM class-definitions download).

Sources: [12_run_elm_analysis.py](01_protein_table/12_run_elm_analysis.py#L20-L34), [17_motifs.py](02_analyses/scripts/17_motifs.py#L10-L12), [check_reproduction.py](check_reproduction.py#L43-L45), [check_reproduction.py](check_reproduction.py#L112-L113)

## Stage 1: Resilient ELM Server Retrieval (Scripts 12–13)

Script 12 targets `http://elm.eu.org/start_search/{uid}.tsv` for each of the 15 most disordered proteins, selected from `tnt_15_extremes.csv` by the `Top_15_Disordered` category (with a length-sorted fallback). Its defining feature is a layered failure-handling stack, summarized below — the same "test first whether the server answers" pattern the reproduction notes attribute to the ELM and D2P2 scripts.

| Failure mode | Detection | Response | Code location |
|---|---|---|---|
| Server unreachable | Pre-flight GET to `elm.eu.org`, 30 s timeout | `SystemExit` before any file is written | [12#L13-L18](01_protein_table/12_run_elm_analysis.py#L13-L18) |
| Rate limit (HTTP 429) | Status code check | 60 s cool-down, up to 3 attempts | [12#L42-L48](01_protein_table/12_run_elm_analysis.py#L42-L48) |
| HTML page instead of TSV | `response.text` prefix check | Skip protein, keep going | [12#L50-L53](01_protein_table/12_run_elm_analysis.py#L50-L53) |
| Malformed TSV rows | `comment='#'`, `on_bad_lines='skip'` | Drop bad rows silently | [12#L56-L60](01_protein_table/12_run_elm_analysis.py#L56-L60) |
| Slow/large protein | 30 s timeout (12) / 60 s timeout (13) | Retry ×3 / report and continue | [13#L52-L60](01_protein_table/13_recover_elm_missing.py#L52-L60) |
| Protein missing after full run | Set difference vs. summary file | Fetch only missing, append to existing TSVs | [13#L31-L40](01_protein_table/13_recover_elm_missing.py#L31-L40) |

Rate-limiting courtesy is explicit: a 15-second sleep between proteins keeps the script within academic-server norms. The parser dynamically locates the ELM identifier column by matching `ELM` plus `IDENT`/`NAME` in header names — a hedge against ELM's "flexible TSV column formatting" — then counts motifs by the four-class prefix convention (`LIG`, `MOD`, `TRG`, `DOC`).

Script 13 is the idempotent repair pass: it recomputes the target set, reads `UniProt_ID` values already present in `elm_summary_counts.tsv`, and fetches *only* the set difference, appending recovered rows to both stored TSVs. Because the stored summary holds 16 rows for the 15 targets (an artefact of this append-and-rerun history), the downstream analysis defensively deduplicates identifiers with `dict.fromkeys` before aggregating.

> [!TIP]
> The data contract worth internalizing: `elm_detailed_motifs.tsv` is one row per motif *instance* with the raw ELM server flags (`is_annotated`, `is_filtered`, `taxonfilter`, …), while `elm_summary_counts.tsv` is one row per protein with the four prefix counts. Script 17 re-derives every statistic from the *detailed* file — the summary is presentation, not evidence.

Sources: [12_run_elm_analysis.py](01_protein_table/12_run_elm_analysis.py#L38-L99), [13_recover_elm_missing.py](01_protein_table/13_recover_elm_missing.py#L96-L133), [elm_detailed_motifs.tsv](01_protein_table/elm_results/elm_detailed_motifs.tsv#L1-L4), [elm_summary_counts.tsv](01_protein_table/elm_results/elm_summary_counts.tsv#L1-L6)

## Stage 1b: Publication Table Assembly (Script 14)

Script 14 converts the summary counts into `Table_1_ELM_Enrichment.xlsx` — which keeps its working name but is **Table 7 of the paper**. It makes a single batched UniProt REST query (`accession:X OR accession:Y …`) to fetch official gene names, merges each protein's `Percent_Disordered` from `tnt_15_extremes.csv`, sorts descending by disorder, and writes an auto-width-formatted Excel sheet. Two robustness details matter for maintainers: legacy column-name fallbacks (`Ligand_Binding (LIG)` vs. `Ligand_Binding_Sites (LIG)`) protect against ELM header drift, and a `CSV` fallback path activates if `openpyxl` is missing. The reproduction test confirmed a full re-run produces content identical to the stored workbook.

Sources: [14_generate_elm_table.py](01_protein_table/14_generate_elm_table.py#L16-L44), [14_generate_elm_table.py](01_protein_table/14_generate_elm_table.py#L87-L113), [SCRIPTS.md](SCRIPTS.md#L84-L115)

## Stage 2A: Motif Density and Disorder Colocalisation (17_motifs.py, Part A)

The offline analysis opens by characterizing the stored server output — 1,647 motif instances across 129 distinct classes for the 15 focus proteins — and computing, per protein, a length-normalized profile that goes well beyond raw counts:

| Metric | Definition | Analytical purpose |
|---|---|---|
| `instances_per_100_residues` | Instances ÷ length × 100 | Length-normalized density (the primary Table S1 quantity) |
| `residues_covered_pct` | Positions with ≥ 1 match, via an increment-per-interval coverage array | Sequence footprint of motif hits |
| `mean_depth_on_covered`, `max_depth` | Mean/peak overlap depth where coverage > 0 | Motif pile-up intensity |
| `instances_fully_in_disorder_pct` | Instances wholly within residues with MDP-mode PPIDR ≥ 0.5 | SLiM/IDR colocalisation |
| `instances_overlapping_another_pct` | Pairwise interval overlap count | Redundancy among hits |
| `instances_after_taxon_filter`, `experimentally_annotated` | ELM flag columns | Evidence-tier sensitivity analysis |

The disorder overlay is the methodologically interesting part: script 17 loads the per-residue RIDAO output (`ridao_manual/MDP_MODE/*.dat`, column 9) and marks an instance "fully in disorder" only if every residue of its interval clears PPIDR ≥ 0.5. The stored report shows the signature of composition-driven motif abundance: instances scale almost perfectly with length (Spearman ρ = 0.96, linear fit R² = 0.997), densities span 19.8–50.3 per 100 residues, and 347 of 1,647 instances carry the `taxonfilter`/`is_filtered` flag — which is precisely why an explicit null model, not raw counts, must carry the inferential weight.

Sources: [17_motifs.py](02_analyses/scripts/17_motifs.py#L24-L52), [motif_report.txt](02_analyses/results/motif_report.txt#L1-L26)

## Stage 2B: The Composition-Matched Shuffled-Sequence Control

This is the conceptual core of the page. The control asks: *how many regex matches would this exact amino-acid composition produce if the residues were in a random order?* The answer isolates **sequence pattern** from **amino-acid composition** — essential because short ELM regular expressions match abundantly in any compositionally biased intrinsically disordered region.

> [!TIP]
> The shuffling is a permutation of the amino-acid array (`rng.permutation` on the character sequence), not random residue sampling — composition is preserved *exactly*. Combined with the fixed seed (`np.random.default_rng(3)`), the entire "stochastic" control is deterministic and byte-reproducible, which is what allows `check_reproduction.py` to verify it offline.

The implementation compiles all 353 ELM class regexes from `elms_index.tsv` (silently skipping unparseable patterns), scans each observed sequence, then builds a null distribution per protein and derives three statistics: the ratio `observed / shuffled_mean`, a z-score, and an **add-one-corrected empirical p-value** `(Σ shuffles ≥ observed + 1) / (n + 1)` that can never reach zero. Two validation layers confirm correctness: the subset scan restricted to server-reported classes reproduces the full-class match count exactly for all 15 proteins, and the server's own instance counts correlate with the local regex scan at Pearson r = 1.000.

```mermaid
flowchart LR
    S["Observed sequence<br/>length L"] --> O["Regex scan<br/>353 ELM classes"]
    S --> P["200 permutations<br/>same composition · seed 3"]
    P --> N["Null distribution<br/>mean ± sd"]
    O --> R["Ratio = obs / mean"]
    N --> Z["z-score"]
    N --> EP["Empirical p =<br/>sum sh ≥ obs + 1 / n + 1"]
    R --> T["motif_shuffled_control_<br/>15_proteins.tsv"]
    Z --> T
    EP --> T
```

The two-tier design trades resolution for coverage, using the same seed and scan function throughout:

| Tier | Scope | Shuffles per protein | Purpose | Output |
|---|---|---|---|---|
| Focus set | 15 most disordered proteins | 200 | Fine-grained per-protein significance (p resolution 1/201 ≈ 0.005) | `motif_shuffled_control_15_proteins.tsv` |
| Genome-wide | 1,176 TNTome proteins (canonical sequences only) | 20 | Density medians by disorder class; ratio-vs-PPIDR correlation | `motif_scan_all_tntome.tsv`, `motif_scan_by_disorder_class.tsv` |

Sources: [17_motifs.py](02_analyses/scripts/17_motifs.py#L79-L111), [17_motifs.py](02_analyses/scripts/17_motifs.py#L115-L129), [motif_report.txt](02_analyses/results/motif_report.txt#L28-L43), [motif_shuffled_control_15_proteins.tsv](02_analyses/results/motif_shuffled_control_15_proteins.tsv#L1-L8)

## Stage 2C: Whole-TNTome Scan and Disorder-Class Comparison

The genome-wide tier scans every TNTome sequence, skipping accessions absent from the protein table and any sequence containing non-canonical residues (`re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+')`), yielding 1,176 proteins grouped by the four shared disorder classes (`CLASS_ORDER` in `common.py`: <10%, 10–30%, 30–50%, ≥50% PPIDR). The stored result is a strikingly flat landscape:

| Disorder class | n | Median density /100 res. | Median shuffled density | Median ratio |
|---|---|---|---|---|
| Mostly Ordered | 443 | 31.84 | 31.97 | 1.00 |
| Partially Disordered | 304 | 32.53 | 31.98 | 1.01 |
| Moderately Disordered | 174 | 33.02 | 32.49 | 1.02 |
| Highly Disordered | 255 | 32.35 | 31.70 | 1.02 |

Raw density barely distinguishes classes, but the *ratio* (observed ÷ shuffled) carries a weak yet significant positive trend with disorder: Spearman ρ = 0.081 against PPIDR (p = 5.4 × 10⁻³), while raw density correlates at only ρ = 0.061 and shuffled density is flat (ρ = 0.005). In other words, after composition is controlled, highly disordered proteins show only a marginal excess of pattern-level motif matches.

Sources: [17_motifs.py](02_analyses/scripts/17_motifs.py#L115-L139), [motif_scan_by_disorder_class.tsv](02_analyses/results/motif_scan_by_disorder_class.tsv#L1-L6), [motif_report.txt](02_analyses/results/motif_report.txt#L45-L54), [common.py](02_analyses/scripts/common.py#L25-L26)

## Interpretation: What the Controls Demonstrate

The shuffled-control results form a coherent, deliberately deflationary story. Pooled over the 15 focus proteins, observed regex matches (1,332) sit only 5% above the shuffled expectation (1,264). Individually, just **2 of 15 proteins** exceed 95% of their shuffles: MARCKSL1 (ratio 1.42, z = 3.74, empirical p ≈ 0.005) and AKAP12 (ratio 1.10, z = 2.44, p ≈ 0.01) — the latter notable for carrying 774 instances from 89 distinct classes across a 1,782-residue, 97.3%-disordered sequence. At the opposite pole, TMSB10/TMSB4X fall *below* their shuffled expectations (ratios ≈ 0.6), and the median AKAP12-class density percentile across the whole TNTome is only 64. The manuscript's Section 3.6 conclusion follows directly: motif counts in disordered proteins are dominated by length and composition, with genuine pattern-level enrichment confined to a couple of outliers.

Sources: [motif_report.txt](02_analyses/results/motif_report.txt#L27-L43), [motif_shuffled_control_15_proteins.tsv](02_analyses/results/motif_shuffled_control_15_proteins.tsv#L1-L8)

## Dependencies, Provenance, and Reproducibility

One input is deliberately **not shipped**: `external_data/elm_class_definitions/elms_index.tsv` (353 ELM classes with regular expressions, download version 1.4). `DATA_SOURCES.md` explains the licensing rationale — the file carries no license statement — and instructs users to download it from `http://elm.eu.org/elms/elms_index.tsv`. The `need()` guard in `common.py` enforces this contract at import time, aborting *before anything is written* if either the ELM index or the raw RIDAO archive is missing. Derived motif tables (`motif_*.tsv`) are included with attribution, but never the ELM regular expressions themselves.

| Input | Origin | Consumed by | Guard |
|---|---|---|---|
| `elm_results/elm_detailed_motifs.tsv` | Scripts 12/13 (ELM server, stored) | 17A, 17B | Present in archive |
| `elms_index.tsv` (353 regex classes) | Separate download from elm.eu.org | 17B, 17C | `need()` fails fast |
| `ridao_manual/MDP_MODE/*.dat` | Raw-output Zenodo archive | 17A (disorder overlay) | `need()` fails fast |
| `sequences/tnt_proteins.fasta` | Script 02 (stored) | 17B, 17C | Present in archive |
| `S1_protein_table.tsv` | Script 02 of Part 2 | 17A, 17C (Gene, PPIDR, class) | Present in archive |

Because the shuffle uses a fixed seed and every statistic is computed from stored files, the harness reruns `17_motifs.py` in a temp copy and compares outputs byte-for-byte (with 9-significant-digit numeric tolerance) — the ELM server scripts themselves are listed but never executed. During the recorded server test, `elm.eu.org` did not answer, and both 12 and 13 correctly stopped with a message and wrote nothing, validating the pre-flight guard.

> [!TIP]
> When adapting this pipeline to a new protein set, the separation of concerns pays off immediately: you only need to re-run scripts 12–14 against your new extremes file, then point script 17's Part-1 outputs at the new `elm_results/`. The shuffled control itself never touches the network — rerunning it costs seconds, not hours of rate-limited API calls.

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L45-L58), [common.py](02_analyses/scripts/common.py#L6-L23), [17_motifs.py](02_analyses/scripts/17_motifs.py#L10-L12), [check_reproduction.py](check_reproduction.py#L112-L113), [SCRIPTS.md](SCRIPTS.md#L84-L115)

## Where to Go Next

This page sits within the *Networks, Motifs, Structures* cluster: the ELM server retrieval pattern parallels the STRING retrieval on [STRING Network Analysis and Enrichment](13-string-network-analysis-and-enrichment), the AFflecto/AlphaFold consumption of these same 15 disordered proteins continues in [AlphaFold Models and AFflecto Ensembles](15-alphafold-models-and-afflecto-ensembles), and the offline-reproduction mechanics used to verify script 17 are detailed in [Reproducibility Verification Harness](16-reproducibility-verification-harness). For the path-resolution and `need()` conventions shared across Part 2 scripts, see [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions); for the licensing reasoning behind the ELM index download, see [Data Provenance and Licensing](18-data-provenance-and-licensing).