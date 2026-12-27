

This page documents how the TNTome-disorder-LLPS pipeline converts a protein ID list into protein-protein interaction (PPI) networks, hub classifications, and functional enrichment results using the STRING database (v12.0). The repository implements **two distinct STRING analysis layers**: an exploratory standalone script under `01_protein_table/` that produces the archived network statistics, and a publication-grade, version-pinned analysis suite under `02_analyses/scripts/` that powers Section 3.7 of the paper, Supplementary Tables S2/S3, and Supplementary Figure S6. Understanding the division of labor between these layers is essential before modifying or extending the network analysis.

```mermaid
flowchart TB
    subgraph L1["Layer 1 — Exploratory (01_protein_table)"]
        A[protein_ids.txt<br/>217 UniProt IDs] --> B[10_run_string_analysis.py<br/>STRINGAnalyzer class]
        B --> C[string_results/<br/>6 TSVs + report]
        C --> D[11_build_master_table.py<br/>STRING_Degree / STRING_Is_Hub columns]
    end
    subgraph L2["Layer 2 — Publication (02_analyses/scripts)"]
        E[S1_protein_table.tsv<br/>1,177 proteins + driver flags] --> F[11_string_api.py<br/>version-pinned API]
        F --> G[string_edges_full_tntome_<br/>string_edges_drivers_]
        F --> H[ppi_enrichment + enrichment<br/>vs genome & TNTome background]
        G --> I[12_network.py<br/>robustness, non-randomness,<br/>Louvain communities]
        I --> J[25_network_figure.py<br/>Supp Fig S6 sunflower layout]
        I --> K[network_full_degree_<br/>per-protein degree + community]
    end
    D -.->|hub/degree columns<br/>consumed by S1 table| E
```

Sources: [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L1-L26), [11_string_api.py](02_analyses/scripts/11_string_api.py#L1-L9), [12_network.py](02_analyses/scripts/12_network.py#L1-L4), [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L1-L11)

## Layer 1 — The Standalone STRINGAnalyzer Script

The exploratory entry point is `01_protein_table/10_run_string_analysis.py`, a self-contained script built around a `STRINGAnalyzer` class whose constructor fixes three constants: the output directory, the NCBI taxonomy ID (default `9606`, human), and the confidence score threshold (default `400`, STRING's "medium confidence" band on the 0–1000 scale; the constructor prints a low/medium/high interpretation). It targets the live API at `https://string-db.org/api` with database version `12.0` hardcoded. The script's documented pipeline is six steps: map UniProt IDs to STRING IDs, retrieve the interaction network, calculate network metrics, identify hubs, perform functional enrichment, and generate a report.

Sources: [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L40-L57), [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L16-L26)

ID mapping batches proteins in groups of 100 and POSTs each batch to `/json/get_string_ids` with `limit=1` (best match only) and `echo_query=1`, sleeping one second between batches as a rate-limit courtesy. Successful responses are collapsed into a DataFrame, columns renamed (`queryItem→query_id`, `stringId→string_id`, `preferredName→gene_name`), and persisted as `string_id_mapping.tsv`. Empty mappings cause an early warning rather than a hard failure, since the script tolerates per-batch HTTP errors and continues with whatever mapped successfully. Network retrieval then POSTs the full STRING ID list to `/json/network` with `required_score=400` and `network_type='functional'`, deduplicating nothing (this layer relies on STRING's own response shape) and saving raw edges to `string_network_edges.tsv`.

Sources: [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L67-L136), [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L138-L186)

The metrics step computes **degree centrality** by iterating over edge rows and incrementing a `defaultdict(int)` counter for both endpoints, then merges the resulting counts back with the ID mapping so each protein carries its original UniProt ID and gene name. Hub status is defined statistically rather than by a fixed cutoff: a protein is a hub when its degree is at or above the **90th percentile** of the degree distribution (`quantile(0.9)`), a threshold recomputed from the observed data on every run. Functional enrichment POSTs to `/json/enrichment` and splits results into `string_enrichment_all.tsv` and `string_enrichment_significant.tsv` (FDR < 0.05), while `identify_hubs` writes the top-decile subset to `string_hub_proteins.tsv`.

Sources: [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L188-L258), [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L236-L237), [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L260-L318), [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L320-L342)

| CLI option | Default | Meaning |
|---|---|---|
| `protein_ids` (positional) | — | File with UniProt IDs, one per line |
| `output_dir` (positional) | — | Directory created for all outputs |
| `--species` | `9606` | NCBI taxonomy ID (human) |
| `--score` | `400` | Combined-score confidence threshold, 0–1000 |

Sources: [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L406-L419)

## Archived Exploratory Results

The committed outputs in `01_protein_table/string_results/` record a run from 2026-07-02 against STRING 12.0 with threshold 400. Of the **217 proteins queried**, all 217 mapped; the resulting network contains **2,200 interactions** among 209 proteins, with mean degree 21.05, median 13, maximum 91, and exactly **21 hub proteins**. Enrichment returned 701 significant terms (FDR < 0.05), dominated by RNA binding (FDR 4.85e-71), phosphoprotein, and digestive-gland annotations — consistent with a TNTome enriched for RNA-binding condensate drivers. A mirrored copy of these outputs is preserved under `external_data/string_full_tntome_2026-01/`, decoupling later analyses from the live database.

Sources: [string_analysis_report.txt](01_protein_table/string_results/string_analysis_report.txt#L5-L22), [string_analysis_report.txt](01_protein_table/string_results/string_analysis_report.txt#L24-L38), [string_results directory](01_protein_table/string_results)

## Layer 2 — Version-Pinned Publication Retrieval

The publication layer replaces the live `string-db.org` endpoint with a **version-pinned mirror**: `11_string_api.py` accepts a version argument (default `12.0`, described as "the version of the paper") and constructs `https://version-12-0.string-db.org/api`, so reruns query the exact database state used in the manuscript; passing `current` falls back to the live API. Its docstring declares the four deliverables — the full TNTome network over all 1,177 proteins with per-channel scores, the driver network (219 predicted LLPS drivers), PPI-enrichment tests against both the genome and the TNTome as backgrounds, and functional enrichment of drivers with the mapped TNTome as the statistical background — and maps them to Section 3.7, Supplementary Tables S2/S3, and Supplementary Figure S6.

Sources: [11_string_api.py](02_analyses/scripts/11_string_api.py#L1-L21), [11_string_api.py](02_analyses/scripts/11_string_api.py#L14-L16)

Driver membership is not passed as a file but derived from the S1 protein table: `Disorder_Classification == 'Highly Disordered'` **and** `LLPS_driver == True`. The shared `post()` helper wraps every API call with production-grade resilience — four retry attempts with escalating backoff (`5×(attempt+1)` seconds), a 300-second timeout, `caller_identity='academic_analysis'`, and a one-second pause after each success — and aborts with `SystemExit` if all retries fail, ensuring partial results are never silently written. The retrieved API version is checkpointed to `string_version_{TAG}.json` before any network data is requested, creating an auditable provenance record.

Sources: [11_string_api.py](02_analyses/scripts/11_string_api.py#L18-L21), [11_string_api.py](02_analyses/scripts/11_string_api.py#L23-L40)

Mapping uses larger batches (400 identifiers joined with `\r`) and collapses duplicate UniProt entries with `drop_duplicates`, logging any unmapped IDs explicitly. Two network pulls follow at `required_score=400`, `network_type='functional'`: the **full TNTome network** among all mapped proteins and the **driver-only network**, each deduplicated on `(stringId_A, stringId_B)` and written with version-tagged filenames. The PPI-enrichment stage runs a 2×2 design — backgrounds `{genome, TNTome (via background_string_identifiers)}` × thresholds `{400, 700}` — and the functional enrichment stage passes the full TNTome STRING ID set as `background_string_identifiers`, so term over-representation is measured **relative to the TNTome**, not the genome, which materially changes the null hypothesis versus Layer 1's enrichment.

Sources: [11_string_api.py](02_analyses/scripts/11_string_api.py#L43-L62), [11_string_api.py](02_analyses/scripts/11_string_api.py#L64-L79)

| Comparison dimension | Layer 1 (`10_run_string_analysis.py`) | Layer 2 (`11_string_api.py`) |
|---|---|---|
| API endpoint | Live `string-db.org` | Version-pinned `version-12-0.string-db.org` |
| Input set | 217 protein IDs | 1,177 TNTome proteins + 219 drivers |
| Batching | 100 IDs, `\n` join | 400 IDs, `\r` join |
| Enrichment background | STRING default (genome) | Mapped TNTome STRING IDs |
| Statistical tests | Descriptive only | ppi_enrichment, Fisher exact, permutation z-scores |
| Output naming | Fixed filenames | `{TAG}` versioned filenames (`v12_0` / `current`) |

Sources: [11_string_api.py](02_analyses/scripts/11_string_api.py#L14-L21), [10_run_string_analysis.py](01_protein_table/10_run_string_analysis.py#L83-L111)

## Network Statistics, Robustness, and Non-Randomness

`12_network.py` consumes the version-tagged edge tables and builds weighted `networkx` graphs (edge weight = combined score), defining hubs identically to Layer 1 (degree > 0, top decile by quantile 0.9) but adding a determinism guard: node insertion order is sorted explicitly because "the node order must not depend on set iteration, which differs between runs." Its first analysis is a **threshold sensitivity sweep** over seven network definitions — combined score ≥ 0.4/0.7/0.9, experimental channel ≥ 0.4/0.7, experimental-or-curated-database ≥ 0.4, and the full score excluding text mining — each yielding nodes, edges, mean degree, hub count, overlap with the original hub set, top-21 overlap, Spearman degree-rank correlation, and largest-component size.

Sources: [12_network.py](02_analyses/scripts/12_network.py#L13-L21), [12_network.py](02_analyses/scripts/12_network.py#L31-L63)

The **non-randomness tests** are the statistical core. Observed driver-driver edges inside the full TNTome network are read directly from the adjacency matrix and compared against 5,000 uniformly random protein sets of the same size (fixed seed 7), then against **degree-matched** random sets constructed by sampling the same number of proteins from each degree decile (`pd.qcut` rank-based binning), controlling for the confounding effect of connectivity. Clustering coefficient and Louvain modularity are benchmarked against 100 degree-preserving `double_edge_swap` rewirings with z-score reporting. Together these answer two distinct null hypotheses — "is the driver set special, or just well-connected?" and "is the network architecture special, or an artifact of degree topology?"

Sources: [12_network.py](02_analyses/scripts/12_network.py#L66-L88), [12_network.py](02_analyses/scripts/12_network.py#L89-L100)

Community detection uses Louvain on the largest connected component of the driver network with `weight='weight'` and **seed 11 as the reported partition**. Stability is quantified by rerunning over 50 seeds and reporting modularity spread, the count of communities ≥ 5 proteins, adjusted Rand index against the reported partition, and how many proteins change assignment. Each community is described by `describe()`: size, mean PPIDR disorder, percent highly disordered, driver count, driver-hub count, dominant localization, and enriched GO terms. The GO enrichment helper runs one-sided Fisher exact tests with the community's parent graph as universe, applies Benjamini–Hochberg FDR via the shared `common.bh()` wrapper (SciPy's `false_discovery_control`), requires ≥ 5 background occurrences and ≥ 3 in-set occurrences per term, and **breaks ties by term name** so output cannot drift between runs.

Sources: [12_network.py](02_analyses/scripts/12_network.py#L148-L169), [12_network.py](02_analyses/scripts/12_network.py#L105-L129), [common.py](02_analyses/scripts/common.py#L49-L52)

The full-TNTome section contrasts driver versus non-driver degree (Mann–Whitney U), correlates degree with PPIDR across all proteins (Spearman), counts driver–driver / driver–other / other–other edges, and names the 25 most connected proteins. A targeted section dissects **TNT regulators** — tetraspanins (CD9, CD81, CD63, CD151), integrins, and cytoskeletal partners matched by a curated regex — recording each one's degree, disordered/driver/hub neighbor counts, and named driver neighbors; the tetraspanin neighborhood's highly-disordered share is tested against the genome-wide expected share with an exact binomial test, and shortest paths from each tetraspanin to every driver hub quantify network proximity. The script finishes by exporting supplement-ready edge tables with per-channel scores renamed to human-readable columns (`experimental`, `database`, `textmining`, `coexpression`, `neighborhood`, `fusion`, `cooccurrence`) and writes the full log to `network_report_{TAG}.txt`.

Sources: [12_network.py](02_analyses/scripts/12_network.py#L171-L191), [12_network.py](02_analyses/scripts/12_network.py#L193-L215), [12_network.py](02_analyses/scripts/12_network.py#L223-L230)

## The Deterministic Network Figure (Supplementary Figure S6)

`25_network_figure.py` renders the full-TNTome network using a **sunflower layout** that deliberately encodes only two variables: each of the six communities is placed on a circle as a disc whose area is proportional to its protein count, and inside each disc proteins are ordered by decreasing degree from center outward using the golden angle (`π·(3−√5)`). This means node position carries community identity and degree rank and nothing else — an explicit design choice documented in the docstring to prevent over-reading spatial patterns. The script recomputes nothing: it loads `network_full_degree_v12_0.tsv` and the v12.0 edge table produced upstream.

Sources: [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L1-L11), [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L43-L59)

The script enforces **regression assertions** against the committed results: exactly 1,160 nodes in colored communities, exactly 21 driver-network hubs, and exactly 43,731 edges — any upstream change fails loudly rather than silently distorting the figure. Rendering draws only strong between-community edges (combined score ≥ 0.7) at low alpha, scales node area with `sqrt(degree)`, rings the 21 hubs, marks tetraspanins as diamonds, and highlights predicted LLPS drivers directly linked to tetraspanins as white squares. Labels are placed in per-community columns with leader lines, and every community is named in text beside its disc — "identity does not depend on color alone" — with fixed colors (`F1` membrane/adhesion/actin, `F2` mitochondria/metabolism, `F3` RNA binding/splicing, `F4` ribosome/translation, `F5` proteasome/chaperones, `F6` chromatin) and curated hub labels (HNRNPA1, FUS, G3BP1, YBX1, NCL, NPM1). The deterministic layout is exported to `network_figure_layout.tsv` alongside 600- and 300-dpi PNGs.

Sources: [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L32-L41), [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L23-L30), [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L61-L87), [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L120-L124)

## Downstream Integration into the Master Table

Layer 1's outputs flow directly into the master integration table: `11_build_master_table.py` loads `string_network_metrics.tsv`, `string_hub_proteins.tsv`, `string_enrichment_significant.tsv`, and `string_network_edges.tsv`, then merges the metrics as `network_degree → STRING_Degree` and `is_hub → STRING_Is_Hub` onto the 1,177-row protein table via a left join (unmapped proteins become nulls). A derived boolean `STRING_Analyzed` marks proteins for which network degree exists, enabling stratified downstream comparisons. The publication layer closes the loop from the other direction: `protein_table()` in `common.py` loads the S1 table (which carries `STRING_Is_Hub`), and `12_network.py` reads `STRING_Is_Hub` back out when counting driver hubs inside tetraspanin neighborhoods — so the two layers share the hub definition but compute it on different input sets (217-protein exploratory set vs. 1,177-protein TNTome).

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L80-L102), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L149-L170), [common.py](02_analyses/scripts/common.py#L41-L46), [12_network.py](02_analyses/scripts/12_network.py#L139-L142)

## Reproducibility Engineering Patterns

Three patterns recur across the STRING layer and are worth internalizing before extension. **Version pinning** — the `version-12-0.string-db.org` mirror plus `string_version_{TAG}.json` checkpoints, with dual-output naming (`_v12_0` and `_current` files coexisting in `02_analyses/results/`) so manuscript numbers remain regenerable even as the live database evolves. **Deterministic ordering** — sorted node insertion, named tie-breaking in GO term ranking, and fixed seeds (7 for permutations, 11 for the reported Louvain partition, 0–49 for stability runs) eliminate run-to-run drift. **Regression assertions** — the figure script's exact-count checks (`1160` nodes, `43731` edges, `21` hubs) convert silent upstream drift into immediate failures.

> [!TIP]
> When rerunning the publication layer, always pass the TAG argument through consistently: `12_network.py` and `25_network_figure.py` default to `v12_0`, while `11_string_api.py` accepts the raw version string (`12.0`) and converts it. Mixing tags silently loads mismatched mapping/edge tables because all reads are keyed by filename suffix.

Sources: [11_string_api.py](02_analyses/scripts/11_string_api.py#L14-L16), [12_network.py](02_analyses/scripts/12_network.py#L46-L47), [12_network.py](02_analyses/scripts/12_network.py#L128-L129), [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L32-L41)

## Output Artifact Map

The STRING analysis produces two artifact families. Layer 1 writes fixed filenames into `01_protein_table/string_results/` (mapping, edges, metrics, hubs, all/significant enrichment, report). Layer 2 writes version-suffixed tables into `02_analyses/results/`: `string_mapping_full_tntome_*`, `string_edges_full_tntome_*`, `string_edges_drivers_*`, `string_ppi_enrichment_drivers_*`, `string_enrichment_drivers_vs_tntome_*`, plus the network-analysis derivatives (`network_thresholds_*`, `network_communities_drivers/full_*`, `network_driver_communities_per_protein_*`, `network_full_degree_*`, `network_tnt_regulators_*`, `network_report_*`), the supplement edge exports (`S_edges_driver_network_*`, `S_edges_full_tntome_network_*`), and `network_figure_layout.tsv`.

| Artifact group | Producer | Consumer | Role |
|---|---|---|---|
| `string_network_metrics.tsv` | Layer 1 | `11_build_master_table.py` | `STRING_Degree` / `STRING_Is_Hub` master columns |
| `string_edges_full_tntome_{TAG}.tsv` | `11_string_api.py` | `12_network.py`, `25_network_figure.py` | Full-TNTome weighted graph |
| `string_ppi_enrichment_drivers_{TAG}.tsv` | `11_string_api.py` | `12_network.py` (non-randomness section) | Density-vs-chance p-values |
| `network_full_degree_{TAG}.tsv` | `12_network.py` | `25_network_figure.py` | Per-protein degree + community assignment |
| `network_figure_layout.tsv` | `25_network_figure.py` | Publication | Deterministic x/y coordinates |

Sources: [11_build_master_table.py](01_protein_table/11_build_master_table.py#L149-L153), [12_network.py](02_analyses/scripts/12_network.py#L15-L21), [25_network_figure.py](02_analyses/scripts/25_network_figure.py#L32-L35)

## Where to Go Next

The driver definition consumed here (`Highly Disordered` ∧ `LLPS_driver`) is produced upstream — see [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification) and [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation). The GO background columns (`GO_BP_src`, `GO_CC_src`, `GO_MF_src`) used by the community enrichment helper originate in [Master Integration Table Construction](9-master-integration-table-construction). The version-pinning and retry patterns shown here generalize to the other API-bound scripts documented in [Network and Offline Script Separation](19-network-and-offline-script-separation), and the dual-version output convention is audited by [Reproducibility Verification Harness](16-reproducibility-verification-harness). For the motif-level counterpart to this network-level analysis, continue to [ELM Motif Analysis and Shuffled Controls](14-elm-motif-analysis-and-shuffled-controls).

> [!TIP]
> The enrichment results in the two layers are not comparable numerically: Layer 1's 701 significant terms test against STRING's default genome background, while Layer 2's driver enrichment tests against the mapped TNTome — the stricter, more meaningful comparison for "what makes drivers special within the TNTome."
