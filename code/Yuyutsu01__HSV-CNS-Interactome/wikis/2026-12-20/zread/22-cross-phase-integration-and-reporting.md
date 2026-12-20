

This page documents **Phase 6** — the terminal aggregation layer of the HSV-CNS-Interactome pipeline. Implemented entirely in a single module, [phase6_integration.py](phase6/phase6_integration.py#L1-L10), Phase 6 performs no new scientific computation; instead it fans in every artifact produced by Phases 1–5, joins them on a shared protein key, normalizes hypothesis verdicts into a uniform reporting schema, synthesizes narrative findings, and emits both machine-readable (JSON/CSV) and publication-ready (composite PNG) outputs. For readers arriving from the statistics pages, this is where the raw test results from [Statistical Hypothesis Testing](20-statistical-hypothesis-testing) and [Post-Hoc Power Simulation](21-post-hoc-power-simulation) are distilled into reportable summaries; for the downstream story of how these outputs feed the paper, continue to [Publication Figures and Manuscript](23-publication-figures-and-manuscript).

Sources: [phase6_integration.py](phase6/phase6_integration.py#L1-L10)

## Architectural Role: The Pipeline's Fan-In Termination

The six-phase pipeline follows a linear relay — each phase writes results that the next phase consumes — but only Phase 6 reads from *all* predecessors simultaneously. Its module docstring declares six deliverables: the cross-phase integration matrix, a publication Table 1, a hypothesis summary, a key-findings synthesis, supplementary data compilation, and composite figures. This makes Phase 6 the single **integration seam** of the project: every naming convention, schema drift, and format inconsistency from upstream phases surfaces here and must be reconciled.

```mermaid
flowchart LR
    subgraph UP["Upstream Phase Artifacts"]
        P1["Phase 1<br/>disorder_summary_v3.json<br/>cider_charge_patterning.json<br/>phase1_complete_summary.json"]
        P2["Phase 2<br/>slim_hits_expanded.csv<br/>slim_hits_high_confidence.csv<br/>conservation_analysis.json<br/>phase2_complete_summary.json"]
        P3["Phase 3<br/>slim_exposure_estimates.csv<br/>phase3_structural_summary.json"]
        P4["Phase 4<br/>hypothesis_test_h1_expanded.json<br/>heat_diffusion_perturbation.json<br/>community_detection.json<br/>phase4_complete_summary.json"]
        P5["Phase 5<br/>switch_candidates.csv<br/>hypothesis_h2_switches.json<br/>hypothesis_h3_cns_switches.json<br/>phase5_summary.json"]
    end
    LOAD["load_all_data()<br/>single in-memory dict"]
    subgraph GEN["Generators"]
        T1["build_table1()"]
        HS["build_hypothesis_summary()"]
        KF["build_key_findings()"]
        IM["inline integration matrix"]
        F1["plot_figure1_overview()"]
        F2["plot_figure2_interactome()"]
    end
    subgraph OUT["phase6/results/ + phase6/plots/"]
        O1["table1_protein_summary.csv"]
        O2["hypothesis_summary.json"]
        O3["key_findings.json"]
        O4["cross_phase_integration.csv"]
        O5["final_project_summary.json"]
        O6["figure1_overview.png<br/>figure2_interactome_hypotheses.png"]
    end
    P1 --> LOAD
    P2 --> LOAD
    P3 --> LOAD
    P4 --> LOAD
    P5 --> LOAD
    LOAD --> T1 & HS & KF & IM & F1 & F2
    T1 --> O1
    HS --> O2
    KF --> O3
    IM --> O4
    F1 & F2 --> O6
    IM & T1 & HS & KF --> O5
```

Sources: [phase6_integration.py](phase6/phase6_integration.py#L35-L90), [phase6_integration.py](phase6/phase6_integration.py#L480-L617)

## The Ingestion Contract: `load_all_data()`

The entry point is `load_all_data()` ([phase6_integration.py](phase6/phase6_integration.py#L35-L90)), which populates a single `data` dictionary with **14 upstream artifacts** spanning two formats. JSON summaries (phase rollups, hypothesis results, perturbation maps, community detections) are loaded as nested dicts; tabular hit-level data (SLiM hits, exposure estimates, switch candidates) is loaded as pandas DataFrames. Every downstream generator performs row-filtered joins using the pattern `df[df["protein"] == protein]`, meaning the bare protein name string — e.g., `"ICP34.5"`, `"US3"`, `"pUL37"` — is the de facto primary key across the entire project.

| # | Source Phase | Artifact | Format | Join Semantics |
|---|---|---|---|---|
| 1 | Phase 1 | `phase1_complete_summary.json` | JSON dict | Phase rollup reference |
| 2 | Phase 1 | `disorder_summary_v3.json` | JSON list → protein-keyed dict | Per-protein disorder metrics (length, `idr_fraction`) |
| 3 | Phase 1 | `cider_charge_patterning.json` | JSON dict | Per-protein charge metrics (FCR, NCPR, kappa) |
| 4 | Phase 2 | `phase2_complete_summary.json` | JSON dict | Phase rollup reference |
| 5 | Phase 2 | `slim_hits_expanded.csv` | DataFrame | Row-filtered by `protein` |
| 6 | Phase 2 | `slim_hits_high_confidence.csv` | DataFrame | Row-filtered by `protein`; also carries a `category` column |
| 7 | Phase 2 | `conservation_analysis.json` | JSON dict (optional) | Protein-keyed; loaded only `if os.path.exists` |
| 8 | Phase 3 | `phase3_structural_summary.json` | JSON dict | Contains `exposure_summary` / `competition_summary` aggregates |
| 9 | Phase 3 | `slim_exposure_estimates.csv` | DataFrame | Row-filtered; `exposure_class` column drives counts |
| 10 | Phase 4 | `phase4_complete_summary.json` | JSON dict | Contains `network` node/edge counts |
| 11 | Phase 4 | `hypothesis_test_h1_expanded.json` | JSON dict | `targets` + `controls` lists of per-protein entries |
| 12 | Phase 4 | `heat_diffusion_perturbation.json` | JSON dict | Protein-keyed `cns_heat_fraction` |
| 13 | Phase 4 | `community_detection.json` | JSON dict | Global modularity / community counts |
| 14 | Phase 5 | `phase5_summary.json` + `switch_candidates.csv` + `hypothesis_h2_switches.json` + `hypothesis_h3_cns_switches.json` | Mixed | Switch counts row-filtered; H2/H3 verdict dicts |

Two defensive patterns deserve attention. First, `conservation_analysis.json` is the only conditionally-loaded artifact ([phase6_integration.py](phase6/phase6_integration.py#L56-L59)) — a deliberate acknowledgment that conservation data exists only for the three target proteins, so a missing file must not abort the run. Second, all hypothesis verdicts (H1/H2/H3) are consumed via `.get()` with `"N/A"` fallbacks, so a re-run of Phase 6 against a partially-regenerated upstream tree degrades gracefully rather than crashing.

> [!TIP]
> The protein-name string is a **hard cross-phase contract** with no normalization layer: `"pUL37"` in Phase 1 must match `"pUL37"` in Phase 5 exactly, or the row-filter join silently returns zero rows (e.g., a protein would appear with `n_switches = 0` instead of raising an error). When debugging suspicious zeros in the integration matrix, check key spelling across phases first.

Sources: [phase6_integration.py](phase6/phase6_integration.py#L35-L90), [phase6_integration.py](phase6/phase6_integration.py#L101-L113)

## Deliverable 1: Table 1 — The 17-Column Protein Characteristics Matrix

`build_table1()` ([phase6_integration.py](phase6/phase6_integration.py#L93-L150)) produces the manuscript's Table 1 by joining **six data domains per protein** into one wide row: disorder, SLiM counts, structural exposure, switch candidates, charge patterning, and network statistics. The classification anchor is the `target_set = {"ICP34.5", "US3", "pUL37"}` constant — membership determines the `Category` column and appears again in the findings generator, both figure functions, and `main()`. A subtle robustness feature is the CIDER key fallback chain at [lines 115–119](phase6/phase6_integration.py#L115-L119): `cider_data.get("fcr", cider_data.get("FCR", 0))` tolerates both lowercase and uppercase key conventions in the upstream charge JSON, insulating the integration layer from schema drift in Phase 1's output.

| Column Group | Columns | Upstream Source |
|---|---|---|
| Identity | `Protein`, `Category` | Protein key + `target_set` membership test |
| Disorder (Phase 1) | `Length (aa)`, `IDR fraction` | `disorder_summary_v3.json` |
| SLiMs (Phase 2) | `SLiMs (total)`, `SLiMs (high conf)` | `slim_hits_expanded.csv` / `slim_hits_high_confidence.csv` |
| Structure (Phase 3) | `Exposed SLiMs` | `slim_exposure_estimates.csv` filtered to `exposure_class == "likely_exposed"` |
| Switches (Phase 5) | `Switch candidates`, `High-conf switches` | `switch_candidates.csv` filtered to `confidence_tier == "high"` |
| Charge (Phase 1) | `FCR`, `NCPR`, `kappa`, `Das-Pappu class` | `cider_charge_patterning.json` (with key-case fallbacks) |
| Conservation (Phase 2) | `Conservation (mean ID)` | `conservation_analysis.json`; renders `"N/A (no orthologs)"` when absent |
| Network (Phase 4) | `H1 score`, `CNS-weighted degree`, `Pathway diversity` | `hypothesis_test_h1_expanded.json` per-protein entries; `"N/A"` fallback |

The output is written to `table1_protein_summary.csv` and echoed to the console via `table1.to_string(index=False)` during execution ([phase6_integration.py](phase6/phase6_integration.py#L489-L493)).

> [!TIP]
> The `"N/A"` fallbacks in Table 1 are **intentionally non-symmetric**: a missing conservation value prints a descriptive reason (`"N/A (no orthologs)"`), while missing network values print bare `"N/A"`. This distinction survives into the CSV and lets manuscript reviewers distinguish "data does not exist for this class" from "join failed" — a small but load-bearing documentation decision.

Sources: [phase6_integration.py](phase6/phase6_integration.py#L93-L150), [phase6_integration.py](phase6/phase6_integration.py#L115-L129)

## Deliverable 2: Normalized Hypothesis Reporting Schema

`build_hypothesis_summary()` ([phase6_integration.py](phase6/phase6_integration.py#L153-L208)) converts three heterogeneous upstream test outputs — H1 from Phase 4, H2 and H3 from Phase 5, each originally serialized with test-specific field names — into one uniform list of records. Every record carries the same nine fields: `hypothesis`, `description`, `test`, `statistic`, `p_value`, `effect_size`, `result`, power-analysis fields, and a human-written `interpretation`. This is the canonical normalization step that lets downstream consumers (the Figure 2 hypothesis panels, the final summary, the manuscript draft) treat all three hypotheses identically regardless of their underlying test family.

| Schema Field | H1 Value (example) | H2 Value (example) | H3 Value (example) |
|---|---|---|---|
| `test` | Mann-Whitney U (one-sided) | Mann-Whitney U (one-sided) | Fisher's exact test (one-sided) |
| `statistic` | `U=7.0` | `U=5.0` | `OR=1.23` |
| `p_value` | 0.8606 | 0.9083 | 0.0537 |
| `effect_size` | `d=-0.41` | `target_mean=3.625, control_mean=5.888` | `target_CNS_frac=0.169, control=0.142` |
| `achieved_power` | 0.116 | 0.23 | 1.0 |
| `result` | Not significant | Not significant | Not significant |

Note that `result` is a **hard-coded string** (`"Not significant"`), not computed from `p_value` — the authors fixed the verdict at write time and supplemented it with power context in `interpretation` (e.g., H1's note that the test is "severely underpowered (n=3 vs n=8); non-significant result is inconclusive"). The H1 record additionally carries an `additional_tests` field aggregating Welch-t and permutation p-values ([phase6_integration.py](phase6/phase6_integration.py#L172)). The serialized output lands in `hypothesis_summary.json` ([hypothesis_summary.json](phase6/results/hypothesis_summary.json#L1-L38)).

Sources: [phase6_integration.py](phase6/phase6_integration.py#L153-L208), [hypothesis_summary.json](phase6/results/hypothesis_summary.json#L1-L38)

## Deliverable 3: Narrative Key Findings Synthesis

`build_key_findings()` ([phase6_integration.py](phase6/phase6_integration.py#L211-L288)) emits six ordered records — one per phase plus an overall hypothesis-testing entry — each with `phase`, `finding`, `detail`, and `significance` fields. Its composition strategy is a deliberate hybrid: some `detail` strings are **static, hand-authored narrative** (Phase 1's IDR percentages, Phase 2's "196 ELM classes screened" and the composite scoring weight breakdown), while others are **computed at runtime** from the loaded data (Phase 3's exposed-SLiM counts via `data['phase3']['exposure_summary']`, Phase 4's network size via `data['phase4']['network']`, Phase 5's switch tallies via `data['phase5']`). The final "Overall" record frames the three non-significant results as a substantive finding — neurovirulence specificity arising from *qualitative* molecular mechanisms rather than *quantitative* dosage differences ([phase6_integration.py](phase6/phase6_integration.py#L276-L286)). Output: `key_findings.json`.

Sources: [phase6_integration.py](phase6/phase6_integration.py#L211-L288)

## Deliverable 4: The Cross-Phase Integration Matrix

Unlike the preceding generators, the integration matrix is built **inline in `main()`** ([phase6_integration.py](phase6/phase6_integration.py#L519-L552)) rather than in a named function. It produces the pipeline's most compact cross-phase view: ten columns per protein spanning five phases in a single row — identity (`protein`, `category`), Phase 1 (`length`, `idr_fraction`), Phase 2 (`n_slims_hc`), Phase 3 (`n_exposed`), Phase 5 (`n_switches`, `n_high_switches`), and Phase 4 (`h1_score`, `cns_heat_fraction`). The actual committed output demonstrates the fan-in working end-to-end across all 11 proteins ([cross_phase_integration.csv](phase6/results/cross_phase_integration.csv#L1-L12)):

| protein | category | idr_fraction | n_slims_hc | n_exposed | n_switches | h1_score | cns_heat_fraction |
|---|---|---|---|---|---|---|---|
| ICP34.5 | target | 0.649 | 64 | 58 | 177 | 0.7571 | 0.357 |
| US3 | target | 0.266 | 59 | 52 | 267 | 0.5542 | 0.3534 |
| pUL37 | target | 0.129 | 41 | 32 | 147 | 0.4185 | 0.3533 |
| UL42 | control | 0.299 | 69 | 62 | 803 | 0.9587 | 0.3551 |
| VP22_UL49 | control | 0.045 | 2 | 12 | 0 | 0.1522 | 0.3589 |

This matrix is also the evidentiary backbone of the project's negative results: control UL42's H1 score (0.9587) *exceeds* every target's, which is exactly what drives the H1 Mann-Whitney verdict of p = 0.8606 visible in the same table's provenance chain.

Sources: [phase6_integration.py](phase6/phase6_integration.py#L519-L552), [cross_phase_integration.csv](phase6/results/cross_phase_integration.csv#L1-L12)

## Deliverable 5: The Final Project Summary — Self-Documenting Exit Manifest

The last generator in `main()` ([phase6_integration.py](phase6/phase6_integration.py#L562-L601)) writes `final_project_summary.json`, which functions as the pipeline's **exit manifest**: a single file answering "what was done, what was found, and what were the limits." It contains seven top-level keys — project metadata and phase completion status, the target/control protein roster, a `methods` register (one human-readable method sentence per analytical domain), normalized hypothesis verdicts, the synthesized `key_conclusion`, the three significant pathway enrichments that did survive multiple testing, and an explicit `limitations` list.

The committed artifact ([final_project_summary.json](phase6/results/final_project_summary.json#L1-L54)) records: 11 proteins analyzed, a 190-node/614-edge CNS-weighted interactome, 3,695 switch candidates, and all three hypotheses non-significant (H1 p=0.8606, H2 p=0.9083, H3 p=0.0537). The five `limitations` entries are notable for their engineering specificity — from "No AlphaFold structures for HSV-1 proteins" to "GTEx brain TPM as proxy for CNS specificity (not cell-type resolved)" — making this JSON the project's honest boundary declaration, not just a victory lap. The script then closes by printing a per-phase file-count inventory of all six results directories ([phase6_integration.py](phase6/phase6_integration.py#L607-L613)), giving the operator a quick completeness check that each phase actually produced output.

Sources: [phase6_integration.py](phase6/phase6_integration.py#L562-L601), [final_project_summary.json](phase6/results/final_project_summary.json#L1-L54)

## Composite Publication Figures

Phase 6 also renders the two flagship composite figures with matplotlib (Agg backend, 200 dpi), each a multi-panel GridSpec composition that re-visualizes data already computed upstream.

**Figure 1 — Disorder and SLiM landscape overview** (`plot_figure1_overview`, [phase6_integration.py](phase6/phase6_integration.py#L295-L399)), a 2×3 grid where targets render in red (`#e74c3c`) and controls in blue (`#3498db`) throughout:

| Panel | Content | Data Source |
|---|---|---|
| A | IDR fraction per protein (horizontal bars, sorted descending) | `disorder_summary_v3.json` |
| B | SLiM counts: all hits (alpha 0.3) overlaid with high-confidence hits (alpha 0.7) | Both SLiM CSVs, grouped per protein |
| C | FCR vs. NCPR scatter (Das-Pappu charge-patterning space) | `cider_charge_patterning.json` |
| D | Stacked SLiM exposure distribution for the three targets | `slim_exposure_estimates.csv` |
| E | Composite H1 scores, all 11 proteins ranked, with p-value in the title | `hypothesis_test_h1_expanded.json` |
| F | Pie chart of target switch categories | `switch_candidates.csv` |

**Figure 2 — Interactome and hypothesis results** (`plot_figure2_interactome`, [phase6_integration.py](phase6/phase6_integration.py#L402-L477)) combines a Reactome pathway-enrichment heatmap (panel A, −log₁₀ p-values capped at 1e-4, loaded directly from `pathway_enrichment_expanded.json` — notably *outside* `load_all_data()`), a CNS heat-diffusion bar chart (panel B), and three hypothesis "cards" (panels C–E) rendered as text panels whose p-value color flips green/red at the 0.05 threshold. Because the composite figures consume the same normalized structures as the reports, the figure functions share the `target_set` constant and coloring scheme, guaranteeing visual consistency across all six panels.

![Figure 1 — Disorder and SLiM landscape overview](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase6/plots/figure1_overview.png?raw=true)

![Figure 2 — Interactome and hypothesis results](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/phase6/plots/figure2_interactome_hypotheses.png?raw=true)

Sources: [phase6_integration.py](phase6/phase6_integration.py#L295-L399), [phase6_integration.py](phase6/phase6_integration.py#L402-L477)

## Execution Flow: The Six-Step `main()` Protocol

`main()` ([phase6_integration.py](phase6/phase6_integration.py#L480-L617)) is strictly sequential with numbered console checkpoints, producing a verbose run log that itself documents the integration:

```mermaid
flowchart TD
    A["Load all phase data<br/>load_all_data()"] --> B["[1] build_table1()<br/>→ table1_protein_summary.csv"]
    B --> C["[2] build_hypothesis_summary()<br/>→ hypothesis_summary.json"]
    C --> D["[3] build_key_findings()<br/>→ key_findings.json"]
    D --> E["[4] Inline integration matrix<br/>→ cross_phase_integration.csv"]
    E --> F["[5] Composite figures<br/>→ figure1_overview.png, figure2_interactome_hypotheses.png"]
    F --> G["[6] final_project_summary.json<br/>+ per-phase file inventory"]
```

The console protocol interleaves computation with echo — full tables are printed via `to_string()`, hypothesis records are summarized line-by-line, and findings are truncated previews (`detail[:120]`) — so a single terminal session yields a human-readable record of the entire integration. Since `main()` performs all writes with `os.makedirs(..., exist_ok=True)` protection on the results and plots directories ([phase6_integration.py](phase6/phase6_integration.py#L31-L32)), re-running the module after regenerating any upstream phase is idempotent: every artifact is overwritten wholesale. For the practices governing that re-run discipline, see [Reproducibility Practices](24-reproducibility-practices).

Sources: [phase6_integration.py](phase6/phase6_integration.py#L480-L617), [phase6_integration.py](phase6/phase6_integration.py#L22-L32)

## Output Artifact Summary

The complete Phase 6 surface — five data artifacts and two figures — with their generator provenance:

| Artifact | Format | Generator | Row/Key Semantics |
|---|---|---|---|
| `results/table1_protein_summary.csv` | CSV, 17 columns | `build_table1()` | One row per protein (11 rows) |
| `results/hypothesis_summary.json` | JSON array | `build_hypothesis_summary()` | One record per hypothesis (H1, H2, H3) |
| `results/key_findings.json` | JSON array | `build_key_findings()` | One record per phase + overall |
| `results/cross_phase_integration.csv` | CSV, 10 columns | inline in `main()` | One row per protein (11 rows) |
| `results/final_project_summary.json` | JSON object | inline in `main()` | Single project-level manifest |
| `plots/figure1_overview.png` | PNG, 6 panels | `plot_figure1_overview()` | Disorder/SLiM/exposure composite |
| `plots/figure2_interactome_hypotheses.png` | PNG, 6 panels | `plot_figure2_interactome()` | Enrichment/diffusion/hypothesis composite |

Sources: [phase6_integration.py](phase6/phase6_integration.py#L489-L601)

## Where This Fits: Reading Progression

Phase 6 is the consumer of every analytical page in this catalog and the producer of everything manuscript-facing. If you arrived here from the switch and statistics cluster, the natural continuation is forward: [Publication Figures and Manuscript](23-publication-figures-and-manuscript) explains how these phase6 outputs (plus the manuscript figures directory) are assembled into the paper draft, and [Reproducibility Practices](24-reproducibility-practices) covers the execution discipline that makes the integration re-runnable. For a structural refresher on where each ingested artifact physically lives, consult [Repository Layout and Outputs](4-repository-layout-and-outputs), and for the pipeline-level view of how the six phases chain together, see [Six-Phase Pipeline Architecture](5-six-phase-pipeline-architecture).
