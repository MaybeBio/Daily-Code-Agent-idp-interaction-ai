

This page explains the macro-architecture of the HSV-CNS-Interactome repository: how the analysis is decomposed into six sequential phases, how each phase is orchestrated by a single entry-point script, how phases exchange data through a file-based artifact contract, and where each of the three research hypotheses is tested along the pipeline. The focus is on structural and design-level patterns — the mathematical and algorithmic details of individual phases are delegated to their dedicated deep-dive pages.

## Architectural Overview: A Linear DAG of Self-Contained Orchestrators

The pipeline is a strictly linear directed acyclic graph (DAG) of six phases, each owned by exactly one runnable script in its own directory. The README documents the canonical execution order as six sequential `python` invocations, one per phase, with no phase skippable or reorderable without breaking downstream consumers. Each entry script terminates in an `if __name__ == "__main__"` block and produces its outputs into a local `results/` (and `plots/`) directory before the next phase begins, making every phase independently re-runnable from its predecessors' artifacts.

Sources: [README.md](README.md#L124-L135), [phase1/phase1_complete.py](phase1/phase1_complete.py#L820-L846), [phase3/phase3_structural.py](phase3/phase3_structural.py#L695-L700)

Prerequisites for reading the diagram below: each arrow label names the concrete artifact files that form the handoff contract between phases. Node labels identify the orchestrating script; Phase 3 is the only phase with two cooperating scripts (`phase3_structural.py` for per-residue structural profiling, `interactome_builder.py` for network construction and the initial H1 test).

```mermaid
flowchart TD
    IN["Raw inputs<br/>phase1/sequences + iupred3_data"] --> P1["Phase 1 — Dataset Construction<br/>phase1/phase1_complete.py"]
    P1 -->|"per_residue_annotation_matrix.csv<br/>disorder_summary_v3.json"| P2["Phase 2 — SLiM Discovery<br/>phase2/phase2_complete.py"]
    P2 -->|"slim_hits_expanded.csv<br/>slim_hits_high_confidence.csv"| P3["Phase 3 — Structural Context + Interactome<br/>phase3_structural.py + interactome_builder.py"]
    P3 -->|"slim_exposure_estimates.csv<br/>interactome.graphml · hypothesis_test_h1.json"| P4["Phase 4 — Network Analysis<br/>phase4/phase4_complete.py"]
    P4 -->|"hypothesis_test_h1_expanded.json<br/>heat_diffusion · community_detection"| P5["Phase 5 — Switch Discovery<br/>phase5/phase5_switches.py"]
    P5 -->|"switch_candidates.csv<br/>hypothesis_h2/h3 JSON"| P6["Phase 6 — Integration + Synthesis<br/>phase6/phase6_integration.py"]
    P6 --> OUT["manuscript/figures<br/>final_project_summary.json"]
```

Sources: [README.md](README.md#L124-L135), [phase6/phase6_integration.py](phase6/phase6_integration.py#L29-L98)

The subject population is fixed across all six phases: three neurovirulence **target** proteins (ICP34.5, US3, pUL37) analyzed against eight **control** HSV-1 proteins — eleven proteins total. This 3-vs-8 design is declared once in Phase 1's `PROTEINS` metadata table and re-declared (with identical membership) in every downstream phase, so no phase discovers proteins dynamically; the dataset is a compile-time constant of the architecture.

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L20-L33), [phase2/phase2_complete.py](phase2/phase2_complete.py#L84-L96), [phase3/phase3_structural.py](phase3/phase3_structural.py#L20-L32), [README.md](README.md#L107-L122)

## The Six Phases at a Glance

Each phase maps one biological question onto one computational stage, progressively enriching per-residue data into per-motif data, then per-interaction data, then per-network data. Phase 1 produces a per-residue annotation matrix (disorder, secondary structure, accessibility, confidence tiers); Phase 2 collapses residues into SLiM hit records; Phase 3 adds structural context and assembles the first bipartite interactome; Phase 4 analyzes network topology and perturbation; Phase 5 derives competitive-binding switch candidates; Phase 6 performs no new science — it is a pure aggregation and reporting layer.

| Phase | Entry Script(s) | Analytical Role | Key Consumes | Key Produces |
|---|---|---|---|---|
| 1 | `phase1/phase1_complete.py` | Multi-method disorder consensus, CIDER charge patterning, per-residue annotation | FASTA sequences, IUPred3 raw scores | `per_residue_annotation_matrix.csv`, `phase1_complete_summary.json` |
| 2 | `phase2/phase2_complete.py` | ELM regex scanning (196 classes), composite scoring, tiered filtering | Phase 1 annotation matrix, conservation CSV | `slim_hits_{expanded,high_confidence,...}.csv`, `phase2_complete_summary.json` |
| 3 | `phase3/phase3_structural.py` + `phase3/interactome_builder.py` | AlphaFold pLDDT exposure, SLiM exposure estimates, CNS-weighted bipartite interactome, initial H1 test | Phase 1 + Phase 2 artifacts | `slim_exposure_estimates.csv`, `interactome.graphml`, `hypothesis_test_h1.json` |
| 4 | `phase4/phase4_complete.py` | Interactome rebuild with expanded hits, community detection, heat diffusion, robustness, expanded H1 | Phase 2 high-confidence hits, Phase 3 builder module | `hypothesis_test_h1_expanded.json`, `heat_diffusion_perturbation.json` |
| 5 | `phase5/phase5_switches.py` | Decision-tree switch calling, classification, H2/H3 tests | Phase 2–4 results | `switch_candidates.csv`, `hypothesis_h2_switches.json`, `hypothesis_h3_cns_switches.json` |
| 6 | `phase6/phase6_integration.py` | Cross-phase aggregation, Table 1, hypothesis synthesis, publication figures | ~16 artifacts from Phases 1–5 | `table1_protein_summary.csv`, `hypothesis_summary.json`, `key_findings.json` |

Sources: [README.md](README.md#L62-L95), [phase6/phase6_integration.py](phase6/phase6_integration.py#L1-L10), [phase4/phase4_complete.py](phase4/phase4_complete.py#L1-L12)

Phase 3's two-script split encodes a deliberate architectural decision: `interactome_builder.py`'s docstring states it "combines Phase 3 (structural analysis) and Phase 4 (network) from the proposal" — i.e., the original research plan's phase numbering was reorganized during implementation. The compute-heavy conformational sampling steps of the proposal (coarse-grained MD, peptide docking) are explicitly documented in `phase3_structural.py` as deferred future work requiring compute clusters, replaced by AlphaFold pLDDT-based exposure estimation.

Sources: [phase3/interactome_builder.py](phase3/interactome_builder.py#L1-L11), [phase3/phase3_structural.py](phase3/phase3_structural.py#L1-L6), [phase3/phase3_structural.py](phase3/phase3_structural.py#L651-L662)

> [!TIP]
> Phase 4's docstring enumerates exactly seven "gaps filled" relative to the proposal — including rebuilding the interactome from the expanded Phase 2 catalog (627 high-confidence hits) and re-running H1 on the larger network. This means `interactome.graphml` from Phase 3 and `interactome_expanded.graphml` from Phase 4 are **two different networks**; always check which one a downstream result references.

## Inter-Phase Communication: The Artifact Contract

Phases do not share in-memory state; the interface between any two phases is a set of named files in `results/` directories. The single most important artifact is Phase 1's `per_residue_annotation_matrix.csv` — a per-residue table carrying disorder scores, accessibility estimates, and secondary-structure predictions — which Phase 2 re-reads to evaluate each candidate motif's structural context at motif positions only. This CSV-as-contract pattern means a consumer phase's requirements are encoded implicitly in column names (e.g., `accessibility_score`, `ss_prediction`), and schema drift between phases surfaces only at runtime.

Sources: [phase2/phase2_complete.py](phase2/phase2_complete.py#L53-L66), [phase2/phase2_complete.py](phase2/phase2_complete.py#L259-L275), [phase1/phase1_complete.py](phase1/phase1_complete.py#L744-L756)

To keep each orchestrator independently runnable, the data-loading helpers (`load_fasta`, `load_iupred3`, `find_fasta`) are deliberately duplicated across `phase1_complete.py`, `phase2_complete.py`, and `phase3_structural.py` rather than factored into a shared library. The only shared analysis module in the repository is `utils/power_analysis.py`, which provides simulation-based Mann–Whitney and Fisher's exact power estimation with fixed `seed = 42`, designed so the paper can honestly report what effect sizes the underpowered 3-vs-8 design could detect (minimum detectable effect d = 2.25 for 80% power).

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L110-L150), [phase2/phase2_complete.py](phase2/phase2_complete.py#L30-L77), [utils/power_analysis.py](utils/power_analysis.py#L1-L28), [utils/power_analysis.py](utils/power_analysis.py#L47-L63), [README.md](README.md#L86-L92)

There are exactly two exceptions to the "files only" rule, both visible in imports. Phase 2 imports `ELM_CLASSES` from `elm_database.py` and `EXPANDED_ELM_CLASSES` from `elm_expanded.py` (81 + 115 = 196 regex classes merged at load time). More consequentially, Phase 4 executes `sys.path.insert(0, PHASE3_DIR)` and imports shared constants — `DOMAIN_MOTIF_MAP`, `GO_ANNOTATIONS`, `CNS_GO_TERMS`, `CNS_EXPRESSION` — directly from Phase 3's `interactome_builder.py`. This is the pipeline's only cross-phase code-level dependency.

Sources: [phase2/phase2_complete.py](phase2/phase2_complete.py#L18-L26), [phase4/phase4_complete.py](phase4/phase4_complete.py#L27-L39)

```mermaid
graph LR
    subgraph S2["Phase 2 module layer"]
        P2["phase2_complete.py"] --> EDB["elm_database.py<br/>81 core classes"]
        P2 --> EEX["elm_expanded.py<br/>115 expanded classes"]
    end
    subgraph S3["Phase 3 module layer"]
        IB["interactome_builder.py<br/>DOMAIN_MOTIF_MAP · GO_ANNOTATIONS<br/>CNS_EXPRESSION · CNS_GO_TERMS"]
        P3S["phase3_structural.py"]
    end
    P4["phase4_complete.py"] -- "sys.path.insert +<br/>import shared constants" --> IB
    P5["phase5_switches.py"] --> ART["File artifacts in<br/>phase2–4 results/"]
    P6["phase6_integration.py"] -- "load_all_data()" --> ART2["~16 artifacts across<br/>phase1–phase5 results/"]
    UTIL["utils/power_analysis.py<br/>seed = 42 simulations"] --> RP["Power reporting<br/>(Phase 6 summary layer)"]
```

Sources: [phase4/phase4_complete.py](phase4/phase4_complete.py#L27-L39), [phase6/phase6_integration.py](phase6/phase6_integration.py#L29-L98), [utils/power_analysis.py](utils/power_analysis.py#L1-L8)

> [!TIP]
> Because Phase 4 inherits `DOMAIN_MOTIF_MAP` and `CNS_EXPRESSION` from Phase 3's module rather than from a snapshot file, editing those dictionaries in `interactome_builder.py` silently changes Phase 4's rebuilt network weights without any Phase 3 output appearing to change. Treat Phase 3's source files as shared infrastructure when re-running the pipeline, not as Phase-3-private code.

Phase 6 is the contract's terminal consumer: its `load_all_data()` function opens roughly sixteen artifacts from all five upstream phases in a single fixed sequence — from Phase 1's disorder summary and CIDER metrics through Phase 5's switch candidates and H2/H3 result JSONs. Any upstream schema change breaks Phase 6 immediately, which functions as an accidental integration test for the whole pipeline.

Sources: [phase6/phase6_integration.py](phase6/phase6_integration.py#L29-L98)

## Where Hypotheses Live: Distributed Execution, Centralized Synthesis

The three research hypotheses are not tested in one place; they are distributed across the pipeline according to where their evidence becomes available. H1 (neurovirulence proteins have higher CNS-targeting composite scores) is tested twice: an initial Mann–Whitney U test inside Phase 3's `interactome_builder.py`, then re-run on the expanded Phase 4 network as `hypothesis_test_h1_expanded.json`. H2 (higher switch density in targets) and H3 (CNS pathway enrichment of target switches) execute at the end of Phase 5's `main()` as steps [6] and [7]. Phase 6 then performs no new statistics — it aggregates all three test results into `hypothesis_summary.json` and renders them as panels in the Figure 2 composite.

Sources: [phase3/interactome_builder.py](phase3/interactome_builder.py#L1-L11), [phase4/phase4_complete.py](phase4/phase4_complete.py#L1-L12), [phase5/phase5_switches.py](phase5/phase5_switches.py#L594-L618), [phase6/phase6_integration.py](phase6/phase6_integration.py#L300-L470)

| Hypothesis | Question | Tested In | Statistical Test | Result Artifact | Reported Outcome |
|---|---|---|---|---|---|
| H1 | Targets have higher CNS-targeting composite scores | Phase 3 (initial) + Phase 4 (expanded re-run) | Mann–Whitney U | `hypothesis_test_h1.json`, `hypothesis_test_h1_expanded.json` | p = 0.861 (n.s.) |
| H2 | Targets have higher switch density | Phase 5 | Mann–Whitney U | `hypothesis_h2_switches.json` | p = 0.908 (n.s.) |
| H3 | Target switches preferentially hit CNS pathways | Phase 5 | Fisher's exact | `hypothesis_h3_cns_switches.json` | p = 0.054 (n.s., borderline) |

Sources: [README.md](README.md#L13-L17), [phase5/phase5_switches.py](phase5/phase5_switches.py#L620-L640)

The dual H1 execution is the pipeline's only place where a scientific result is computed in two phases, and it reflects an architectural principle: when upstream data volume changes (627 expanded high-confidence hits versus the original catalog), the hypothesis is re-tested rather than naively migrated, and both versions of the result are retained on disk. Phase 6's figure code reads only the expanded variant (`data["h1"]` from `hypothesis_test_h1_expanded.json`).

Sources: [phase4/phase4_complete.py](phase4/phase4_complete.py#L1-L12), [phase6/phase6_integration.py](phase6/phase6_integration.py#L371-L383)

## From Proposal to Implementation: The Traceability Layer

The repository preserves an explicit traceability chain between planning documents and code. `execution-checklist.md` is the original week-by-week research plan, including steps that were ultimately deferred or replaced — CALVADOS 2 coarse-grained MD simulations, FlexPepDock/HADDOCK peptide docking in its Phase 3, and PAML dN/dS plus XGBoost cross-validation in its Phase 2. Each implemented orchestrator then documents its own delta from the plan in its module docstring: Phase 4 and Phase 5 both open with itemized "gaps filled" lists, and Phase 3's structural script states plainly that full MD and docking "require compute clusters" and are "documented as future work."

Sources: [execution-checklist.md](execution-checklist.md#L82-L118), [phase4/phase4_complete.py](phase4/phase4_complete.py#L1-L12), [phase5/phase5_switches.py](phase5/phase5_switches.py#L1-L9), [phase3/phase3_structural.py](phase3/phase3_structural.py#L1-L6)

One particularly well-documented architectural substitution occurs in Phase 2: a code comment block explains that the composite scoring framework **replaced** a prior XGBoost semi-supervised scorer that "suffered from circular labeling" — positives were defined using the same features the model trained on, producing a misleading AUC of 0.999. The replacement uses biologically motivated pre-defined weights (disorder 0.30, accessibility 0.20, flexibility 0.15, conservation 0.20, CNS relevance 0.15) with the validated HSV-1 SLiMs reserved strictly for post-hoc validation, and the `ml_score` column name is retained in output CSVs purely for backward compatibility with downstream consumers.

Sources: [phase2/phase2_complete.py](phase2/phase2_complete.py#L300-L320), [phase2/phase2_complete.py](phase2/phase2_complete.py#L424-L444)

For a deep treatment of the scoring formula itself, continue to [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework); for the deferred structural methods, see [AlphaFold pLDDT Accessibility Estimation](12-alphafold-plddt-accessibility-estimation).

## Design Strengths and Portability Caveats

The architecture optimizes for auditability over DRY: every intermediate result is a durable file, so any figure or statistic in the manuscript can be traced to its exact producing script and CSV/JSON row. The costs of that choice are equally concrete — duplicated loading helpers across three phases, implicit schema contracts that can drift, and sequential coupling that makes Phase 6 an all-or-nothing consumer of sixteen upstream files.

| Dimension | Strength | Caveat |
|---|---|---|
| Runnability | Each phase re-runs standalone from predecessor artifacts | No phase-level dependency checks; missing inputs fail at open time |
| Interfaces | Human-readable CSV/JSON contracts, GraphML networks | Schema enforced by convention (column names), not validation |
| Code sharing | Only `utils/power_analysis.py` + Phase 3 constants exported | Duplicated `load_fasta`/`load_iupred3` across Phases 1–3 |
| Portability | Phases 1, 2, 3-structural resolve paths relative to `__file__` | `interactome_builder.py`, Phase 4, 5, 6 hardcode an absolute Windows `BASE_DIR` |
| Determinism | All stochastic procedures fixed at `seed = 42`; AlphaFold PDBs cached on first download | Caching directory `phase3/alphafold_data/` must persist for offline re-runs |

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L8-L17), [phase3/phase3_structural.py](phase3/phase3_structural.py#L8-L17), [interactome_builder.py](phase3/interactome_builder.py#L15-L23), [phase4/phase4_complete.py](phase4/phase4_complete.py#L26-L30), [phase5/phase5_switches.py](phase5/phase5_switches.py#L17-L24), [phase6/phase6_integration.py](phase6/phase6_integration.py#L17-L27)

The portability row deserves emphasis for anyone reproducing the analysis: four of the seven orchestrating scripts begin with `BASE_DIR = r"C:\Users\shiva\OneDrive\Desktop\HSV-CNS-Interactome"` and derive every other path from it, while the other three use `os.path.dirname(os.path.abspath(__file__))`. On any non-Windows machine or a differently located clone, the hardcoded four will fail immediately on their first `os.makedirs`/`open` call until `BASE_DIR` is edited. The relative-path trio (`phase1_complete.py`, `phase2_complete.py`, `phase3_structural.py`) runs correctly from any clone location.

Sources: [phase4/phase4_complete.py](phase4/phase4_complete.py#L26-L30), [phase3/phase3_structural.py](phase3/phase3_structural.py#L9-L13)

Determinism is handled at the pipeline level rather than per-module: the README specifies `seed = 42` for all stochastic procedures, the power-simulation module hardcodes it as a default parameter, and network-external randomness is minimized by replacing the ML scorer with deterministic weighted scoring (see above). Full reproducibility conventions are consolidated in [Reproducibility Practices](24-reproducibility-practices).

Sources: [README.md](README.md#L96-L105), [utils/power_analysis.py](utils/power_analysis.py#L11-L28), [phase2/phase2_complete.py](phase2/phase2_complete.py#L322-L326)

## How This Page Fits the Documentation

You are at the architectural entry point of the Deep Dive section. From here, the natural reading order follows the data flow you just saw: begin with dataset construction in [Target and Control Protein Selection](6-target-and-control-protein-selection) and [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus), move into the motif engine via [ELM Motif Regex Database](9-elm-motif-regex-database) and [Composite SLiM Scoring Framework](10-composite-slim-scoring-framework), then the network layers [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome) and [Heat Diffusion Perturbation Modeling](16-heat-diffusion-perturbation-modeling), and finish with the synthesis layers [Cross-Phase Integration and Reporting](22-cross-phase-integration-and-reporting) and [Publication Figures and Manuscript](23-publication-figures-and-manuscript). If you came here from the repository tree overview, [Repository Layout and Outputs](4-repository-layout-and-outputs) provides the directory-level companion to this page.
