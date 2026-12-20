

This page is your map of the **HSV-CNS-Interactome** repository. It explains how the codebase is organized, what each directory contains, which file formats appear throughout the project, and how outputs from one analysis phase become inputs to the next. After reading it, you should be able to locate any artifact — a disorder score, a SLiM hit list, a network file, or a publication figure — without opening a single script.

Sources: [README.md](README.md#L1-L20)

## Repository Layout at a Glance

The repository follows a **phase-oriented layout**: everything related to one stage of the analysis lives in a single numbered directory (`phase1/` … `phase6/`), surrounded by a thin layer of shared documentation and utilities. This means you can understand any stage of the science by visiting exactly one folder, and the six folders in order tell the whole story of the project. Four top-level documentation files anchor the layout: `README.md` (the project summary with hypotheses and reproduction commands), `methods-protocol.md` (concrete commands and parameter settings per phase), `execution-checklist.md` (a week-by-week execution tracker), and `research-proposal.md` (the original study design).

Sources: [README.md](README.md#L1-L159), [methods-protocol.md](methods-protocol.md#L1-L8), [execution-checklist.md](execution-checklist.md#L1-L8)

```mermaid
flowchart TD
    ROOT["HSV-CNS-Interactome/"] --> DOCS["📄 Top-level docs<br/>README.md · methods-protocol.md<br/>execution-checklist.md · research-proposal.md"]
    ROOT --> PHASES["phase1/ … phase6/<br/>Numbered pipeline stages"]
    ROOT --> UTILS["utils/<br/>power_analysis.py — shared statistics"]
    ROOT --> MS["manuscript/<br/>manuscript_draft.md + figures/ (7 PNGs)"]
    PHASES --> CONV["Every phase follows the same convention:<br/>*.py scripts + results/ (JSON · CSV · GraphML) + plots/ (PNG)"]
    PHASES --> P1X["phase1 additionally holds raw data:<br/>sequences/ · iupred3_data/ · disorder_predictions/"]
```

Sources: [README.md](README.md#L43-L100)

## The Six Phase Directories: One Uniform Convention

Each phase directory contains a small set of Python scripts, a `results/` folder for machine-readable outputs, and a `plots/` folder for figures. The largest script in each phase acts as the **entry point** — running it reproduces the entire phase and writes every file in its `results/` and `plots/` directories. This uniform convention means that once you've navigated one phase, you can navigate them all. The table below summarizes each stage, its entry script, and its signature outputs.

| Directory | Purpose | Entry Script | Signature Outputs |
|-----------|---------|--------------|-------------------|
| `phase1/` | IDR prediction & charge patterning (11 proteins) | `phase1_complete.py` | `disorder_summary_v3.json`, `cider_charge_patterning.json`, `per_residue_annotation_matrix.csv` |
| `phase2/` | SLiM scanning against 196 ELM classes + conservation filtering | `phase2_complete.py` | `slim_hits_high_confidence.csv`, `slim_cns_summary.json`, `conservation_analysis.json` |
| `phase3/` | Structural context & CNS-weighted interactome construction | `phase3_structural.py` | `interactome.graphml`, `interactome_edges.csv`, `slim_exposure_estimates.csv` |
| `phase4/` | Network analysis: communities, heat diffusion, robustness | `phase4_complete.py` | `interactome_expanded.graphml`, `community_detection.json`, `heat_diffusion_perturbation.json` |
| `phase5/` | Competitive-binding switch identification (H2, H3 tests) | `phase5_switches.py` | `switch_candidates_confident.csv`, `hypothesis_h2_switches.json` |
| `phase6/` | Cross-phase integration, final statistics, publication figures | `phase6_integration.py` | `final_project_summary.json`, `table1_protein_summary.csv`, `cross_phase_integration.csv` |

Sources: [README.md](README.md#L43-L100), [README.md](README.md#L126-L136), [phase1/phase1_complete.py](phase1/phase1_complete.py#L1-L8), [phase6/phase6_integration.py](phase6/phase6_integration.py#L1-L11)

Notice a subtle but important detail in the table: Phase 4's network files carry the `_expanded` suffix. The interactome is built twice — a core version in Phase 3 and a larger expanded version (190 nodes, 614 edges) in Phase 4 — and both are preserved side by side in their respective `results/` folders rather than overwriting each other.

Sources: [README.md](README.md#L95-L104), [phase4/results/interactome_edges_expanded.csv](phase4/results/interactome_edges_expanded.csv)

## Phase 1's Special Role: The Raw Data Layer

Phase 1 is the only directory that stores **raw input data**, because it is where the pipeline begins. It contains three dedicated data directories alongside its scripts. The `sequences/` folder holds FASTA files split by role — 3 target proteins (`targets/`), 8 controls (`controls/`), and 9 alphaherpesvirus orthologs (`orthologs/`, spanning HSV-2, VZV, PRV, BoHV-1, and EHV-1). The `iupred3_data/` folder stores raw IUPred3 predictor output (11 `.txt` files), and `disorder_predictions/` holds the parsed per-protein predictions in paired JSON + per-residue CSV form.

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L10-L16), [phase1/sequences/targets](phase1/sequences/targets/ICP34.5.fasta), [phase1/sequences/controls](phase1/sequences/controls/UL42.fasta), [phase1/sequences/orthologs](phase1/sequences/orthologs/HSV2_US3.fasta)

This gives Phase 1 a **three-tier structure** that is worth internalizing, because it mirrors a general principle of reproducible pipelines:

| Tier | Directory | Content | Regenerable? |
|------|-----------|---------|--------------|
| Raw input | `sequences/` | Downloaded FASTA sequences | No (external source) |
| Raw input | `iupred3_data/` | Unprocessed predictor output | Only via external web service |
| Derived | `disorder_predictions/`, `results/`, `plots/` | Parsed and annotated results | Yes — rerun the scripts |

> [!TIP]
> Everything in `results/` and `plots/` is regenerable output; only `sequences/` and `iupred3_data/` represent irreplaceable raw captures. If you experiment with the pipeline, you can freely delete derived folders and re-run — but never delete the raw data tiers.

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L10-L16), [methods-protocol.md](methods-protocol.md#L10-L25)

## The Output File Ecosystem: Five Formats, Five Jobs

Across all phases, the project uses exactly five file formats, each with a consistent role. Recognizing the format tells you immediately what kind of information a file holds and which tools can read it.

| Format | Role | Examples | Typical Consumer |
|--------|------|----------|------------------|
| **JSON** | Structured summaries, statistics, hypothesis test results | `phase1_complete_summary.json`, `hypothesis_test_h1_expanded.json` | Later phases (`json.load`), humans |
| **CSV** | Tabular per-residue, per-SLiM, or per-switch records | `slim_hits_high_confidence.csv`, `switch_candidates.csv` | `pandas.read_csv` in later phases |
| **PNG** | Figures for exploration and publication | `plots/*.png`, `manuscript/figures/*.png` | Humans, manuscript |
| **GraphML** | Network export for interchange | `interactome.graphml`, `interactome_expanded.graphml` | NetworkX, Cytoscape |
| **FASTA** | Biological sequences | `sequences/targets/ICP34.5.fasta` | Phase 1 scripts |

Sources: [phase6/phase6_integration.py](phase6/phase6_integration.py#L31-L90), [README.md](README.md#L101-L124)

A useful heuristic for beginners: **JSON files answer questions** ("what did this phase conclude?"), **CSV files provide records** ("show me every SLiM hit with its scores"), and **GraphML files describe relationships** ("which viral protein connects to which host protein"). Statistical results always live in JSON; enumerations of entities always live in CSV.

Sources: [phase6/phase6_integration.py](phase6/phase6_integration.py#L31-L90)

## Cross-Phase Data Flow: Outputs Become Inputs

The phases form a strict dependency chain, and this is not an inference — it is explicitly encoded in Phase 6's `load_all_data()` function, which reads named output files from every preceding phase's `results/` directory. Phase 1's disorder summaries feed Phase 2's motif scoring; Phase 2's SLiM hits feed Phase 3's interactome edges; Phase 3's graph feeds Phase 4's network analysis; and Phase 5's switch candidates are finally merged with everything else in Phase 6. The diagram below traces exactly which files cross phase boundaries.

```mermaid
flowchart LR
    P1["phase1/results/<br/>disorder_summary_v3.json<br/>cider_charge_patterning.json"] --> P2
    P2["phase2/results/<br/>slim_hits_expanded.csv<br/>slim_hits_high_confidence.csv<br/>conservation_analysis.json"] --> P3
    P3["phase3/results/<br/>phase3_structural_summary.json<br/>slim_exposure_estimates.csv<br/>interactome.graphml"] --> P4
    P4["phase4/results/<br/>hypothesis_test_h1_expanded.json<br/>heat_diffusion_perturbation.json<br/>community_detection.json"] --> P5
    P5["phase5/results/<br/>switch_candidates.csv<br/>hypothesis_h2/h3 JSON"] --> P6
    P1 & P2 & P3 & P4 & P5 --> P6["phase6/<br/>load_all_data() merges everything →<br/>final_project_summary.json<br/>table1_protein_summary.csv<br/>publication figures"]
    P6 --> MS["manuscript/figures/<br/>Figure 1 & Figure 2"]
```

Sources: [phase6/phase6_integration.py](phase6/phase6_integration.py#L31-L90)

The practical consequence is that **the phases must be run in order** (1 → 6), exactly as documented in the README's reproduction commands. If you modify, say, Phase 2's SLiM filtering thresholds, every downstream `results/` folder (Phases 3–6) contains stale data until you re-run those phases. The final script even prints a file-count inventory of all six `results/` directories as a completion sanity check.

Sources: [README.md](README.md#L126-L136), [phase6/phase6_integration.py](phase6/phase6_integration.py#L601-L618)

> [!TIP]
> One portability caveat when tracing this flow: Phase 1 resolves its directories with portable relative paths (`os.path.dirname(__file__)`), but Phase 6 hardcodes an absolute Windows path (`C:\Users\shiva\OneDrive\Desktop\HSV-CNS-Interactome`) as its `BASE_DIR`. If you clone the repository on another machine, you must edit that single constant before running Phase 6.

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L10-L16), [phase6/phase6_integration.py](phase6/phase6_integration.py#L25-L31)

## Naming and Versioning Conventions

The project preserves its analytical history in filenames rather than deleting intermediates. Versioned summaries appear as `disorder_summary` in v2 and v3 variants; SLiM hit lists show a refinement ladder — `slim_hits_scored` → `slim_hits_all` → `slim_hits_filtered` (via `slim_filtering.py`) → `slim_hits_expanded` (via `elm_expanded.py`) → `slim_hits_refined` (via `slim_refined.py`) → `slim_hits_high_confidence`. Corresponding plots mirror this: `ICP34.5_slim_map.png` and `ICP34.5_slim_map_refined.png` coexist. When browsing results, **the unsuffixed or `_refined`/`_high_confidence` variants are the final artifacts**; the others document how the answer was reached.

Sources: [phase1/results](phase1/results/disorder_summary_v3.json), [phase2/results](phase2/results/slim_hits_high_confidence.csv), [phase2/plots](phase2/plots/ICP34.5_slim_map_refined.png)

Protein identifiers follow a consistent `{Name}_{Gene}` pattern with punctuation flattened to underscores: `gD_US6`, `VP16_UL48`, `VP11_12_UL46`, `ICP27_UL54`. The notable exception is `ICP34.5`, which retains its canonical period. All 11 proteins are enumerated as a metadata list directly inside `phase1_complete.py`, which serves as the canonical registry — target proteins are tagged `"category": "target"` (ICP34.5, US3, pUL37) and controls `"category": "control"` (the remaining 8). One quirk to be aware of: raw IUPred3 files in `iupred3_data/` carry a doubled `.txt.txt` extension.

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L18-L33), [phase1/iupred3_data](phase1/iupred3_data/ICP27_UL54_iupred3.txt.txt)

## Supporting Assets: utils, manuscript, and Documentation

Three non-phase directories complete the layout. **`utils/`** holds the shared statistics module `power_analysis.py`, which provides `mannwhitney_power()`, `fisher_power()`, and `minimum_detectable_effect()` — simulation-based power estimates (default 10,000 simulations, `seed = 42`) used to honestly quantify how underpowered the n=3 vs n=8 hypothesis tests are. **`manuscript/`** contains the full paper draft and seven publication figures: two main figures (`Figure1_IDR_SLiM_landscape.png`, `Figure2_Interactome_Hypotheses.png`) and five supplementary (S1–S5 covering SLiM exposure, network robustness, community detection, heat diffusion, and pathway diversity). **The three protocol documents** at the root — methods, checklist, and proposal — serve as the narrative layer that the code alone does not provide.

Sources: [utils/power_analysis.py](utils/power_analysis.py#L1-L60), [README.md](README.md#L101-L124), [methods-protocol.md](methods-protocol.md#L1-L40)

![Figure 1 — IDR/SLiM landscape overview](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure1_IDR_SLiM_landscape.png?raw=true)

![Figure 2 — Interactome and hypothesis tests](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure2_Interactome_Hypotheses.png?raw=true)

The manuscript figures are the polished descendants of the working plots in each phase's `plots/` directory — for example, the Phase 3 `cns_interactome_network.png` exploration ultimately informs the publication-grade Figure 2. Comparing a working plot with its manuscript counterpart is a good exercise for understanding how the project's conclusions were assembled.

Sources: [phase3/plots](phase3/plots/cns_interactome_network.png), [phase6/plots](phase6/plots/figure2_interactome_hypotheses.png)

## Where to Go Next

You now have the complete spatial map of the repository. The natural continuation of this page is the structural deep dive: **[Six-Phase Pipeline Architecture](5-six-phase-pipeline-architecture)** explains *why* the analysis is staged this way and how information transforms between phases. If you haven't yet, the earlier pages **[Overview](1-overview)** and **[Quick Start](2-quick-start)** cover running the pipeline end-to-end, and **[Research Background and Hypotheses](3-research-background-and-hypotheses)** explains the science the layout serves. From there, follow the pipeline downstream: **[Target and Control Protein Selection](6-target-and-control-protein-selection)** begins the Phase 1 story that populates the `sequences/` and `disorder_predictions/` directories you've just mapped.
