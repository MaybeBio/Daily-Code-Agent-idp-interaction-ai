

This page is the shortest path from a fresh clone of **HSV-CNS-Interactome** to a complete, verified run of the six-phase computational pipeline. It covers environment setup, the canonical execution order, per-phase verification artifacts, and the two configuration pitfalls that most commonly trip up first-time runners. No computational biology background is required to execute the pipeline — only basic Python familiarity. The repository ships with all pre-computed results, so you can either inspect finished outputs immediately or re-run the entire analysis end-to-end.

Sources: [README.md](README.md#L1-L9), [execution-checklist.md](execution-checklist.md#L255-L266)

## Prerequisites and Environment Setup

The pipeline was developed and validated on Python **3.11.8** with a standard scientific Python stack. All six entry scripts share one minimal dependency set: `numpy` is used by every phase, while `pandas`, `scipy`, `networkx`, and `matplotlib` are required from Phase 4 onward. All stochastic procedures are pinned to `seed = 42` for reproducibility, and plotting scripts call `matplotlib.use("Agg")`, so no display server is needed — the pipeline runs comfortably on a headless laptop (the reference hardware was a 16 GB RAM AMD Ryzen 7 machine).

| Component | Documented Version | Required By |
|-----------|-------------------|-------------|
| Python | 3.11.8 | All phases |
| NumPy | 2.4.6 | Phases 1–6 |
| pandas | — | Phases 4–6 |
| SciPy | 1.17.1 | Phases 4–5 |
| NetworkX | 3.6.1 | Phase 4 |
| matplotlib | (figure generation) | Phases 4–6 |

Install everything with a single command:

```bash
pip install numpy pandas scipy networkx matplotlib
```

> [!TIP]
> The README's environment table lists `localCIDER 0.1.21`, but the consolidated entry scripts do **not** import it — `phase1_complete.py` reimplements the CIDER charge-patterning metrics (FCR, NCPR, kappa, Das–Pappu classification) in pure NumPy. Your `pip install` line above is genuinely sufficient; no bioinformatics-specific packages are required.

Sources: [README.md](README.md#L107-L119), [phase1/phase1_complete.py](phase1/phase1_complete.py#L1-L17), [phase4/phase4_complete.py](phase4/phase4_complete.py#L13-L24), [phase5/phase5_switches.py](phase5/phase5_switches.py#L12-L21), [phase6/phase6_integration.py](phase6/phase6_integration.py#L12-L20)

## Know Before You Run: The Repository Ships Pre-Computed Results

Every phase directory contains its committed `results/` and `plots/` folders, which means the full analysis chain — 11 protein disorder summaries, SLiM hit catalogs, the 190-node/614-edge interactome, network analyses, switch candidates, and final hypothesis tests — is already present the moment you clone. This gives you two distinct workflows: **inspect-only mode**, where you read the JSON/CSV outputs and figures directly without executing anything, and **reproduction mode**, where you re-run all six phases sequentially to regenerate them. Both are legitimate entry points; the data management plan explicitly stores all sequences, disorder predictions, SLiM catalogs, and network files in the repository.

The essential directory layout for a runner looks like this:

```
HSV-CNS-Interactome/
├── phase1/  → phase1_complete.py      → results/ (disorder summaries, annotation matrix)
├── phase2/  → phase2_complete.py      → results/ (SLiM hits, conservation, enrichment)
├── phase3/  → phase3_structural.py    → results/ (exposure, interactome.graphml)
├── phase4/  → phase4_complete.py      → results/ (network metrics, heat diffusion)
├── phase5/  → phase5_switches.py      → results/ (switch candidates, H2/H3 tests)
├── phase6/  → phase6_integration.py   → results/ (final_project_summary.json)
└── manuscript/figures/                → Publication figures (300 DPI)
```

Sources: [README.md](README.md#L19-L76), [execution-checklist.md](execution-checklist.md#L255-L266)

## The Six-Command Execution Model

Each phase is driven by a single consolidated "complete" script that internally performs the whole stage's computation and writes its outputs — the other scripts in each phase folder (e.g., `slim_discovery.py`, `interactome_builder.py`) are the exploratory development versions. The phases are **strictly sequential** because each one consumes the previous phase's output files: Phase 2 reads Phase 1's `per_residue_annotation_matrix.csv` and `disorder_summary_v3.json` at import time, Phase 3 reads both Phase 1 and Phase 2 data, Phase 4 imports constants from `phase3/interactome_builder.py`, and Phase 6 aggregates every prior phase's summary. The canonical invocation order is documented in the README's reproduction section.

```mermaid
flowchart TD
    A["Clone repository"] --> B["Python 3.11 environment"]
    B --> C["pip install numpy pandas<br/>scipy networkx matplotlib"]
    C --> P1["Phase 1 — phase1_complete.py"]
    P1 -->|writes phase1/results/*| P2["Phase 2 — phase2_complete.py"]
    P2 -->|writes slim_hits_*.csv| P3["Phase 3 — phase3_structural.py<br/>(network optional, see below)"]
    P3 -->|writes structural context| P4["Phase 4 — phase4_complete.py"]
    P4 -->|writes network metrics| P5["Phase 5 — phase5_switches.py"]
    P5 -->|writes switch candidates| P6["Phase 6 — phase6_integration.py"]
    P6 --> V["Verify: phase6/results/<br/>final_project_summary.json"]
```

Run the entire pipeline with the six documented commands:

```bash
python phase1/phase1_complete.py
python phase2/phase2_complete.py
python phase3/phase3_structural.py
python phase4/phase4_complete.py
python phase5/phase5_switches.py
python phase6/phase6_integration.py
```

Sources: [README.md](README.md#L137-L148), [phase2/phase2_complete.py](phase2/phase2_complete.py#L60-L73), [phase2/phase2_complete.py](phase2/phase2_complete.py#L114-L117), [phase4/phase4_complete.py](phase4/phase4_complete.py#L35-L40), [phase6/phase6_integration.py](phase6/phase6_integration.py#L35-L60)

## Run and Verify Each Phase

Each phase prints a completion banner and writes a machine-readable summary you can use to confirm success. The table below maps every command to its consumed inputs and the single best verification artifact to check afterward. Note that Phase 1's summary embeds a full provenance block — method definitions, consensus rules, and confidence-tier logic — making it a self-documenting anchor for the entire downstream chain.

| Phase | Command | Consumes | Verification Artifact |
|-------|---------|----------|----------------------|
| 1 | `python phase1/phase1_complete.py` | Sequences + IUPred3 data (in repo) | `phase1/results/phase1_complete_summary.json` |
| 2 | `python phase2/phase2_complete.py` | Phase 1 annotation matrix, disorder boundaries, FASTAs | `phase2/results/phase2_complete_summary.json` |
| 3 | `python phase3/phase3_structural.py` | Phase 1 + Phase 2 results; optional AlphaFold downloads | `phase3/results/phase3_structural_summary.json` |
| 4 | `python phase4/phase4_complete.py` | Phase 2 high-confidence hits + Phase 3 interactome constants | `phase4/results/phase4_complete_summary.json` |
| 5 | `python phase5/phase5_switches.py` | Phase 2–4 results | `phase5/results/phase5_summary.json` |
| 6 | `python phase6/phase6_integration.py` | All five prior phases | `phase6/results/final_project_summary.json` + console banner `ALL 6 PHASES COMPLETE` |

Phase 1 closes by printing an eleven-row summary table (per-protein consensus IDR fraction, secondary-structure fractions, FCR/NCPR), which is the fastest visual confirmation that the pipeline's foundation is healthy. Phase 6 finishes by listing the file count of every `phase*/results` directory, so a glance at the terminal tells you the full chain completed.

Sources: [phase1/phase1_complete.py](phase1/phase1_complete.py#L799-L841), [phase6/phase6_integration.py](phase6/phase6_integration.py#L600-L617)

## Configuration Fix for Non-Windows Machines

Phases 1–3 resolve all paths portably via `os.path.dirname(os.path.abspath(__file__))`, so they run unchanged anywhere. **Phases 4, 5, and 6, however, hardcode the original developer's Windows desktop path** as their project root. If you are not running from `C:\Users\shiva\OneDrive\Desktop\HSV-CNS-Interactome`, you must edit one line in each of the three scripts before running them — otherwise Phase 4 will fail immediately when it cannot locate Phase 2's results.

| File | Line | Before (default) | After (portable) |
|------|------|------------------|------------------|
| `phase4/phase4_complete.py` | L25 | `BASE_DIR = r"C:\Users\shiva\OneDrive\Desktop\HSV-CNS-Interactome"` | `BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))` |
| `phase5/phase5_switches.py` | L23 | `BASE_DIR = r"C:\Users\shiva\OneDrive\Desktop\HSV-CNS-Interactome"` | `BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))` |
| `phase6/phase6_integration.py` | L22 | `BASE_DIR = r"C:\Users\shiva\OneDrive\Desktop\HSV-CNS-Interactome"` | `BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))` |

> [!TIP]
> This is the single most common failure point for first-time runners on macOS or Linux. The `os.path.dirname(os.path.dirname(...))` replacement mirrors the exact pattern Phases 1–3 already use, so the edited scripts remain portable for every future collaborator who clones the repository.

Sources: [phase4/phase4_complete.py](phase4/phase4_complete.py#L13-L33), [phase5/phase5_switches.py](phase5/phase5_switches.py#L23-L31), [phase6/phase6_integration.py](phase6/phase6_integration.py#L22-L32), [phase1/phase1_complete.py](phase1/phase1_complete.py#L12-L13)

## Network Access and Phase 3 Behavior

Phase 3 is the only phase that attempts an external HTTP request: it downloads AlphaFold predicted structures from the EBI server (`alphafold.ebi.ac.uk`) to extract per-residue pLDDT confidence scores, caching each PDB under `phase3/alphafold_data/` on first success. The download is wrapped in graceful error handling — if the fetch fails or a structure is not available, the function returns `None` and the phase continues rather than crashing. This fallback matters because AlphaFold entries do not exist for HSV-1 proteins, and the pipeline explicitly documents that exposure estimates degrade to sequence-based calculations in that case. Practically: with internet access Phase 3 uses the cached/downloaded models where available; without it, the run still completes.

> [!TIP]
> Do not be alarmed if you see repeated `AlphaFold not available for <accession>` messages during Phase 3 — this is the designed degradation path, not an error. The Phase 6 summary openly lists "No AlphaFold structures for HSV-1 proteins" as a study limitation, which is why the structural exposure analysis is sequence-based.

Sources: [phase3/phase3_structural.py](phase3/phase3_structural.py#L1-L21), [phase3/phase3_structural.py](phase3/phase3_structural.py#L93-L107), [phase6/phase6_integration.py](phase6/phase6_integration.py#L590-L597)

## Inspect Results Without Running Anything

If your goal is to understand the findings rather than reproduce the compute, start at the top of the output hierarchy. `phase6/results/final_project_summary.json` is the single-file synthesis of the entire project: it records the six completed phases, the target/control split, per-phase method descriptions, all three hypothesis test results, significant per-protein pathway enrichments, and the study limitations. The headline result: all three hypotheses (H1 CNS-targeting scores, H2 switch density, H3 CNS pathway enrichment) tested non-significant — but the accompanying post-hoc power analysis shows the comparison was severely underpowered (n = 3 targets vs n = 8 controls, MDE = d = 2.25 for 80% power), and H3 approached significance (p = 0.054, OR = 1.23).

| ID | Hypothesis | Test | Result |
|----|-----------|------|--------|
| H1 | Neurovirulence proteins have higher CNS-targeting composite scores | Mann–Whitney U | p = 0.861 (n.s.) |
| H2 | Target proteins have higher switch density than controls | Mann–Whitney U | p = 0.908 (n.s.) |
| H3 | Target switches preferentially involve CNS-enriched pathways | Fisher's exact | p = 0.054 (n.s.) |

The publication-quality figures distill this further — Figure 1 maps the IDR/SLiM landscape and Figure 2 visualizes the interactome and hypothesis tests:

![Figure 1 — IDR and SLiM landscape](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure1_IDR_SLiM_landscape.png?raw=true)

![Figure 2 — Interactome and hypothesis tests](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure2_Interactome_Hypotheses.png?raw=true)

Sources: [README.md](README.md#L11-L17), [README.md](README.md#L100-L105), [phase6/phase6_integration.py](phase6/phase6_integration.py#L560-L617)

## Troubleshooting

The failure modes below account for nearly all first-run issues. Each maps directly to the configuration details covered above.

| Symptom | Cause | Fix |
|---------|-------|-----|
| `ModuleNotFoundError: pandas` / `networkx` / `scipy` / `matplotlib` | Environment missing packages used from Phase 4 onward | `pip install numpy pandas scipy networkx matplotlib` |
| `FileNotFoundError` on `phase1\results\...` when running Phase 4/5/6 | Hardcoded Windows `BASE_DIR` (see portability section) | Edit L25/L23/L22 in the three scripts to a portable path |
| `KeyError` or empty `IDR_MAP` when running Phase 2 alone | Phase 2 loads `phase1/results/disorder_summary_v3.json` at import time | Run Phase 1 first (or confirm committed files are present) |
| Repeated `AlphaFold not available for ...` messages in Phase 3 | AlphaFold DB has no HSV-1 entries, or no internet | Expected behavior — phase degrades to sequence-based exposure estimates |
| Plots missing after run on a headless server | Misconception that a display is needed | Not an issue — all scripts use the `Agg` backend and write PNGs to disk |
| Results differ between runs | Truly random behavior | None expected — all stochastic steps are seeded (`seed = 42`) |

Sources: [README.md](README.md#L107-L119), [phase2/phase2_complete.py](phase2/phase2_complete.py#L114-L117), [phase3/phase3_structural.py](phase3/phase3_structural.py#L96-L107), [phase4/phase4_complete.py](phase4/phase4_complete.py#L20-L22)

## Where to Go Next

Once your pipeline runs (or while inspecting pre-computed results), the natural reading progression through this documentation follows the data itself. Start with the scientific motivation — why ICP34.5, US3, and pUL37 were chosen and what H1–H3 predict — then map the codebase onto the six phases before diving into any individual method. The original research planning document is also useful context for understanding why the phases are ordered the way they are, including the mid-project decision points that shaped the final analysis.

1. **[Research Background and Hypotheses](3-research-background-and-hypotheses)** — the three hypotheses you just saw tested, in full biological context.
2. **[Repository Layout and Outputs](4-repository-layout-and-outputs)** — a guided tour of every directory your run just populated.
3. **[Six-Phase Pipeline Architecture](5-six-phase-pipeline-architecture)** — how the six entry scripts compose into one analysis system.
4. **[Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus)** — deep dive into the Phase 1 script you just executed.
5. **[Statistical Hypothesis Testing](20-statistical-hypothesis-testing)** — how H1–H3 were evaluated, including the power simulation behind the "underpowered" conclusion.
6. **[Reproducibility Practices](24-reproducibility-practices)** — seeding strategy and data management guarantees for your own extensions.
