

This page introduces the **HSV-CNS-Interactome** repository: what scientific question it answers, which proteins it studies, how its six-phase computational pipeline is organized, and where to go next in the documentation. It is written for beginners — no prior knowledge of computational virology is assumed, and every specialized term is defined on first use. For hands-on execution instructions, jump ahead to [Quick Start](2-quick-start).

## What Is This Repository?

**HSV-CNS-Interactome** is a computational biology project investigating how three neurovirulence proteins of Herpes Simplex Virus type 1 (HSV-1) — the viruses' ability to cause severe neurological disease — exploit **intrinsically disordered regions (IDRs)** and **short linear motifs (SLiMs)** to hijack host central nervous system (CNS) signaling pathways. An IDR is a segment of a protein that does not fold into a rigid 3D structure but instead stays flexible, acting as a docking platform; a SLiM is a short (3–10 residue) peptide pattern within such a region that binds structured domains in host proteins. The project systematically analyzes three HSV-1 neurovirulence-associated proteins — **ICP34.5** (P36313), **US3** (P04413), and **pUL37** (P10218) — against eight control HSV-1 proteins using a six-phase computational pipeline that integrates disorder prediction, motif scanning, structural context, and network analysis.

Sources: [README.md](/README.md#L1-L11), [research-proposal.md](/research-proposal.md#L24-L47)

## The Research Question and Hypotheses

The guiding premise is the **IDR–SLiM paradigm** in viral pathogenesis: viral proteins use disordered regions to encode mimicry motifs that competitively displace endogenous host-host interactions — a mechanism proven in adenovirus E1A and evident in ICP34.5's known dual function against autophagy (via Beclin-1) and protein synthesis shut-off. The proposal frames this as three formal, testable hypotheses, each paired with a specific statistical test:

| ID | Hypothesis | Test | Result |
|----|-----------|------|--------|
| **H1** | Neurovirulence proteins have higher CNS-targeting composite scores | Mann–Whitney U | p = 0.861 (n.s.) |
| **H2** | Target proteins have higher switch density than controls | Mann–Whitney U | p = 0.908 (n.s.) |
| **H3** | Target switches preferentially involve CNS-enriched pathways | Fisher's exact | p = 0.054 (n.s.) |

Although all three hypotheses came back non-significant, the study's post-hoc analysis revealed it was severely underpowered (n = 3 targets vs. n = 8 controls; the minimum detectable effect is d = 2.25 for 80% power), making the results inconclusive rather than refuting — an important scientific nuance covered in depth in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing) and [Post-Hoc Power Simulation](21-post-hoc-power-simulation).

Sources: [research-proposal.md](/research-proposal.md#L29-L55), [README.md](/README.md#L11-L17), [README.md](/README.md#L100-L105)

![Figure 1 — IDR and SLiM landscape](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure1_IDR_SLiM_landscape.png?raw=true)

*Figure 1: The per-residue disorder and SLiM landscape across the 11 analyzed HSV-1 proteins — the visual summary of the entire analysis.*

## The Protein Panel: 3 Targets vs. 8 Controls

The study design centers on a **target-versus-control comparison**. The three target proteins are established neurovirulence determinants with literature-documented disordered regions; the eight controls are HSV-1 proteins chosen to have comparable IDR content but *no* neurovirulence role, spanning diverse functional classes (tegument, envelope, DNA replication, regulation). This matched design is what makes hypothesis H1 statistically testable.

| Protein | Gene | UniProt | Biological Role | Category |
|---------|------|---------|-----------------|----------|
| ICP34.5 | RL1 | P36313 | Antagonizes autophagy (Beclin-1 binding) and protein synthesis shutoff (PP1α) | **Target** |
| US3 | US3 | P04413 | Serine/threonine kinase; anti-apoptotic signaling | **Target** |
| pUL37 | UL37 | P10218 | Tegument protein; blocks innate immune signaling (TRAF6) | **Target** |
| ICP8 (UL29) | UL29 | P04296 | ssDNA-binding, large N-terminal IDR | Control |
| UL42 | UL42 | P10186 | Polymerase processivity factor | Control |
| gD (US6) | US6 | P57083 | Envelope glycoprotein, flexible N-terminus | Control |
| VP11/12 (UL46) | UL46 | P10228 | Tegument phosphoprotein | Control |
| VP16 (UL48) | UL48 | P06492 | Transactivator with known acidic IDR | Control |
| VP22 (UL49) | UL49 | P10216 | Tegument, intercellular spread | Control |
| ICP27 (UL54) | UL54 | P10238 | mRNA export, RGG-box IDR | Control |
| ICP22 (US1) | US1 | P04485 | Regulatory protein | Control |

The full selection criteria (IDR ≥ 30 residues, non-neurovirulence, functional diversity) and the complete protein table are detailed in [Target and Control Protein Selection](6-target-and-control-protein-selection).

Sources: [README.md](/README.md#L121-L135), [methods-protocol.md](/methods-protocol.md#L1-L40), [research-proposal.md](/research-proposal.md#L75-L100)

## Architecture: The Six-Phase Pipeline

The repository is organized as a **sequential six-phase pipeline** where each phase consumes the previous phase's outputs and produces structured results (`results/`) and visualizations (`plots/`). Data flows from raw protein sequences to a fully integrated, hypothesis-tested interactome model:

```mermaid
flowchart TD
    S["HSV-1 protein sequences<br/>3 targets + 8 controls"] --> P1

    subgraph P1["Phase 1 · Dataset & Disorder Mapping"]
        direction LR
        P1a["Consensus IDR prediction<br/>IUPred3 + metapredict + pLDDT<br/>(≥ 2/3 agreement)"] --> P1b["Charge patterning<br/>localCIDER"]
    end

    P1 --> P2
    subgraph P2["Phase 2 · SLiM Discovery"]
        direction LR
        P2a["Regex scan vs. 196 ELM<br/>motif classes"] --> P2b["Composite scoring +<br/>ortholog conservation"]
    end

    P2 --> P3
    subgraph P3["Phase 3 · Structure & Interactome"]
        direction LR
        P3a["pLDDT-based<br/>accessibility estimation"] --> P3b["SLiM–domain mapping →<br/>CNS-weighted bipartite network<br/>(190 nodes · 614 edges)"]
    end

    P3 --> P4
    subgraph P4["Phase 4 · Network Biology"]
        direction LR
        P4a["Community detection +<br/>hub/bottleneck analysis"] --> P4b["Heat diffusion perturbation<br/>+ robustness"]
    end

    P4 --> P5
    subgraph P5["Phase 5 · Molecular Switches"]
        direction LR
        P5a["Competitive binding<br/>decision tree<br/>(overlap ≤ 10 residues)"] --> P5b["Switch classification<br/>H2 / H3 testing"]
    end

    P5 --> P6
    subgraph P6["Phase 6 · Integration & Statistics"]
        direction LR
        P6a["Hypothesis testing<br/>H1 · H2 · H3"] --> P6b["Power simulation<br/>+ publication figures"]
    end

    P6 --> O["Manuscript<br/>+ 300 DPI figures"]
```

Each phase has a single entry-point script, so the entire analysis reproduces by running six commands in order:

```bash
python phase1/phase1_complete.py
python phase2/phase2_complete.py
python phase3/phase3_structural.py
python phase4/phase4_complete.py
python phase5/phase5_switches.py
python phase6/phase6_integration.py
```

The phase-by-phase deliverables, key algorithms (including the SLiM composite scoring formula Sᵢ = 0.30·f_dis + 0.20·f_acc + 0.20·f_con + 0.15·f_flex + 0.15·f_cns), and inter-phase data contracts are unpacked in [Six-Phase Pipeline Architecture](5-six-phase-pipeline-architecture).

Sources: [README.md](/README.md#L78-L98), [README.md](/README.md#L137-L148), [phase6_integration.py](/phase6/phase6_integration.py#L1-L31)

## Repository at a Glance

Every phase follows the same internal convention — scripts at the top level, machine-readable outputs in `results/`, figures in `plots/` — so once you understand one phase directory, you can navigate them all. Supporting materials sit at the root: the original research proposal, a detailed methods protocol, an execution checklist, a manuscript draft with publication figures, and shared utilities.

```
HSV-CNS-Interactome/
├── phase1/          # IDR prediction & charge patterning
├── phase2/          # SLiM scanning (ELM database) & conservation
├── phase3/          # Structural context & interactome building
├── phase4/          # Network analysis & perturbation modeling
├── phase5/          # Competitive binding & switch candidates
├── phase6/          # Cross-phase integration & final analysis
├── manuscript/      # manuscript_draft.md + 7 publication figures
├── utils/           # power_analysis.py (post-hoc power simulation)
├── methods-protocol.md      # Ready-to-execute computational steps
├── research-proposal.md     # Original research proposal
└── execution-checklist.md   # Phase execution tracking
```

A complete annotated walkthrough of every directory and output file is provided in [Repository Layout and Outputs](4-repository-layout-and-outputs).

Sources: [README.md](/README.md#L19-L76)

## Key Findings at a Glance

Despite the non-significant hypothesis tests, the pipeline produced substantial mechanistic insight. The figure below (Figure 2) summarizes the interactome and the hypothesis outcomes:

![Figure 2 — Interactome and hypothesis tests](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure2_Interactome_Hypotheses.png?raw=true)

| Phase | What Was Measured | Headline Result |
|-------|-------------------|-----------------|
| 1 | Disorder fraction across 11 proteins | **ICP34.5 is 64.9% disordered** — the highest of all proteins; US3 = 26.6%, pUL37 = 12.9% |
| 2 | SLiM discovery | **626 high-confidence hits** (164 in targets) from 196 ELM motif classes |
| 3 | Structural accessibility | **548 exposed + 1,496 moderately exposed** SLiMs; 42 strongly competing pairs |
| 4 | CNS interactome | **190 nodes / 614 edges** bipartite network; 4 communities; ICP34.5 enriched for MAPK cascade (p = 0.005), pUL37 for innate immunity (p = 0.026) |
| 5 | Competitive switches | **3,695 switch candidates** (3,542 high-confidence), including literature-validated ICP34.5–Beclin1, US3–PKA, and pUL37–TRAF6 switches |
| 6 | Hypothesis tests | H1 p = 0.861, H2 p = 0.908, H3 p = 0.054 — all non-significant; **achieved power as low as 0.116** |

The most scientifically valuable takeaway is the framing of the negative result: neurovirulence specificity appears to arise from *qualitative* molecular mechanisms (specific partners such as Beclin-1, PP1, TRAF6, BAD) rather than from *quantitative* differences in CNS-targeting breadth — but the severe underpowering (n = 3 vs. n = 8) means this remains inconclusive. The full synthesis lives in [Cross-Phase Integration and Reporting](22-cross-phase-integration-and-reporting) and [Publication Figures and Manuscript](23-publication-figures-and-manuscript).

> [!TIP]
> Every stochastic procedure in this repository (permutation tests, power simulation) uses a fixed random seed of `seed = 42`, and phases must be run strictly sequentially — later phases read JSON/CSV outputs written by earlier ones, so re-running out of order will fail or produce stale results.

Sources: [key_findings.json](/phase6/results/key_findings.json#L1-L38), [hypothesis_summary.json](/phase6/results/hypothesis_summary.json#L1-L38), [README.md](/README.md#L100-L105)

## Environment and Reproducibility

The analysis was designed to run on modest hardware (AMD Ryzen 7 7840HS, 16 GB RAM) with a standard scientific Python stack — no GPU or cluster is required:

| Component | Version |
|-----------|---------|
| Python | 3.11.8 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
| NetworkX | 3.6.1 |
| localCIDER | 0.1.21 |
| matplotlib | figure generation |

Environment setup commands and dependency details are covered step-by-step in [Quick Start](2-quick-start), and the broader reproducibility practices (fixed seeds, intermediate artifacts, provenance conventions) are documented in [Reproducibility Practices](24-reproducibility-practices).

Sources: [README.md](/README.md#L107-L119)

## Suggested Reading Path

For a beginner, the documentation follows a deliberate progression from orientation to deep technical detail:

1. **[Quick Start](2-quick-start)** — set up the environment and run the pipeline end-to-end
2. **[Research Background and Hypotheses](3-research-background-and-hypotheses)** — the virology and motivation behind H1/H2/H3
3. **[Repository Layout and Outputs](4-repository-layout-and-outputs)** — a file-by-file map of every directory
4. **[Six-Phase Pipeline Architecture](5-six-phase-pipeline-architecture)** — how the phases connect before diving into any single phase
5. Deep dives, in pipeline order: [Target and Control Protein Selection](6-target-and-control-protein-selection) → [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus) → [ELM Motif Regex Database](9-elm-motif-regex-database) → [CNS-Weighted Bipartite Interactome](14-cns-weighted-bipartite-interactome) → [Competitive Switch Decision Tree](18-competitive-switch-decision-tree) → [Statistical Hypothesis Testing](20-statistical-hypothesis-testing)

> [!TIP]
> The single best mental model for this repository: it is a *hypothesis-testing machine* wrapped around a *feature-extraction pipeline*. Phases 1–5 manufacture quantifiable features (disorder, motifs, accessibility, network position, switch architectures), and Phase 6 converts those features into formal statistical verdicts — reading the deep-dive pages in pipeline order mirrors exactly how the data was produced.
