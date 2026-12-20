

This page explains the *why* behind the HSV-CNS-Interactome project: the biological problem it attacks, the scientific paradigm it builds on, the knowledge gap it fills, and the three formal hypotheses (H1, H2, H3) that the entire six-phase pipeline exists to test. It is written for developers new to computational virology — every biological term is defined on first use, and every claim is traced to a file in this repository. By the end, you will understand exactly what question each phase of code answers and how to interpret the (deliberately honest) statistical verdicts.

Sources: [README.md](README.md#L1-L9), [research-proposal.md](research-proposal.md#L7-L9)

## The Biological Problem: Why HSV-1 Neurovirulence?

Herpes simplex virus type 1 (HSV-1) infects over **3.7 billion people** worldwide. Most infections are benign, but HSV-1 is the leading cause of sporadic viral encephalitis (HSE), with **mortality exceeding 70% if untreated**. The capacity to replicate in and damage neural tissue — called *neurovirulence* — is not a property of the whole virus but is attributable to a small set of specific viral proteins. This project focuses on three of them, established over decades of experimental work: **ICP34.5** (recruits host PP1α to undo antiviral translation shutdown, and inhibits autophagy via its Beclin-1 binding domain), **US3** (a serine/threonine kinase), and **pUL37** (a tegument protein with a disordered tail overlapping the neuroinvasion effector region). The central puzzle the project poses is simple to state and hard to answer: *what molecular features make exactly these three proteins neurovirulent when dozens of other HSV-1 proteins are not?*

Sources: [research-proposal.md](research-proposal.md#L15-L17), [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L31-L31)

The three target proteins are always analyzed **against eight control HSV-1 proteins** — ICP8/UL29, UL42, gD/US6, VP11/12/UL46, VP16/UL48, VP22/UL49, ICP27/UL54, and ICP22/US1. This 3-vs-8 design is the statistical backbone of the project: any claim that targets are "special" is only meaningful when compared against similar but non-neurovirulent proteins.

| Role | Proteins | UniProt (targets) | Why included |
|------|----------|-------------------|--------------|
| **Target** | ICP34.5, US3, pUL37 | P36313, P04413, P10218 | Established neurovirulence determinants |
| **Control** | ICP8, UL42, gD, VP11/12, VP16, VP22, ICP27, ICP22 | — | IDR-containing, functionally diverse, *not* neurovirulence factors |

Sources: [README.md](README.md#L7-L17), [research-proposal.md](research-proposal.md#L80-L89), [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L51-L53)

## The Core Paradigm: IDRs, SLiMs, and Molecular Mimicry

To understand the hypotheses you first need two definitions. An **intrinsically disordered region (IDR)** is a stretch of protein that has no fixed three-dimensional structure under physiological conditions — yet is far from functionless. **Short linear motifs (SLiMs)** are compact peptide segments of just **3–10 residues** embedded in IDRs that bind structured domains in other proteins. Because IDRs are flexible, a single viral protein can host multiple SLiMs and use them to manipulate several host pathways simultaneously. The proposal identifies three mechanism categories this enables, and they map one-to-one onto the project's three hypotheses.

Sources: [research-proposal.md](research-proposal.md#L19-L27), [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L33-L33)

| Mechanism | What it means | Viral precedent | Related hypothesis |
|-----------|---------------|-----------------|--------------------|
| **Multivalency** | One IDR engages multiple host targets simultaneously or sequentially | Many viral hub proteins | — (context) |
| **Competitive switching** | Two SLiMs in the same IDR compete for binding, forming a binary regulatory toggle | Adenovirus E1A: two tethered SLiMs bind Rb at picomolar affinity, displacing host E2F | H2 |
| **Molecular mimicry** | Viral SLiMs match host SLiM consensus sequences and competitively displace endogenous interactions | ICP34.5 Beclin-1 binding domain (residues 68–87) inhibiting neuronal autophagy | H1, H3 |

Sources: [research-proposal.md](research-proposal.md#L23-L33)

The proposal devotes special attention to two precedents because they make the paradigm concrete. First, **ICP34.5 itself** is the strongest in-HSV example: its N-terminal domain (residues ~1–147) is unstructured and contains the Beclin-1 binding domain, so a proven SLiM-mediated host interaction already lives inside a validated IDR. Second, **adenovirus E1A** proves that *competitive SLiM switching inside a viral IDR is a real, measured mechanism*, not just a plausible story. These two anchors are why the authors believed systematic computational discovery was worth attempting in HSV-1.

Sources: [research-proposal.md](research-proposal.md#L29-L33)

The following diagram connects these concepts into a single causal story — read it top-down: the virus's clinical impact is ultimately mediated by tiny motifs in unstructured regions that hijack CNS host proteins.

```mermaid
graph TB
    HSV["HSV-1<br/>3.7B infections · leading cause of viral encephalitis"] --> NV["Three neurovirulence determinants<br/>ICP34.5 · US3 · pUL37"]
    NV --> IDR["IDRs<br/>unstructured but functional regions"]
    IDR --> SLIM["SLiMs<br/>3–10 residue interaction motifs"]
    SLIM --> MIM["Molecular mimicry<br/>displace endogenous host interactions"]
    SLIM --> SW["Competitive switching<br/>motifs toggling between partners"]
    MIM --> HOST["Host CNS proteins<br/>autophagy · innate immunity · axonal transport"]
    SW --> HOST
    HOST --> Q{"Is motif content what makes<br/>these three proteins special?"}
    Q --> H1["H1: CNS-targeting score enrichment"]
    Q --> H2["H2: switch density enrichment"]
    Q --> H3["H3: CNS pathway enrichment of switches"]
```

Sources: [research-proposal.md](research-proposal.md#L15-L44)

## The Knowledge Gap the Project Targets

Prior work had established that IDRs are abundant across HSV-1/HSV-2 and enriched in signatures of positive selection, and individual functional SLiMs (like ICP34.5's Beclin-1 domain) were experimentally known. But no study had: (1) **systematically mapped SLiMs** in the neurovirulence IDRs using modern computational tools, (2) assessed whether those SLiMs are **evolutionarily conserved** across alphaherpesviruses, (3) tested whether neurovirulence proteins are **enriched for CNS-relevant SLiMs** versus comparable controls, or (4) **modeled competitive-binding architectures** that could explain multitarget host manipulation. The research proposal explicitly commits this repository to closing all four gaps — this is the bridge between the biology above and the code you will read in `phase1/` through `phase6/`.

Sources: [research-proposal.md](research-proposal.md#L35-L44), [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L35-L37)

## The Three Hypotheses: H1, H2, H3

The project compresses its ambition into three falsifiable statements, stated in escalating specificity. **H1** is the primary, broadest claim: the IDRs of ICP34.5, US3, and pUL37 encode SLiMs targeting CNS-expressed host proteins *enriched relative to non-neurovirulence controls*. **H2** narrows the mechanism: a subset of these SLiMs should sit in *competitive-binding architectures* — molecular switches analogous to the ICP34.5 Beclin-1/PP1α dual-function arrangement. **H3** is the most mechanistic: viral SLiMs should *mimic endogenous human SLiMs* to displace host-host interactions in autophagy, innate immunity, and axonal transport.

Sources: [research-proposal.md](research-proposal.md#L48-L54), [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L39-L43)

The formal verdicts, straight from the repository's final results file, are summarized below. All three were **not significant** — a point discussed honestly in the next section rather than buried.

| ID | Hypothesis | Statistical test | Result | Verdict |
|----|-----------|------------------|--------|---------|
| H1 | Neurovirulence proteins have higher CNS-targeting composite scores | Mann–Whitney U (one-sided) | p = 0.861, d = −0.41 | Not significant |
| H2 | Target proteins have higher switch density than controls | Mann–Whitney U (one-sided) | p = 0.908 | Not significant |
| H3 | Target switches preferentially involve CNS-enriched pathways | Fisher's exact (one-sided) | p = 0.054, OR = 1.23 | Not significant (borderline) |

Sources: [README.md](README.md#L11-L17), [phase6/results/hypothesis_summary.json](phase6/results/hypothesis_summary.json#L1-L38)

For beginners, two test names deserve one-line explanations. The **Mann–Whitney U test** asks whether values from one small group (3 targets) tend to be larger than values from another (8 controls), without assuming normal distributions. **Fisher's exact test** asks whether a proportion (fraction of switches touching CNS pathways) differs between two groups, computing the exact probability of the observed contingency table. Both were applied one-sided, because each hypothesis predicts a *direction* (targets higher), not just a difference.

Sources: [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L88-L112), [phase6/results/hypothesis_summary.json](phase6/results/hypothesis_summary.json#L2-L4)

## How Hypotheses Map to Code and Data

Each hypothesis is operationalized by a specific chain of phases and lands in a specific JSON artifact. H1 requires the richest evidence chain — it needs per-protein disorder maps (Phase 1), SLiM hits with composite scores (Phase 2), exposure estimates (Phase 3), and the CNS-weighted interactome (Phase 4) — before Phase 6 aggregates everything into a per-protein CNS-targeting composite. H2 and H3 both draw exclusively on Phase 5's switch catalog. The loader in `phase6_integration.py` makes this dependency chain explicit: it reads `hypothesis_test_h1_expanded.json` from Phase 4 and `hypothesis_h2_switches.json` / `hypothesis_h3_cns_switches.json` from Phase 5, then merges them into the single `hypothesis_summary.json` verdict table.

Sources: [phase6/phase6_integration.py](phase6/phase6_integration.py#L52-L66), [README.md](README.md#L44-L57)

```mermaid
flowchart LR
    P1["Phase 1<br/>Consensus IDR maps"] --> P2["Phase 2<br/>196 ELM classes · composite scores"]
    P2 --> P3["Phase 3<br/>SLiM exposure estimation"]
    P3 --> P4["Phase 4<br/>CNS-weighted interactome<br/>190 nodes · 614 edges"]
    P4 --> H1["H1 test<br/>Mann–Whitney U on<br/>composite CNS-targeting score"]
    P2 --> P5["Phase 5<br/>Switch candidate enumeration"]
    P5 --> H2["H2 test<br/>switch density<br/>Mann–Whitney U"]
    P5 --> H3["H3 test<br/>CNS pathway fraction<br/>Fisher's exact"]
    H1 --> S["phase6/results/<br/>hypothesis_summary.json"]
    H2 --> S
    H3 --> S
```

Sources: [phase6/phase6_integration.py](phase6/phase6_integration.py#L22-L66), [phase6/results/hypothesis_summary.json](phase6/results/hypothesis_summary.json#L1-L38)

The file-level mapping below tells you exactly where each hypothesis's raw numbers live, so you can re-derive any verdict from this page:

| Hypothesis | Data produced by | Primary artifact | Aggregated in |
|------------|------------------|------------------|---------------|
| H1 | Phases 1–4 | `phase4/results/hypothesis_test_h1_expanded.json` | `phase6/results/hypothesis_summary.json` |
| H2 | Phase 5 | `phase5/results/hypothesis_h2_switches.json` | `phase6/results/hypothesis_summary.json` |
| H3 | Phase 5 | `phase5/results/hypothesis_h3_cns_switches.json` | `phase6/results/hypothesis_summary.json` |

Sources: [phase6/phase6_integration.py](phase6/phase6_integration.py#L52-L66), [phase6/phase6_integration.py](phase6/phase6_integration.py#L176-L200)

Two design decisions make H1 statistically meaningful at all. First, the per-protein **CNS-targeting composite** blends three normalized signals — CNS-weighted degree, SLiM density times CNS-target fraction, and pathway diversity — into a single score per protein, giving the rank test something principled to compare. Second, and more subtly, the control set was explicitly curated as the "critical for H1 testing" ingredient: controls must contain **predicted IDRs of comparable length**, must **not** be neurovirulence determinants, and must **span functional categories** (DNA replication, capsid, envelope). Without IDR-matched controls, H1 could not distinguish "neurovirulence proteins have more motifs" from "large proteins simply have more motifs."

> [!TIP]
> The negative-control selection rule (comparable IDRs + non-neurovirulent + functionally diverse) is what makes H1 a genuine test of *neurovirulence* rather than a test of protein size or disorder content. When you later read the selection details in [Target and Control Protein Selection](6-target-and-control-protein-selection), keep in mind this statistical motivation came first.

Sources: [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L88-L96), [research-proposal.md](research-proposal.md#L85-L87), [research-proposal.md](research-proposal.md#L277-L290)

## Reading the Results: Non-Significant Is Not "No Effect"

The repository's most instructive lesson for a developer-scientist is how it interprets its own negative results. Every stochastic check was run to be reproducible (seed = 42), and each verdict carries an attached **post-hoc power analysis** — a simulation asking "how large would the true effect need to be for this sample size to detect it 80% of the time?" For the 3-vs-8 comparison, that minimum detectable effect is **d = 2.25**, an enormous effect size; H1 achieved only 11.6% power and H2 only 23%. In plain terms: the sample is far too small for a *modest but real* biological difference to be detected, so "not significant" here means "inconclusive," not "disproven."

Sources: [phase6/results/hypothesis_summary.json](phase6/results/hypothesis_summary.json#L2-L17), [README.md](README.md#L98-L108)

H3 deserves special attention because it is the closest thing to a positive signal in the dataset: p = 0.054 with odds ratio 1.23 (targets 16.9% vs controls 14.2% of switches involving CNS-enriched pathways), and the corroborating Phase 4 finding that ICP34.5 is specifically enriched for the MAPK cascade (p = 0.005) while pUL37 is enriched for innate immunity (p = 0.026). Together these support the project's final synthesized conclusion: **neurovirulence specificity arises from qualitative molecular mechanisms — specific validated mimicry strategies like ICP34.5→Beclin-1, US3→PKA, and pUL37→TRAF6 — rather than quantitative differences in IDR content, SLiM density, or pathway breadth.**

> [!TIP]
> Notice the asymmetry between H1/H2 (power ≈ 0.1–0.23, hopelessly underpowered) and H3 (power = 1.0 on its test, yet still p = 0.054). This teaches a subtle point: high statistical power means the test *would* detect effects of the assumed size — it does not manufacture significance when the observed effect is small. The borderline H3 trend is treated as suggestive, never as confirmation.

Sources: [phase6/results/hypothesis_summary.json](phase6/results/hypothesis_summary.json#L17-L38), [phase6/results/key_findings.json](phase6/results/key_findings.json#L24-L38), [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L41-L45)

The two publication figures condense this entire page visually: Figure 1 shows the IDR/SLiM landscape that motivated the hypotheses, and Figure 2 shows the interactome and hypothesis outcomes.

![Figure 1 — IDR and SLiM landscape](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure1_IDR_SLiM_landscape.png?raw=true)

![Figure 2 — Interactome and hypothesis test results](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/main/manuscript/figures/Figure2_Interactome_Hypotheses.png?raw=true)

Sources: [manuscript/manuscript_draft.md](manuscript/manuscript_draft.md#L31-L45), [phase6/results/key_findings.json](phase6/results/key_findings.json#L1-L38)

## Where to Go Next

With the scientific question and the three verdicts in hand, the natural reading path through this catalog is: first see where everything lives in [Repository Layout and Outputs](4-repository-layout-and-outputs); then understand the machine that produced the verdicts in [Six-Phase Pipeline Architecture](5-six-phase-pipeline-architecture); then drill into the evidence chains hypothesis-by-hypothesis — H1's ingredients in [Target and Control Protein Selection](6-target-and-control-protein-selection) and [Multi-Method Disorder Prediction Consensus](7-multi-method-disorder-prediction-consensus), the H2/H3 substrate in [Competitive Switch Decision Tree](18-competitive-switch-decision-tree), and the exact statistics in [Statistical Hypothesis Testing](20-statistical-hypothesis-testing) and [Post-Hoc Power Simulation](21-post-hoc-power-simulation).
