

This page documents the antibody-specific portion of the `awesome-AI4MolConformation-MD` curated list — a GPL-licensed, single-README collection of over 5,000 lines cataloguing AI and deep-learning resources for molecular conformation and dynamics. Antibodies receive two dedicated sections: **Antibody conformational dynamics** (ensemble generation and CDR-loop flexibility) and **Antibody-Protein conformational dynamics** (complex-level interaction analysis). This page walks you through what each section contains, how the entries are structured, and where antibody work connects to the broader method-oriented chapters of the catalog.

Sources: [README.md](/README.md#L1-L10), [README.md](/README.md#L3-L4)

## Why Antibodies Get Their Own Chapter

The repository's scope statement explicitly names antibodies alongside small molecules, RNA, peptides, proteins, enzymes, and PPIs as first-class molecule types. Structurally, antibodies pose a distinct modeling challenge that justifies this separation: their antigen-binding paratope is defined by six hypervariable **CDR (complementarity-determining region) loops**, whose conformational plasticity governs recognition. The curated list reflects this by tracking antibody resources on two orthogonal levels — the *isolated antibody* (how flexible is the binder itself?) and the *antibody in complex* (how does binding reshape the dynamics?).

Sources: [README.md](/README.md#L3-L4), [figure/README](/figure/README#L1-L2)

## Position in the Repository Architecture

The README is organized into two top-level taxonomies. The first, *Deep Learning–molecular conformations*, classifies by **method family** (AlphaFold-based, diffusion, flow, VAE, GNN, and so on). The second, *Molecular conformational dynamics by methods* — which this page belongs to — classifies by **molecule type**. Within that molecule-type chapter, the antibody sections occupy specific, verifiable positions: `Antibody conformational dynamics` sits between the Enzymes and Ligand-Protein sections, while `Antibody-Protein conformational dynamics` sits between the PPI and Nucleic acid-Protein sections.

The following diagram maps the molecule-type chapter; the two antibody-highlighted nodes are covered here:

```mermaid
graph TD
    A["Molecular conformational dynamics<br/>by molecule type"] --> B["Small molecule"]
    A --> C["RNA"]
    A --> D["Peptide"]
    A --> E["Protein"]
    A --> F["Enzymes"]
    A --> G["Antibody"]
    A --> H["Ligand-Protein"]
    A --> I["PPI"]
    A --> J["Antibody-Protein"]
    A --> K["Nucleic acid-Protein"]
    A --> L["Nucleic acid-Ligand"]
    A --> M["Material ensembles"]
    style G fill:#FFE08A
    style J fill:#FFE08A
```

For orientation, the repository banner — *AlphaFold reveals the structure of the protein universe* — frames the broader protein-structure context in which antibody modeling sits:

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

The two sections and their locations in the file:

| Section | README anchor | Entry count | Neighbors |
|---|---|---|---|
| Antibody conformational dynamics | `#antibody-conformational-dynamics` | 2 | Enzymes (before), Ligand-Protein (after) |
| Antibody-Protein conformational dynamics | `#antibody-protein-conformational-dynamics` | 2 | PPI (before), Nucleic acid-Protein (after) |

Sources: [README.md](/README.md#L30-L38), [README.md](/README.md#L4572-L4641), [README.md](/README.md#L4733-L4834), [README.md](/README.md#L7)

## Section 1: Antibody Conformational Dynamics — Ensembles and CDR Flexibility

This section holds two entries representing the two dominant research paradigms for isolated antibodies. The first, **Rapid generation of antibody conformational ensembles using machine learning** (Rao et al., bioRxiv 2026, a 15-author team including Bonneau, Watkins, and Dreyer), addresses full-antibody ensemble generation. The second, **AbFlex: Predicting the conformational flexibility of antibody CDRs** (Spoendlin, Wong, Georges, Bujotzek, and Charlotte Deane, ICML'24 Workshop ML for Life and Material Science), targets the narrower but therapeutically critical question of *which* CDR loops are flexible, published at an ML venue rather than a structural-biology journal — a signal of how antibody dynamics work increasingly lives at the ML/biology interface.

| Entry | Year | Focus | Granularity | Venue / Link | Artifact availability |
|---|---|---|---|---|---|
| Rapid generation of antibody conformational ensembles using machine learning | 2026 | Full-antibody ensemble generation | Whole antibody, many conformers | [bioRxiv](https://doi.org/10.64898/2026.11.06.764889) | Publication only (no code/data link listed) |
| AbFlex: Predicting the conformational flexibility of antibody CDRs | 2024 | CDR-loop flexibility prediction | Loop / residue level | [ICML'24 Workshop (OpenReview)](https://openreview.net/forum?id=or4tArwd5a) | Code link resolves to the OpenReview forum |

The conceptual pipeline these entries describe — from sequence to ensemble to per-loop flexibility scores, and onward into complex-level analysis — can be visualized as:

```mermaid
graph LR
    S["Antibody sequence"] --> E["ML ensemble generator<br/>Rao et al. 2026"]
    E --> C["Conformational ensemble"]
    C --> F["CDR flexibility scoring<br/>AbFlex 2024"]
    C --> M["Complex-level MD<br/>Antibody-Protein section"]
    M --> H["Interaction hotspots and<br/>pH-dependent recognition"]
```

> [!TIP]
> AbFlex lists its `code` link as the same OpenReview forum URL as its venue link. This is a recurring pattern in this curated list: some entries route artifact links to publication pages rather than GitHub repositories. Before planning any reuse, verify that the linked artifact actually resolves to runnable code.

Sources: [README.md](/README.md#L4616-L4632), [README.md](/README.md#L35)

## Section 2: Antibody-Protein Conformational Dynamics

The second antibody section shifts granularity from the binder to the **bound complex**, where the antibody is one partner in an interaction. It contains two entries. **Computational Mapping of Conformational Dynamics and Interaction Hotspots of Human VISTA with pH-Selective Antibodies** (Ly, Ramgoolam, and Ganesan, *Biochemistry* 2025) maps how dynamics and interaction hotspots behave for a pH-dependent immune-checkpoint antibody. **Using Short Molecular Dynamics Simulations to Determine the Important Features of Interactions in Antibody–Protein Complexes** (Richard and Pantazes, *Proteins* 2024) proposes short-MD simulations as a practical probe of complex interaction features — a deliberate trade of simulation length for throughput.

| Entry | Year | System | Method emphasis | Venue |
|---|---|---|---|---|
| Computational Mapping of Conformational Dynamics and Interaction Hotspots of Human VISTA with pH-Selective Antibodies | 2025 | Human VISTA + pH-selective antibodies | Dynamics + hotspot mapping | [Biochemistry](https://doi.org/10.1021/acs.biochem.4c00863) |
| Using Short MD Simulations to Determine Important Interaction Features in Antibody–Protein Complexes | 2024 | Antibody–protein complexes | Short-duration MD simulations | [Proteins](https://doi.org/10.1002/prot.26773) |

If your interest is the *complex* rather than the antibody itself — protein–protein interfaces, cofolding, multiscale complex potentials — the broader resources live in the neighboring chapter page [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions). The antibody section here is intentionally scoped to entries where the antibody perspective is the organizing principle.

Sources: [README.md](/README.md#L4815-L4826), [README.md](/README.md#L37)

## Classification Logic: The Method–Molecule Dual Axis

A key to navigating this repository is understanding that antibody work can legitimately appear in two places. The molecule-type axis (pages 23–28) collects entries *about a molecule class*; the method-family axis (pages 16–22) collects entries *about a generative technique*, some of which will use antibodies as a case study. This page is the filter on the molecule-type axis; the method pages constitute the orthogonal axis.

```mermaid
graph TD
    subgraph MA["Method-family axis"]
        direction LR
        A1["AlphaFold-based"] --- A2["Diffusion and Score"] --- A3["GNN and Transformer"] --- A4["Flow Matching"]
    end
    subgraph DA["Molecule-type axis"]
        direction LR
        B1["Small molecule and Peptide"] --- B2["Protein and Enzyme"] --- B3["Antibody"] --- B4["RNA"] --- B5["Complexes"]
    end
    B3 -. "intersection:<br/>antibody-specific entries" .- MA
```

Practically, this means that when you are building an antibody-modeling toolchain, you should treat this page as the antibody-anchored reading list, then cross-reference the method chapters to catch generative-backbone papers whose benchmarks happen to include antibody targets:

- [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) — for folding-model-based sampling strategies
- [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) — for generative denoising approaches to structure ensembles
- [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) — for the neural architectures underlying the entries above
- [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) — for protein-general ensemble methods applicable to antibodies

Sources: [README.md](/README.md#L15-L28), [README.md](/README.md#L30-L38)

## Anatomy of a Catalog Entry

Every entry in both antibody sections follows the repository's uniform bullet format. Learning this anatomy lets you parse entries mechanically — useful if you're writing a scraper or a link checker for the list:

| Field | Pattern | Example (AbFlex entry) |
|---|---|---|
| Title | Bold text, closed by a bracketed year | `**AbFlex: Predicting the conformational flexibility of antibody CDRs** [2024]` |
| Authors | Comma-separated list on its own line | Spoendlin, Wong, Georges, Bujotzek, Deane |
| Venue + DOI | Linked venue/journal name with year | `ICML'24 Workshop ... (2024)` → OpenReview |
| Artifacts | Optional trailing links | `[code](...)` — here pointing to OpenReview |

> [!TIP]
> The repository contains verifiable cross-section and intra-section duplicates elsewhere in the list (for example, a review appears twice back-to-back at lines 59–65, and the L2 β-lactamase deep-learning study appears under both the Protein section at lines 4475–4477 and the Enzymes section at lines 4605–4607). The two antibody sections themselves are duplicate-free, but if you programmatically extract entries, deduplicate on DOI rather than on title text.

Sources: [README.md](/README.md#L4630-L4632), [README.md](/README.md#L55-L65), [README.md](/README.md#L4475-L4477), [README.md](/README.md#L4605-L4607)

## Research Paradigm Comparison

Pulling the four antibody entries together reveals three distinct questions the curated list tracks, spanning three levels of structural granularity:

| Paradigm | Core question | Representative entry | Granularity | Publication venue type |
|---|---|---|---|---|
| Ensemble generation | What conformations can this antibody adopt? | Rao et al. (2026) | Whole antibody | Preprint (bioRxiv) |
| Flexibility prediction | Which CDR loops move, and how much? | AbFlex (2024) | Loop / residue | ML workshop (ICML'24) |
| Complex dynamics | How does antigen binding reshape the energy landscape? | VISTA mapping (2025); Richard & Pantazes (2024) | Complex / interface | Journals (*Biochemistry*, *Proteins*) |

Note the venue spread — preprint, ML workshop, and two journals — which reflects the field's current stage: antibody ensemble methods are still maturing, so the list captures work across the full publication spectrum rather than only peer-reviewed journals.

Sources: [README.md](/README.md#L4616-L4632), [README.md](/README.md#L4815-L4826)

## Suggested Reading Path

Because this page sits at the intersection of the application-domain and method chapters, the most efficient progression for an intermediate developer is to first understand the list's layout, then load the protein-general dynamics context that antibody methods build upon, then specialize:

```mermaid
graph TD
    O["Overview<br/>1-overview"] --> N["Navigating the Curated List<br/>2-navigating-the-curated-list"]
    N --> MD["Molecular Dynamics Fundamentals<br/>6-molecular-dynamics-fundamentals"]
    MD --> P["Protein and Enzyme Dynamics<br/>24-protein-and-enzyme-dynamics"]
    P --> A["Antibody Conformational Dynamics<br/>26 — this page"]
    A --> M16["AlphaFold-Based Conformation Sampling<br/>16-alphafold-based-conformation-sampling"]
    A --> M19["Diffusion and Score-Based Models<br/>19-diffusion-and-score-based-models"]
    A --> C27["Biomolecular Complexes and Interactions<br/>27-biomolecular-complexes-and-interactions"]
    C27 --> M28["Materials and Polymer Ensembles<br/>28-materials-and-polymer-ensembles"]
```

Three practical next steps: continue forward through the molecule-type chapter to [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) if antigen binding is your focus; move to [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) or [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) if you need the underlying generative machinery; or survey the foundational context in [Reviews & Survey Literature](4-reviews-and-survey-literature) and [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) before committing to a specific method. The repository is marked **"Updating ..."** at its header, so revisit the antibody sections for newly catalogued entries.
