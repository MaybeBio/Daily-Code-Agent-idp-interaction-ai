

This page documents the **RNA conformational dynamics** portion of the `awesome-AI4MolConformation-MD` catalog — a curated, README-driven collection tracking how generative AI and deep learning reshape RNA and nucleic acid structural modeling. The repository itself is intentionally minimal: a single `README.md` (5,078 lines) is the entire data layer, and this page maps to one precisely bounded section of it. Here you will find how the catalog organizes RNA-specific resources, a full taxonomy of the 13 curated entries spanning 2018–2026, and the methodological paradigms they embody — with clear signposting for where related content (RNA–protein complexes, nucleic-acid force fields, coarse-grained RNA) lives in sibling pages.

Sources: [README.md](README.md#L3-L10), [README.md](README.md#L3718-L3724)

## Where This Page Sits in the Catalog's Architecture

The README splits its content into two top-level hierarchies: **Deep Learning-molecular conformations** (organized by *algorithmic method*) and **Molecular conformational dynamics by methods** (organized by *molecule type*). This page draws exclusively from the second hierarchy — the molecule-type axis — which begins at the `Molecular conformational dynamics` header and immediately precedes the peptide/protein/antibody sections. This dual-axis design means an RNA-focused developer navigates vertically (molecule type) for domain content and horizontally (method type) for algorithmic depth; understanding this lattice is the key to using the catalog efficiently.

Sources: [README.md](README.md#L30-L38), [README.md](README.md#L2851-L2885), [README.md](README.md#L3718-L3724)

```mermaid
flowchart TD
    A[awesome-AI4MolConformation-MD README] --> B[Deep Learning-molecular conformations<br/>organized by METHOD]
    A --> C[Molecular conformational dynamics<br/>organized by MOLECULE TYPE]
    C --> D[Small molecule]
    C --> E[RNA conformational dynamics<br/>THIS PAGE]
    C --> F[Peptide]
    C --> G[Protein]
    C --> H[Antibody / Enzymes]
    C --> I[Complexes: RNA-Peptide, NA-Protein,<br/>NA-Ligand → Page 27]
    E --> J[Hybrid physics-ML]
    E --> K[Generative ensemble models]
    E --> L[Experiment-integrated learning]
    E --> M[Reduced-dimensionality models]
    B -.horizontal axis.-> N[AlphaFold-based / VAE / GNN /<br/>Diffusion / Flow / GNN pages]
```

## Scope Boundary: What Is — and Is Not — Here

The catalog maintains strict section hygiene. The pure `RNA conformational dynamics` section (13 entries) covers *single-chain RNA structure, ensembles, and folding dynamics*. RNA participating in **complexes** is deliberately routed elsewhere: `RNA-Peptide conformational dynamics` (1 entry), `Nucleic acid-Protein conformational dynamics` (3 entries, including RPDynaFlow conditional flow matching), and `Nucleic acid-Ligand conformational dynamics` (5 entries, including riboswitch and aptamer studies) all belong to the [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) page. Likewise, `RNA phase separation with Martini 3` sits in the coarse-grained section and maps to [Coarse-Grained MD Resources](11-coarse-grained-md-resources). If your workload involves RNA bound to anything, follow those cross-references rather than expecting them here.

Sources: [README.md](README.md#L4798-L4807), [README.md](README.md#L4834-L4856), [README.md](README.md#L4866-L4890), [README.md](README.md#L870-L872)

## The Curated Entry Inventory

The section is compact but dense: 13 entries spanning eight years, with a heavy 2026 weighting (9 of 13 entries) that signals a field in rapid acceleration. Note the recurring anchor systems — RNA hairpins, adenine dimers, tetranucleotides, tRNA — which serve as de facto benchmarks for the domain. Roughly half of the entries ship executable code, which matters for intermediate developers evaluating reproducibility before investing engineering time.

| Entry | Year | Paradigm | Artifact |
|-------|------|----------|----------|
| BPQ_RNA (quantum-classical 2D prediction + modifications) | 2026 | Hybrid physics-ML | Code (GitHub) |
| Multipolar electrostatics via Gaussian Process Regression | 2026 | ML-augmented physics | Data (Zenodo) |
| Nonadditive tRNA core modification effects | 2026 | MD + chemical biology | Data (Zenodo) |
| REVEAL: AI-guided ensemble validation landscapes | 2026 | Generative/validation | Code (GitHub) |
| RNA hairpin topology, landscapes, folding kinetics | 2026 | Enhanced sampling + ML | Code (GitHub) |
| Enhanced-sampling MD for rare functional RNA conformers | 2026 | Enhanced sampling + ML | Code (GitHub) |
| Adenine RNA dimer transitions via ML potentials | 2026 | Neural network potentials | Data (Zenodo) |
| PlanarFold: 2D coarse-grained RNA model | 2026 | Reduced dimensionality | Code + Data |
| DynaRNA: diffusion-based ensemble generation | 2025 | Generative (diffusion) | Paper only |
| RNA conformers from AFM + deep neural networks | 2025 | Experiment-integrated | Data (Zenodo) |
| RNA conformers from AFM + deep neural networks | 2024 | Experiment-integrated | Data (Zenodo) |
| Power and challenges of atomistic MD for RNA | 2024 | Survey/critique | Paper only |
| RNA oligonucleotide ensembles via NMR + simulation | 2018 | Experiment-integrated | Code + Data |

Sources: [README.md](README.md#L3856-L3913)

## Methodological Paradigms in the RNA Section

Four coherent paradigms emerge from the inventory, and they map cleanly onto the catalog's method-axis pages. **Hybrid physics-ML** approaches couple quantum or classical mechanics with learned corrections — BPQ_RNA embeds thermodynamic base-pairing information in a quantum-classical loop, while the adenine dimer work replaces expensive quantum regions with machine-learned potentials. **Generative ensemble modeling** is represented by DynaRNA, which applies diffusion models to sample RNA conformational ensembles directly — the algorithmic lineage connects to [Diffusion & Score-Based Models](19-diffusion-and-score-based-models). **Experiment-integrated learning** is the oldest and arguably most distinctive RNA pattern: the 2018 NMR-integrated ensemble work (Bottaro, Bussi, Lindorff-Larsen) and the 2024/2025 AFM + deep neural network lineage both fuse sparse experimental restraints with learned structure prediction. **Reduced-dimensionality modeling** appears in PlanarFold, which trades 3D fidelity for a tractable 2D coarse-grained representation to reach larger RNA systems and longer timescales.

Sources: [README.md](README.md#L3863-L3897), [README.md](README.md#L3911-L3913)

```mermaid
flowchart LR
    subgraph Inputs
        E1[Sequence + chemical<br/>modification data]
        E2[Experimental restraints<br/>NMR / AFM]
        E3[Physical models<br/>quantum / classical]
    end
    subgraph Paradigms
        P1[Hybrid physics-ML<br/>BPQ_RNA, adenine dimer MLP]
        P2[Generative ensembles<br/>DynaRNA, REVEAL]
        P3[Experiment-integrated<br/>NMR 2018, AFM 2024/25]
        P4[Reduced dimensionality<br/>PlanarFold 2D CG]
    end
    subgraph Outputs
        O1[RNA 2D/3D structures]
        O2[Conformational ensembles]
        O3[Folding kinetics & landscapes]
    end
    E1 --> P1
    E3 --> P1
    E1 --> P2
    E2 --> P3
    E3 --> P3
    E1 --> P4
    P1 --> O1
    P2 --> O2
    P3 --> O2
    P4 --> O3
    P1 --> O3
```

> [!TIP]
> When evaluating these RNA entries for your own pipeline, the strongest reproducibility signals are dual-artifact entries — code *plus* archived data on Zenodo. BPQ_RNA, PlanarFold, and the AFM lineage all provide both, whereas paper-only entries (DynaRNA, the 2024 MD critique) require you to reimplement before you can benchmark.

## Entry Deep Dive: The Four Paradigms in Detail

**Hybrid physics-ML entries** cluster at the 2026 frontier. BPQ_RNA extends RNA secondary structure prediction to chemically modified nucleotides — a critical gap since most learned predictors are trained on canonical residues. The multipolar electrostatics work uses multi-output Gaussian Process regression to predict RNA electrostatic properties that classical fixed-charge force fields capture poorly, and the tRNA modification study quantifies *nonadditive* conformational effects, meaning modifications interact rather than contributing independently — a direct warning against naive per-residue feature engineering if you build RNA property predictors.

Sources: [README.md](README.md#L3863-L3889)

**Generative and enhanced-sampling entries** target the ensemble problem. REVEAL frames ensemble validation as landscape exploration with AI guidance, while the hairpin kinetics work and the rare-conformer recovery study both use machine-learned collective variables to accelerate enhanced-sampling MD — the same technique family cataloged in [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning). DynaRNA applies diffusion models for direct ensemble generation, bypassing simulation entirely; expect its algorithmic details to live on the diffusion methods page rather than here.

Sources: [README.md](README.md#L3875-L3885), [README.md](README.md#L3895-L3897)

**Experiment-integrated entries** span the full section timeline. The 2018 Science Advances work integrating NMR with molecular simulations for RNA oligonucleotide ensembles is the section's foundational reference and ships both code (`sbottaro/rr`) and tetranucleotide datasets. The 2024 Nature and 2025 PNAS AFM papers — note the catalog lists both, reflecting a Nature→PNAS follow-up lineage — determine RNA conformer structures from atomic force microscopy images using deep neural networks, an unusual modality that sidesteps crystallography's conformational averaging.

Sources: [README.md](README.md#L3899-L3905), [README.md](README.md#L3911-L3913)

**Survey and reduced-dimensionality entries** define the practical envelope. The 2024 J. Chem. Theory Comput. critique of atomistic MD for RNA is the section's sober anchor: it catalogs why RNA remains harder than proteins for MD (force-field sensitivity, slow conformational exchange, sparse validation data). PlanarFold, published in Nature Communications with full code and data, demonstrates that aggressive dimensionality reduction (2D space) can still yield folding-relevant dynamics — a useful counterweight if atomistic simulation costs block your project.

Sources: [README.md](README.md#L3891-L3893), [README.md](README.md#L3907-L3909)

> [!TIP]
> The 2024 atomistic-MD critique paired with the 2018 NMR-ensemble paper forms the section's essential context pair: the former tells you what current RNA MD *cannot* do; the latter shows the experiment-integration pattern that most modern entries are still iterating on. Read them before any 2026 entry.

## Supporting Infrastructure Relevant to RNA Work

Although force fields and engines live on dedicated pages, several catalog entries there are directly load-bearing for RNA projects. Gromacs is cataloged under MD engines with an explicit nucleic-acid design mandate, and the neural-network-potential and coarse-grained sections contain entries applicable to nucleic-acid systems (e.g., Martini 3 RNA phase separation). When building an RNA simulation stack, treat this page as the domain-specific science layer and pull your engine, potential, and trajectory-analysis selections from the corresponding infrastructure pages.

Sources: [README.md](README.md#L630-L646), [README.md](README.md#L870-L872)

## Suggested Reading Path for Intermediate Developers

A defensible progression through this section: start with the **2024 atomistic MD critique** to calibrate expectations; then the **2018 NMR-integrated ensembles** paper for the foundational experiment-fusion pattern; proceed to **PlanarFold** (2D CG, fully open) and **BPQ_RNA** (modification-aware prediction) for hands-on code; and finish with the 2026 enhanced-sampling and ML-potential entries once you have a working simulation stack. From here, natural next pages are [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) for the adjacent biomolecular domain, [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) when RNA binds partners, [Neural Network Potentials](12-neural-network-potentials) for the adenine-dimer technique family, and [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) if you need RNA benchmarking data beyond what ships with these entries.

Sources: [README.md](README.md#L3856-L3913)

| Step | Entry | Why first/next | 
|------|-------|----------------|
| 1 | Atomistic MD power & challenges (2024) | Sets realistic capability boundaries |
| 2 | NMR + MD oligonucleotide ensembles (2018) | Foundational integration pattern, open data |
| 3 | PlanarFold (2026) | Runnable CG model, code + data |
| 4 | BPQ_RNA (2026) | Modification-aware prediction, open code |
| 5 | Rare-conformer enhanced sampling (2026) | State-of-the-art dynamics recovery |
| 6 | DynaRNA (2025) | Forward-looking generative direction |
