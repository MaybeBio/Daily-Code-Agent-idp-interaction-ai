

This page teaches you how to find your way inside the curated catalog itself. The entire collection lives in a single file — `README.md` — spanning 5,078 lines and organized into 49 topic sections that cover machine-learned molecular conformation sampling and molecular dynamics for small molecules, RNA, peptides, proteins, enzymes, antibodies, protein–protein interactions, and materials. Rather than reading it linearly, you will learn its internal architecture: the two menu tables, the anatomy of each entry, the ordering conventions, and the navigation strategies that let a beginner locate the right paper — and its code — in minutes.

Sources: [README.md](README.md#L1-L10), [README.md](README.md#L13-L38)

## The Territory: One File, Two Axes, Forty-Nine Topics

The repository has a deliberately minimal structure: a `README.md` that *is* the catalog, plus a `figure/` directory holding the banner illustration. There is no database, no build system, and no website — GitHub's native Markdown rendering is the entire navigation layer. The header states the scope in one sentence: the list tracks **molecular conformations (small molecules, RNA, peptide, protein, enzymes, antibody, and PPIs)** and **molecular dynamics (force fields)** built with **generative AI and deep learning**.

```
awesome-AI4MolConformation-MD/
├── LICENSE          # GPL license badge shown at the top of the README
├── README.md        # The complete catalog: menu + 49 topic sections
└── figure/
    ├── README
    └── afpro.png    # Banner image embedded at the top of the README
```

The banner image below, embedded directly under the scope statement, frames the central idea of the whole collection: proteins are not single static structures but *ensembles* of conformations — the space that every paper in this list tries to sample, predict, or simulate.

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L1-L7), [figure/afpro.png](figure/afpro.png)

## The Architecture: How the List Is Organized

The catalog follows a three-layer architecture. At the top, a **Menu** section contains two anchor-linked tables that act as a visual index. In the middle, each menu entry is a hyperlink to an `###` (H3) section heading somewhere in the file. At the bottom, each section holds a stack of paper entries. The two menu tables encode the two axes along which the entire literature is cut:

- **Table 1 — methods and tools** (36 topics in a 4-column grid): organized by *how a technique works* — generative model families (VAE-based, GAN-based, Diffusion-based, Flow Matching-based, Score-Based, Energy-based), network backbones (GNN-based, Transformer-based, LSTM-based), physics engines (MD Engines-Frameworks, AI4MD Engines-Frameworks), and supporting infrastructure (Datasets and Package, Visualization, CGMD, LLM-MD, Agent-based-MD).
- **Table 2 — molecule types** (13 topics in a 3-column grid): organized by *what the technique is applied to* — from Small molecule and RNA up through Protein, Enzymes, Antibody, and multi-body systems like Ligand-Protein, PPI, and Nucleic acid-Protein conformational dynamics, ending with Material ensembles.

```mermaid
graph TD
    A["README.md — single-file catalog, 5,078 lines"] --> B["Header: scope statement + banner figure"]
    A --> C["Menu: two anchor-linked index tables"]
    C --> D["Table 1: Deep Learning-molecular conformations<br/>36 method and tool topics"]
    C --> E["Table 2: Molecular conformational dynamics by methods<br/>13 molecule-type topics"]
    D --> F["H3 sections by method<br/>Reviews, VAE-based, Diffusion-based, LLM-MD..."]
    E --> G["H3 sections by molecule type<br/>Small molecule, Protein, PPI, Material dynamics..."]
    F --> H["Entries: bold title + year + authors + paper/code/data links"]
    G --> H
```

The practical consequence of this two-axis design: **the same research question can be reached from two directions**. If you want diffusion models for proteins, you can enter via the `Diffusion-based` topic in Table 1 or via the `Protein conformational dynamics` topic in Table 2 — the sections partition the literature from different angles.

Sources: [README.md](README.md#L13-L38), [README.md](README.md#L17-L27), [README.md](README.md#L32-L38)

## Anatomy of an Entry

Every entry follows a strict three-line Markdown pattern, which makes scanning fast once you recognize it. The first line is a bullet with the **paper title in bold** followed by the publication year in brackets. The second line lists the **authors**. The third line carries the **links**, starting with the publication venue as a clickable DOI (or arXiv) link, and optionally followed by pipe-separated suffixes pointing to supporting artifacts.

```markdown
* **Benchmarking machine learning force fields for geometry
  optimization of high-energy molecular crystals** [2026]
Musiha Mahfuza Mukta, Osman Goni Ridwan, Romain Perriot, Qiang Zhu.
[RSC Adv.(2026)](https://doi.org/...) | [Code](https://github.com/...)
```

The link suffixes form a small vocabulary you will see repeated across all 49 sections. Learning it means you can judge, at a glance, whether a paper ships with something runnable:

| Link label | What it points to | Example from the list |
| --- | --- | --- |
| `[Journal (year)]` (first link) | The paper itself via DOI or arXiv | `[Nat Commun (2026)](doi link)` |
| `[code]` / `[Code]` | Implementation repository (usually GitHub) | `tmol` paper → RosettaCommons/tmol |
| `[data]` | Dataset or benchmark artifacts | DeFecT-FF → nanoHub defect database |
| `[Zenodo]` | Archived models, datasets, or reproducibility packages | UniFFBench → Zenodo record |
| `[web]` | Hosted tool or web service | PyFock web interface |
| `[bioRxiv]` / `[ChemRxiv]` | Preprint version alongside the journal link | seekrflow (JCTC + bioRxiv) |

For a beginner developer, the `[code]` suffix is the most valuable signal in the entire list: it tells you the paper has a repository you can actually clone and run, not just read.

Sources: [README.md](README.md#L399-L401), [README.md](README.md#L411-L413), [README.md](README.md#L447-L453), [README.md](README.md#L471-L473), [README.md](README.md#L2455-L2461), [README.md](README.md#L55-L57)

## Ordering Conventions: Newest First, Sections Loosely Thematic

Two conventions govern how content flows *within* the file, and knowing them changes how you should read.

**Entries are sorted newest-first.** Every section begins with the most recent publications and descends toward the oldest. The `Reviews` section opens with a 2026 survey on FAIR-practice MD simulations and closes with 2024 papers; the machine-learning dynamics region ends with foundational 2018–2019 work such as the original DeePMD-kit papers. This ordering means the *top of each section is the research frontier* and the *bottom is the historical foundation* — the same section serves both "what is new" and "where did this start" queries, depending on which end you enter from.

**Sections are separated by large blank-line padding.** Each `###` heading is surrounded by roughly half a dozen blank lines, so when scrolling in raw Markdown or in editors, sections visually breathe apart. This padding is why anchor-based navigation (via the Menu) is far more efficient than scrolling.

> [!TIP]
> Because the list is actively maintained — the header literally says "**Updating ...**" — new entries are inserted at the tops of sections, which shifts line numbers over time. Always navigate through the Menu's anchor links (e.g., `#reviews`, `#vae-based`) rather than bookmarks to line numbers; anchors stay stable while the file grows.

Sources: [README.md](README.md#L47-L57), [README.md](README.md#L147-L149), [README.md](README.md#L1161-L1171), [README.md](README.md#L380-L392), [README.md](README.md#L10)

## Cross-Listing: Why a Paper Appears More Than Once

Because the catalog cuts the literature along two axes (method and molecule type), a single paper that is relevant on both axes is deliberately **cross-listed** — the same entry text appears in multiple sections. Verified examples include the multi-grained neural differential-equation protein–ligand dynamics paper, which appears both in the machine-learning MD region and again in the `Ligand-Protein conformational dynamics` section, and the nanoconfined-fluid MD–Monte Carlo framework, which appears in both a methods section and the final `Material dynamics` section. This is a feature, not an error: it guarantees that a reader browsing from either axis will find the paper.

The practical implication for navigation: when you search (Ctrl/Cmd-F) for a paper title and get multiple hits, you are likely seeing cross-listing — each hit tells you which thematic neighborhood the paper belongs to. Conversely, if you are collecting a complete view of a topic, checking the complementary axis's section is a cheap way to catch papers the first section may not emphasize.

> [!TIP]
> Watch for small naming drift between the Menu and the actual headings: the menu's anchor `#material-dynamics` points to a section titled "Material dynamics", while the menu cell itself reads "Material ensembles". If an anchor link ever seems broken, scroll for the `###` heading — the heading is the ground truth, the menu label is editorial shorthand.

Sources: [README.md](README.md#L1141-L1143), [README.md](README.md#L4704-L4706), [README.md](README.md#L1021-L1023), [README.md](README.md#L4982-L4984), [README.md](README.md#L32-L38), [README.md](README.md#L4903-L4912)

## Navigation Strategies: A Decision Workflow

With the structure internalized, every retrieval task becomes a three-step decision: classify your query, pick the menu table, jump and scan. The flowchart below encodes this workflow:

```mermaid
flowchart TD
    S["Start: I am looking for papers about..."] --> Q{"Is your query a method,<br/>model family, or software?"}
    Q -- "Yes" --> M1["Menu Table 1<br/>36 method and tool topics"]
    Q -- "No - it is a molecule type<br/>protein, RNA, antibody, PPI..." --> M2["Menu Table 2<br/>13 molecule-type topics"]
    Q -- "Both axes matter" --> M3["Scan both tables -<br/>papers are cross-listed"]
    M1 --> J["Click the anchor link<br/>to jump to the H3 section"]
    M2 --> J
    M3 --> J
    J --> SC["Scan top-down:<br/>newest papers first"]
    SC --> DL["Follow [code] / [data] links<br/>to clone or download"]
    DL --> X["Cross-check the other table's<br/>section for missed papers"]
```

The strategy table below maps common beginner goals to the concrete navigation move:

| Your goal | Axis | Go to |
| --- | --- | --- |
| "Get a broad, up-to-date picture of the field" | Methods | `Reviews` section — survey papers sorted newest-first |
| "Find datasets or benchmark suites to train on" | Methods | `Datasets and Package` section |
| "Learn a specific generative family (e.g., diffusion)" | Methods | `Diffusion-based` / `Score-Based` sections in Table 1 |
| "Find runnable implementations" | Methods | Any section — filter visually for the `[code]` suffix |
| "Everything about protein dynamics specifically" | Molecule type | `Protein conformational dynamics` section in Table 2 |
| "Drug-discovery adjacent work (binding, ranking)" | Molecule type | `Ligand-Protein` / `PPI` conformational dynamics sections |
| "Materials and polymers instead of biomolecules" | Molecule type | `Material dynamics` — the final section of the file |
| "Background before diving into AI methods" | Methods | `Molecular dynamics` / `Molecular Force Fields` sections |

Sources: [README.md](README.md#L13-L38), [README.md](README.md#L399-L401), [README.md](README.md#L4903-L4912)

## From Raw Sections to Curated Pages: The Translation Map

This documentation catalog reorganizes the README's 49 raw sections into 28 curated pages with added context. If you already know which README section interests you, the table below translates it directly to the deep-dive page in this catalog; if you know only your goal, it works in reverse as a lookup.

| README sections (Menu) | Curated catalog page |
| --- | --- |
| `Reviews` | [Reviews & Survey Literature](4-reviews-and-survey-literature) |
| `Datasets and Package` | [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) |
| `Molecular dynamics`, `Molecular Force Fields` | [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals), [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) |
| `MD Engines-Frameworks` | [MD Engines & Frameworks](8-md-engines-and-frameworks) |
| `AI4MD Engines-Frameworks`, `AI4MD` | [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks) |
| `MD Trajectory Processing-Analysis`, `Visualization` | [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization) |
| `CGMD` | [Coarse-Grained MD Resources](11-coarse-grained-md-resources) |
| `Neural Network Potentials`, `Neural Molecular Force Fields` | [Neural Network Potentials](12-neural-network-potentials) |
| `Neural Reactive Potential`, `Reactive Force Fields` | [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) |
| `Free Energy Perturbation`, `Solvent Potential` | [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) |
| `Theoretical Chemistry`, `QuantumChem`, `Ab Initio`, `AI-QuantumChem` | [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio) |
| `AlphaFold-based` | [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) |
| `Autoregressive-Based`, `LSTM-based`, `VAE-based`, `GAN-based` | [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models) |
| `Transformer-based`, `GNN-based` | [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) |
| `Diffusion-based`, `Score-Based` | [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) |
| `Flow-based`, `Flow Matching-based` | [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models) |
| `Energy-based`, `Bayesian-based`, `Active Learning-based` | [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning) |
| `LLM-MD`, `Agent-based-MD` | [LLM & Agent-Driven Molecular Dynamics](22-llm-and-agent-driven-molecular-dynamics) |
| `Small molecule`, `Peptide` conformational dynamics | [Small Molecule & Peptide Conformations](23-small-molecule-and-peptide-conformations) |
| `Protein`, `Enzymes` conformational dynamics | [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) |
| `RNA`, `Nucleic acid-Protein`, `Nucleic acid-Ligand` dynamics | [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics) |
| `Antibody` conformational dynamics | [Antibody Conformational Dynamics](26-antibody-conformational-dynamics) |
| `Ligand-Protein`, `RNA-Peptide`, `PPI`, `Antibody-Protein` dynamics | [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) |
| `Material ensembles` (`Material dynamics`) | [Materials & Polymer Ensembles](28-materials-and-polymer-ensembles) |

Sources: [README.md](README.md#L13-L38), [README.md](README.md#L15), [README.md](README.md#L30)

## Where to Go Next

You now know the catalog's full topology: one 5,078-line file, a two-table menu indexing 49 sections, uniform entries with paper/code/data links, newest-first ordering, and deliberate cross-listing across the method and molecule-type axes. The logical reading progression from here:

1. If you have not yet read the framing of why this field exists, return to [Overview](1-overview).
2. Follow the guided sequence through the literature on the [Beginner Reading Path](3-beginner-reading-path), which applies the navigation skills from this page to a concrete reading order.
3. Start your first deep dive with [Reviews & Survey Literature](4-reviews-and-survey-literature) — it maps directly onto the README's `Reviews` section, the newest-first survey collection that every expert recommends as a starting point.
4. Branch into your domain of interest via the Deep Dive track, for example [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) for the most active generative-sampling family, or [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) if you plan to get hands-on with code and data first.
