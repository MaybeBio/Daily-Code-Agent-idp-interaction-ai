
This page is the entry point to the documentation for **awesome-AI4MolConformation-MD**, a GPL-licensed, actively maintained curated reading list that maps the intersection of two fast-moving fields: **generative artificial intelligence** and **molecular conformational dynamics**. It catalogs research papers, datasets, code repositories, and software tools for predicting and sampling the conformations of small molecules, RNA, peptides, proteins, enzymes, antibodies, and protein–protein interactions (PPIs), together with the molecular dynamics (MD) methods and force fields that describe their motion over time.

For a beginner, two terms anchor everything that follows. A **conformational ensemble** is the set of 3D shapes a molecule adopts in solution — a protein is not a single frozen AlphaFold prediction but a population of interconverting states, and many functions (catalysis, binding, allostery) live in that population. **Molecular dynamics** is the physics-based simulation technique that samples those states by integrating atomic motion, and it depends on a **force field** — the energy function that tells atoms how to push and pull each other. The repository documents how deep learning models now accelerate, replace, or hybridize with each of these components.

Sources: [README.md](README.md#L1-L10), [figure/README](figure/README#L1-L2)

## Why This Repository Exists
The repository defines itself in a single sentence: a list of **molecules (small molecules, RNA, peptide, protein, enzymes, antibody, and PPIs) conformations** and **molecular dynamics (force fields)** built with **generative AI and deep learning**. Its banner image is AlphaFold's protein-universe visualization, a deliberate signal that the list begins where static structure prediction ends — moving from "one structure" to "many conformations, and how they evolve." The repository carries a GPL license badge and an explicit `**Updating ...**` status marker, indicating continuous curation rather than a frozen snapshot.

Sources: [README.md](README.md#L1-L10)

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Concretely, the list is useful to three beginner profiles. A ** newcomer to the field** gets survey papers that frame the landscape; an **ML practitioner** finds which neural architectures (diffusion, flow matching, VAE/GAN, transformers, LLM agents) have been applied to molecular sampling; a **computational chemist** discovers which learned potentials, MD engines, and benchmark datasets are ready for real workflows. Entries span peer-reviewed journals, preprints (arXiv, bioRxiv, ChemRxiv), and runnable code/data links, covering roughly 2023–2026 at the time of writing.

Sources: [README.md](README.md#L47-L183), [README.md](README.md#L187-L248)

## Repository Anatomy
The project is deliberately minimal: one authoritative document, one figure, one license. There is no application code, no build system, and no package manifest — the entire value is editorial. This means every navigation, search, and cross-reference happens inside `README.md`, where sections are GitHub anchor links rather than separate files.

```
awesome-AI4MolConformation-MD/
├── LICENSE            # GPL license
├── README.md          # The entire curated list (~5,000 lines, single source of truth)
└── figure/
    ├── README         # Caption: "AlphaFold reveals the structure of the protein universe"
    └── afpro.png      # Hero banner displayed at the top of README.md
```

Sources: [README.md](README.md#L1-L10), [figure/README](figure/README#L1-L2)

Two structural facts follow from this flat design. First, the `## Menu` block at the top of the README is a dense grid of in-page anchors — clicking a menu cell scrolls you to the corresponding section within the same file, so the README functions as both index and content. Second, because curation is ongoing, minor artifacts exist: a few entries are currently duplicated (for example, one 2026 review appears twice back-to-back in the Reviews section), which is normal for a work-in-progress list and harmless for discovery purposes.

Sources: [README.md](README.md#L13-L38), [README.md](README.md#L59-L65)

## The Two-Axis Knowledge Architecture
The core architectural idea of the curated list is a **two-axis index**: the same body of literature is reachable either by *method* (what AI/physics technique is used) or by *application* (what molecule or complex is being studied). Menu 1, "Deep Learning–molecular conformations," organizes roughly 36 method-centric sections; Menu 2, "Molecular conformational dynamics by methods," organizes 13 molecule-centric sections. A paper on antibody ensembles sampled by a diffusion model therefore sits at the intersection of the two axes and may legitimately appear in both.

```mermaid
flowchart TB
    R["README.md<br/>Single-file curated list · GPL · actively updated"]
    R --> M1["Menu 1 — Methods Axis<br/>36 sections"]
    R --> M2["Menu 2 — Application Axis<br/>13 sections"]
    M1 --> F["Foundations<br/>Reviews · Datasets · MD · Force Fields"]
    M1 --> T["Simulation Tooling<br/>MD Engines · AI4MD Frameworks<br/>Trajectory Analysis · CGMD"]
    M1 --> P["Machine-Learned Potentials<br/>NNP · Reactive · FEP · Solvent · QuantumChem"]
    M1 --> G["Generative Modeling<br/>AlphaFold-based · VAE/GAN · Diffusion<br/>Flow · LLM/Agent-driven"]
    M2 --> BIO["Biomolecules<br/>Protein · RNA · Peptide · Enzyme · Antibody"]
    M2 --> CPLX["Complexes & Interactions<br/>Ligand-Protein · PPI · Nucleic acid-Protein"]
    M2 --> MAT["Materials<br/>Material Ensembles"]
```

Sources: [README.md](README.md#L13-L38)

The comparison below summarizes the two axes at a glance:

| Axis | Question it answers | Section count | Example sections in README | Mapped documentation chapters |
| ------ | ------ | ------ | ------ | ------ |
| **Methods axis** (Menu 1) | *How* is the conformational ensemble generated or simulated? | ~36 | Reviews, Neural Network Potentials, Diffusion-based, LLM-MD | [Deep Dive](2-navigating-the-curated-list) chapters 4–22 |
| **Application axis** (Menu 2) | *What* molecule or interaction is being studied? | 13 | Protein dynamics, Antibody dynamics, Material ensembles | [Deep Dive](2-navigating-the-curated-list) chapters 23–28 |

Sources: [README.md](README.md#L17-L38)

> [!TIP]
> The same paper can appear under multiple sections because the axes intersect — for instance, one drug–protein dissociation dataset paper is indexed both in *Datasets* and in *Ligand-Protein conformational dynamics*. When searching, treat duplicate sightings as cross-references, not errors.

## Anatomy of a Curated Entry
Almost every section follows one uniform citation pattern, which makes the list machine-friendly and skimmable: a bolded paper title with a bracketed year, the author list, and a pipe-separated chain of links. A second, rarer pattern covers **software tools** — plain bullets with a one-line description and a repository URL (visible in the QuantumChem section for PSI4, PySCF, and gpu4pyscf).

Sources: [README.md](README.md#L55-L61), [README.md](README.md#L2403-L2407)

The link chain is where the list earns its keep, and its link types are consistent enough to memorize:

| Link label | What it points to | Beginner use case | Verified example |
| ------ | ------ | ------ | ------ |
| Journal citation | Publisher DOI (peer-reviewed) | Read the authoritative version | [Wiley Interdiscip. Rev. Comput. Mol. Sci.(2026)](README.md#L55-L57) |
| Preprint link | arXiv / bioRxiv / ChemRxiv | Read free before journal release | seekrflow bioRxiv entry |
| `code` | GitHub/GitLab repository | Run the method yourself | Enerzyme → `github.com/Benzoin96485/Enerzyme` |
| `data` | Zenodo / HuggingFace / institutional hosts | Reuse benchmark datasets | OMol25 → HuggingFace |
| `web` | Hosted service or server | Use without installing | Caver Web 2.0 tunnel analysis |

Sources: [README.md](README.md#L212-L218), [README.md](README.md#L4593-L4595), [README.md](README.md#L4684-L4686)

Entry granularity also encodes maturity. Applied-model entries (e.g., a diffusion model generating multi-state ATPase conformations, or an ML potential for enzyme catalysis) typically include runnable `code` links; foundational dataset entries emphasize `data` links; and pure-theory entries may carry only the DOI. Scanning for which links are present is a fast heuristic for judging whether you can *read*, *replicate*, or *reuse* a resource.

Sources: [README.md](README.md#L4601-L4607), [README.md](README.md#L244-L246)

## How This Documentation Is Organized
This documentation decomposes the flat README into a guided hierarchy that mirrors the two-axis architecture. The **Get Started** track gives you orientation (this page), then teaches you to navigate the raw list efficiently, then prescribes a curated reading order. The **Deep Dive** track walks the methods axis in dependency order — foundations, simulation software, machine-learned potentials, generative models — before sweeping the application axis by molecule type. Each Deep Dive chapter corresponds to a coherent cluster of README sections, so you can always jump from a chapter back into the primary source list.

Sources: [README.md](README.md#L13-L38)

Recommended progression for beginners, using this documentation's catalog:

1. **[Navigating the Curated List](2-navigating-the-curated-list)** — learn the menu structure, anchor links, and entry format in depth so the 5,000-line README becomes searchable rather than intimidating.
2. **[Beginner Reading Path](3-beginner-reading-path)** — follow a curated sequence through the list itself, from survey papers to runnable tools.
3. **[Reviews & Survey Literature](4-reviews-and-survey-literature)** — start with the Reviews section; survey papers are the cheapest way to build a mental map of the field.
4. **[Datasets & Benchmark Packages](5-datasets-and-benchmark-packages)** and **[Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals)** — acquire the data resources and the physics vocabulary that every later chapter assumes.
5. Then branch by interest into [MD Engines & Frameworks](8-md-engines-and-frameworks), [Neural Network Potentials](12-neural-network-potentials), or the generative modeling family starting at [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling).

Sources: [README.md](README.md#L47-L183), [README.md](README.md#L187-L248)

> [!TIP]
> Because the repository is a living document, prefer the README's own section anchors as the ground truth when a documentation chapter and the list drift apart — the `**Updating ...**` marker means new entries land continuously, and the Deep Dive chapters are snapshots of that evolving curation.