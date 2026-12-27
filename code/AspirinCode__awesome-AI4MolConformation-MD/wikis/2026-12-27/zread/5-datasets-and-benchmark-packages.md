
This page documents the **"Datasets and Package"** section of the `awesome-AI4MolConformation-MD` curated list — a compact but strategically positioned block of the repository that catalogs reusable data assets for AI-driven molecular conformation and dynamics research. Unlike the citation-heavy Reviews section that precedes it, this section points to *actionable artifacts*: downloadable ensembles, trajectory archives, quantum-chemistry reference tables, and one Python package. For an intermediate developer, this is the section to visit when you need ground-truth data to train, fine-tune, or benchmark a conformational model.

Sources: [README.md](README.md#L187-L269), [README.md](README.md#L13-L19)

## Section Anatomy Within the README

The section lives at a well-defined position in the README's document flow. It begins immediately after the Reviews section terminates (line 183) and is announced by the `## Datasets and Package` heading at line 187 — the same anchor (`#datasets-and-package`) exposed in the top navigation menu table. Internally it follows a two-tier structure: a `### Datasets` subsection holding thirteen dataset entries (lines 190–246), and a `### Package` subsection holding exactly one tool entry (lines 251–268). The section ends at line 269, where `## Molecular dynamics` takes over.

```mermaid
flowchart TD
    A["## Datasets and Package<br/>(README L187)"] --> B["### Datasets<br/>13 entries"]
    A --> C["### Package<br/>1 entry"]
    B --> D["Conformational Ensemble Repositories<br/>PED · DynaRepo"]
    B --> E["MD Dynamics Datasets<br/>mdCATH · UniSim · Dissociation Dynamics"]
    B --> F["Quantum-Chemistry Reference Data<br/>QMe14S · QCML · OpenQDC · nablaDFT · OMol25 · QC-Relax"]
    B --> G["Materials Benchmarks<br/>MS25"]
    C --> C1["MMolearn"]
```

Sources: [README.md](README.md#L183-L270), [README.md](README.md#L13-L19)

Each entry follows a rigid, predictable anatomy inherited from the rest of the list: a bold title with a bracketed year, an author line, and then a sequence of pipe-separated labeled links. The label vocabulary matters — `[journal]` links are citations (DOI landing pages), while `[data]`, `[code]`, and `[code&data]` links are the assets you actually want as a developer.

> [!TIP]
> When scanning entries, follow the `[data]`/`[code]` labels, not the journal link — the DOI resolves to a publisher paywall, while the labeled links point directly to HuggingFace orgs, Zenodo records, or GitHub repositories containing the usable assets.

Sources: [README.md](README.md#L196-L246), [README.md](README.md#L256-L259)

The broader context for why these datasets exist — conformational ensembles as the target representation — is visualized on the repository landing page:

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L3-L10)

## Functional Taxonomy of the Thirteen Datasets

Although the README presents its dataset entries chronologically (newest first, 2026 → 2022), an intermediate developer will work with them more effectively when grouped by *function*. Cross-referencing each entry's title and access target reveals four distinct classes:

| Class | Datasets | What It Provides | Typical Consumer |
|---|---|---|---|
| **Conformational Ensemble Repositories** | PED, DynaRepo | Curated, community-maintained ensembles (experimental + predicted) | Model evaluation, IDP research |
| **MD Dynamics Datasets** | mdCATH, Drug-Protein Dissociation Dynamics, UniSim | Raw trajectories and time-coarsened dynamics | Generative model training |
| **Quantum-Chemistry Reference Data** | QMe14S, QCML, OpenQDC, nablaDFT, OMol25, QC-Relaxations | Energies, forces, Hamiltonians from DFT/semi-empirical | ML potential training |
| **Materials Science Benchmarks** | MS25 | Materials-focused MLP benchmark set | Materials model benchmarking |

One entry deserves its own class note: the "Molecular Quantum Chemical Data Sets and Databases for Machine Learning Potentials" entry is a *meta-resource* — a code repository aggregating datasets and databases rather than hosting a single dataset itself.

Sources: [README.md](README.md#L196-L246), [README.md](README.md#L236-L238)

### Class 1: Conformational Ensemble Repositories

The two entries here are institutional repositories rather than static downloads. **PED (Protein Ensemble Database)** is documented in its 2026 Nucleic Acids Research update as integrating "experimental and predicted protein conformational ensembles at scale," served from `proteinensemble.org`. **DynaRepo** (2025, also NAR) is positioned as "the repository of macromolecular conformational dynamics," hosted by INRIA at `dynarepo.inria.fr`. Both publish simultaneously in Nucleic Acids Research, which is the field's standard venue for database papers — a reliable signal that the resource is maintained and citable.

```mermaid
flowchart LR
    subgraph Repositories
        PED["PED<br/>proteinensemble.org<br/>experimental + predicted ensembles"]
        DYN["DynaRepo<br/>dynarepo.inria.fr<br/>macromolecular dynamics"]
    end
    PED --> U1["Ensemble-level<br/>benchmarks"]
    DYN --> U2["Dynamics-level<br/>benchmarks"]
```

Sources: [README.md](README.md#L196-L202)

### Class 2: MD Dynamics Datasets

Three entries supply dynamics-level data. **mdCATH** (2024) is explicitly framed as "a large-scale MD dataset for data-driven computational biophysics" and ships with a companion code repository (`compsciencelab/mdCATH`) for access tooling. The **Enhanced Sampling, Public Dataset and Generative Model for Drug-Protein Dissociation Dynamics** entry (2025) bundles enhanced-sampling trajectories with a generative model, hosted on HuggingFace under the `SZBL-IDEA` organization. **UniSim** (ICML 2025) is a hybrid: a simulator for "time-coarsened dynamics of biomolecules" distributed with both code and data via a single Zenodo record.

> [!TIP]
> Two of the HuggingFace links in this class (`divelab` for the QC-Relaxations benchmark, `SZBL-IDEA` for the dissociation dataset) point to *organization pages*, not dataset pages — after opening them, you must browse the org's model/dataset listings to locate the specific artifact named in the paper title.

Sources: [README.md](README.md#L216-L226), [README.md](README.md#L208-L210), [README.md](README.md#L240-L242)

### Class 3: Quantum-Chemistry Reference Data

Six entries provide the QM ground truth needed to train machine-learned potentials. The scale claims here are verifiable directly from the entry titles: **QCML** advertises "33.5M DFT and 14.7B semi-empirical calculations" (Sci Data 2025, Zenodo-hosted); **OMol25** is Meta's "Open Molecules 2025" release (arXiv 2025, HuggingFace-hosted under the `facebook` organization); **nablaDFT** (2022) targets "large-scale conformational energy and Hamiltonian prediction" with a code repo at `AIRI-Institute/nablaDFT`. **QMe14S** (2025) specializes in spectral data for small organic molecules (figshare-hosted), **OpenQDC** (2024) positions itself as an "Open Quantum Data Commons" (GitHub-hosted), and the 2025 QC-Relaxations benchmark targets geometry relaxation tasks. The meta-resource entry completes this class by mapping the broader dataset landscape.

| Dataset | Year | Modality | Access Label | Platform |
|---|---|---|---|---|
| OMol25 | 2025 | Energies/evaluations, molecules | `data` | HuggingFace (`facebook` org) |
| QCML | 2025 | DFT + semi-empirical reference | `data` | Zenodo |
| QMe14S | 2025 | Spectral, small molecules | `data` | figshare |
| QC-Relaxations Benchmark | 2025 | Relaxation trajectories | `data` | HuggingFace (`divelab` org) |
| OpenQDC | 2024 | Quantum data commons | `data` | GitHub (`valence-labs/openQDC`) |
| nablaDFT | 2022 | Energies + Hamiltonians | `code` | GitHub (`AIRI-Institute/nablaDFT`) |

Sources: [README.md](README.md#L208-L246)

### Class 4: Materials Benchmarks and the Simulator Hybrid

**MS25** (2025, JCIM) is the section's only explicitly materials-science entry: a "Materials Science-Focused Benchmark Data Set for Machine Learning Interatomic Potentials," with data on Zenodo. Its inclusion marks the boundary of this page's scope — for deeper materials coverage, the catalog routes you to dedicated application-domain pages rather than expanding this dataset block.

Sources: [README.md](README.md#L204-L206)

## Hosting Platform Distribution

A practical concern for developers is *how* to actually pull these assets. The thirteen entries distribute across five hosting patterns, each with different tooling implications:

| Platform | Entries | Pull Pattern |
|---|---|---|
| **HuggingFace** | OMol25, QC-Relaxations, Dissociation Dynamics | Org-level browsing; `huggingface_hub`/`datasets` library compatible |
| **Zenodo** | QCML, UniSim, MS25 | DOI-pinned, versioned archives; direct HTTP download |
| **GitHub** | OpenQDC, mdCATH, nablaDFT, meta-resource | `git clone`; code and data co-located |
| **figshare** | QMe14S | Share-link download |
| **Institutional portals** | PED, DynaRepo | Web API/browser interface; database-style queries |

```mermaid
flowchart LR
    E["README Entry"] --> J["[journal] DOI<br/>citation only"]
    E --> D["[data] / [code] / [code&data]<br/>actionable asset"]
    D --> P{"Hosting platform"}
    P --> HF["HuggingFace org →<br/>browse to dataset"]
    P --> Z["Zenodo DOI →<br/>direct archive"]
    P --> GH["GitHub →<br/>git clone"]
    P --> W["Portal →<br/>query interface"]
```

Sources: [README.md](README.md#L196-L246)

## The Package Subsection

The `### Package` subsection (line 251) is deliberately minimal: a single entry, **MMolearn**, described as "a Python package streamlining the design of generative models of biomolecular dynamics." Its format differs from every other entry in the section — plain bold title with a bare GitHub URL and no year, author, or publication link — suggesting it is the newest, least-formalized addition to the catalog.

> [!TIP]
> Note the naming mismatch: the package is titled **MMolearn**, but the link resolves to `https://github.com/LumosBio/MolData` — a repository named **MolData**. Before `pip install` attempts, inspect the repository's own README to confirm the actual import name.

Sources: [README.md](README.md#L251-L268)

## Choosing an Entry: Decision Guide for Developers

Given the heterogeneity above, entry selection reduces to one question: *what artifact does your pipeline consume?* If you are validating a generative conformation model against known physics, start with the ensemble repositories (PED, DynaRepo). If you are training a neural network potential, the quantum-chemistry class is your training corpus, with OMol25 and QCML representing the large-scale frontier and nablaDFT providing Hamiltonian-level supervision. If your task is end-to-end dynamics generation, mdCATH and the dissociation-dynamics dataset give you raw trajectories. The repository is explicitly marked **"Updating ..."**, so re-check this section for new entries when you revisit.

| Your Task | Start With | Why |
|---|---|---|
| Benchmark conformational diversity | PED, DynaRepo | Community-curated reference ensembles |
| Train ML potentials | OMol25, QCML, OpenQDC, nablaDFT | Large-scale QM energies/forces |
| Train dynamics generators | mdCATH, Dissociation Dynamics | Trajectory supervision |
| Materials ML benchmarks | MS25 | Domain-specific benchmark set |
| Survey the dataset landscape | Meta-resource repo | Aggregated index |

Sources: [README.md](README.md#L187-L269), [README.md](README.md#L10)

## Suggested Next Steps

This page sits in the *Foundations & Background* tier of the catalog, positioned between the survey literature and the MD fundamentals. A logical continuation of your reading:

- If the dataset classes above raised questions about *what* an ensemble or trajectory actually represents, proceed to [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals).
- If you selected quantum-chemistry reference data for potential training, continue to [Neural Network Potentials](12-neural-network-potentials) to see the architectures that consume it, and [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) for the physics baseline you are approximating.
- For the simulation engines that *produce* trajectory data like mdCATH's, see [MD Engines & Frameworks](8-md-engines-and-frameworks).
- For domain-specific application of these benchmarks, jump to [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) or [Materials & Polymer Ensembles](28-materials-and-polymer-ensembles).
- To understand the field's methodological consensus before committing to a dataset, return to [Reviews & Survey Literature](4-reviews-and-survey-literature).
