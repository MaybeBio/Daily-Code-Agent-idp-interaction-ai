

This page documents the **CGMD (Coarse-Grained Molecular Dynamics)** resources curated in the `awesome-AI4MolConformation-MD` repository — the eleventh stop in the *Simulation Software & Tooling* deep-dive track. Coarse-graining trades atomistic detail for orders-of-magnitude gains in accessible time and length scales: groups of atoms are collapsed into interaction sites ("beads"), governed by effective potentials that reproduce emergent thermodynamics and kinetics. For advanced developers, the curated material here clusters into four interoperable layers: **force-field ecosystems** (dominated by Martini 3), **machine-learned CG potentials**, **backmapping** (recovering atomistic detail), and **application-driven simulation frameworks**. The repository banner below frames the broader conformational-space context this catalog addresses.

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

The canonical CGMD section is a flat, chronological (newest-first) bullet list spanning lines 799–905 of the README, but CG-relevant resources are deliberately cross-seeded into adjacent sections — a curation pattern we map explicitly at the end of this page.

Sources: [README.md](/README.md#L799-L905), [README.md](/README.md#L21)

---

## Where CGMD Sits in the Curated List

In the repository's menu grid, **CGMD** appears in the third row of the four-column navigation table, positioned between *Visualization* and *AI4MD*. Physically, the section follows the Visualization subsection (lines 787–792) and precedes the large AI4MD section (line 919 onward). This placement is architecturally meaningful: coarse-graining is presented as the bridge between **classical simulation tooling** (engines, trajectory analysis, visualization) and **AI-driven dynamics**, because roughly half of the CGMD entries apply machine learning to either the CG potential itself or the backmapping problem.

```mermaid
flowchart LR
    A["Visualization<br/>(L787-L792)"] --> B["CGMD<br/>Coarse-Grained MD Resources<br/>(L799-L905)"]
    B --> C["AI4MD<br/>(L919+)"]
    B -.->|"canonical Martini FFs"| D["Molecular Force Fields<br/>(L315+)"]
    B -.->|"ML-trained CG forces"| E["Neural Molecular Force Fields<br/>(L392+)"]
    B -.->|"CG engines"| F["MD Engines-Frameworks<br/>(L630+)"]
```

Because the catalog's CG content is distributed rather than siloed, an advanced reader should treat this page as the hub and the four dashed-edge sections in the diagram above as spokes. The dedicated engine implementations and the classical force-field parameterizations are catalogued on their own pages and cross-referenced below.

Sources: [README.md](/README.md#L17-L27), [README.md](/README.md#L787-L819), [README.md](/README.md#L919)

---

## Anatomy of the CGMD Section

The CGMD section opens with the subtitle "Coarse-Grained Molecular Dynamics Simulations" (line 800) and contains **24 entries**, all published or preprinted in **2025–2026** — a deliberate recency signal: no canonical 2007-era Martini papers or 1990s shape-based models appear here. Those foundational references are out of scope for this catalog, which tracks the AI4MolConformation frontier. Each entry follows a uniform schema: **bold title + year**, author list, a DOI or arXiv link, and an optional `[code]` or `[data]` artifact link. Roughly 70% of entries carry a reproducible artifact, which is an unusually high rate for a curated list and reflects the section's engineering orientation.

```mermaid
flowchart TD
    AA["All-atom reference<br/>trajectories / PMFs"] --> MAP["Mapping & Parameterization<br/>Martini Mapper · SMartini · Automartini"]
    MAP --> FF["CG Force Fields<br/>Martini 3 · HighRes M3 · Gō-Martini · ENM"]
    ML["ML Potentials<br/>amaro · MLCG · Operator Forces · PF-CG"] --> FF
    FF --> SIM["CG Simulation<br/>OpenCafeMol · Brownian/ENM dynamics"]
    SIM --> BACK["Backmapping<br/>MemBack · CGBack · StruCloze"]
    SIM --> APP["Applications<br/>formulation · self-association · LLPS · viscoelasticity"]
    BACK --> AA
```

Reading the 24 entries through this lifecycle lens reveals the section's implicit thesis: the bottleneck in CG modeling has shifted from *hand-crafting force fields* to **automating the mapping → training → reconstruction loop with differentiable and generative methods**. The subsections below decompose the entries accordingly.

Sources: [README.md](/README.md#L799-L800), [README.md](/README.md#L810-L904)

---

## The Martini 3 Ecosystem

Martini 3 dominates the section's chemistry-layer content, and the entries collectively form a **parametrization automation stack**. The flagship is *Towards Atomistic Fidelity in Martini 3: A High-Resolution Protein Model*, which pushes bead resolution upward to recover atomistic-side accuracy while retaining CG throughput. Around it sit three complementary automation tools targeting the classic pain point of non-protein component building: *SMartini* (automated small-molecule parametrization), *Martini Mapper* (fragment-based bead mapping, cross-listed in its 2025 arXiv and 2026 journal forms), and *Automartini* (fast parameterization of fragments and small molecules). Performance-side contributions include *Light Martini water* (accelerating sampling by lightening the solvent model) and the Gō-model family — *CTGoMartini* plus the *ContactFreq* optimized contact map — for conformational-transition studies in protein assemblies.

| Resource | Role in the stack | Venue / Year | Artifact |
|---|---|---|---|
| HighResolutionM3ProteinModel | Higher-resolution protein model for Martini 3 | bioRxiv 2026 | [code](https://github.com/Martini-Force-Field-Initiative/HighResolutionM3ProteinModel) |
| SMartini | Automated small-molecule parametrization | bioRxiv 2026 | [code](https://github.com/DanYev/SMartini) |
| Martini Mapper | Fragment-based mapping within Martini 3 | J. Chem. Inf. Model. 2026 (+arXiv 2025) | [code](https://github.com/eliobaby/Martini_mapper) |
| Automartini_M3 | Fast fragment/small-molecule parameterization | bioRxiv 2025 | [data](https://github.com/Martini-Force-Field-Initiative/Automartini_M3) |
| Light Martini water | Reduced solvent model for faster sampling | bioRxiv 2026 | [data (RESOLV)](https://doi.org/10.17877/RESOLV-2026-MS4UJFFM) |
| CTGoMartini | Python framework for Gō-Martini conformational transitions | bioRxiv 2026 | [code](https://github.com/ComputBiophys/CTGoMartini) |
| ContactFreq | Optimized contact map for GōMartini 3 assemblies | bioRxiv 2025 | [code](https://github.com/GoMartini3-tools/ContactFreq) |
| RNA phase separation with Martini 3 | RNA condensate application study | ChemRxiv 2025 | — |

Note the deliberate curation split: the **canonical Martini 3 force-field releases themselves** — *Martini3-IDP* for disordered proteins and the *OpenMM implementation of the Martini force field* — are catalogued in the *Molecular Force Fields* section rather than here. If you need the parameter files and engine bindings, that is the correct catalog stop; this page covers the automation and application layer built on top of them.

Sources: [README.md](/README.md#L810-L872), [README.md](/README.md#L374-L376), [README.md](/README.md#L611-L613)

---

## Machine-Learned Coarse-Grained Potentials

The largest thematic cluster replaces hand-tuned CG Hamiltonians with **potentials learned from all-atom data**. The *A unified coarse-grained neural network potential for the dynamics of biomolecular complexes* (`amaro`, from the computer-science lab behind mdCATH) is the most engineering-complete entry, targeting multi-component biomolecular complexes directly. *Navigating protein landscapes with a machine-learned transferable coarse-grained model* (Nature Chemistry, Clementi group) addresses the field's central weakness — transferability across sequence and fold space — while *Learning data-efficient coarse-grained molecular dynamics from forces and noise* (Nature Communications) attacks the data-acquisition bottleneck by training from forces plus stochastic noise augmentation.

| Model | Venue / Year | Core contribution | Artifact |
|---|---|---|---|
| amaro (unified CG NNP) | arXiv 2026 | Single CG neural potential for biomolecular complexes | [code](https://github.com/compsciencelab/amaro) |
| MLCG | Nat. Chem. 2025 | Transferable ML CG model for protein landscapes | [data](https://github.com/ClementiGroup/mlcg) |
| Forces-and-noise CG training | Nat Commun 2026 | Data-efficient CGMD training scheme | [data](https://zenodo.org/records/18784685) |
| Probabilistic Forecasting for CGMD | JCTC 2026 (+ChemRxiv 2025) | Probabilistic forecasting of CG trajectories | [code](https://gitlab.com/pak-group/pfcg_m01) |
| Graph-Coarsening for ML CGMD | arXiv 2025 | Graph coarsening as a learnable projection | — |
| PEBBLE (pebble_m01) | ChemRxiv 2026 | Chemically transferable protein–protein binding energetics from peptide PMF building blocks | [code](https://gitlab.com/pak-group/pebble_m01) |

Two adjacent-section entries belong in any complete ML-CG review: *Operator Forces For Coarse-Grained Molecular Dynamics* (Noé group) generalizes the target of learning from force vectors to **operator-valued outputs** — a mathematically deeper formulation relevant to CG generators — and *Grappa*, a machine-learned molecular-mechanics force field whose architecture bridges classical MM functional forms and neural networks. Both are catalogued under *Neural Molecular Force Fields*.

> [!TIP]
> Watch the **dual-listing pattern** in this cluster: *Probabilistic Forecasting* and *Martini Mapper* each appear twice — once as a ChemRxiv/arXiv preprint (2025) and once as the peer-reviewed journal version (2026). The repository lists both lifecycle stages rather than silently replacing entries, so treat preprint entries as historical anchors and the journal entries as citable versions.

Sources: [README.md](/README.md#L830-L864), [README.md](/README.md#L866-L868), [README.md](/README.md#L846-L848), [README.md](/README.md#L894-L896), [README.md](/README.md#L519-L521), [README.md](/README.md#L567-L569)

---

## Backmapping: Reconstructing Atomistic Detail

Backmapping — projecting a CG trajectory back onto all-atom resolution — has historically been the least automated stage of multiscale pipelines, and this section shows it being **replaced by generative ML models**. The three entries form a clear architectural progression across system domains and generative paradigms: *MemBack* applies an **equivariant graph neural network** to lipid membranes; *CGBack* applies a **diffusion model** to large-scale, complex CG systems (Sugita group, distributed with GENESIS); and *StruCloze* unifies backmapping with **structure inpainting**, handling missing regions rather than merely upscaling resolved beads.

| Tool | Generative approach | Target systems | Venue / Year | Artifact |
|---|---|---|---|---|
| MemBack | Equivariant GNN | Lipid membranes | JCTC 2026 | [code](https://github.com/BioMemPhys-FAU/memback) |
| CGBack | Diffusion model | Large-scale complex CG systems | J. Chem. Inf. Model. 2025 | [data](https://github.com/genesis-release-r-ccs/cgback) |
| StruCloze | Unified backmapping + inpainting | Biomolecules with missing structure | JCTC 2026 | [code](https://github.com/Junjie-Zhu/StruCloze) |

> [!TIP]
> For pipeline architects: the emergence of **diffusion- and GNN-based backmappers** changes where you should place compute in a multiscale workflow. Instead of enforcing strict force-matching during CG training to preserve backmappable local geometry, you can generate CG ensembles aggressively and let the learned backmapper resolve atomistic consistency — a decoupling that MemBack, CGBack, and StruCloze each enable from different angles.

Sources: [README.md](/README.md#L822-L824), [README.md](/README.md#L850-L852), [README.md](/README.md#L878-L880)

---

## CG Engines, Time-Coarsened Dynamics, and Reduced Physics

Beyond force fields, the section curates **simulation machinery purpose-built for reduced representations**. *Leveraging elastic networks in a coarse-grained brownian simulation framework for protein conformational dynamics* (`ENM_BD`) couples elastic-network potentials with Brownian dynamics for long-timescale conformational excursions — a classical reduced-physics route that remains competitive for near-equilibrium protein motions. *Data-driven particle dynamics: Structure-preserving coarse-graining for emergent behavior in non-equilibrium systems* generalizes the problem to non-equilibrium particle systems with learned, structure-preserving coarse-grainings, and *Kinetically Consistent Coarse Graining using Kernel-based Extended Dynamic Mode Decomposition* (adjacent AI4MD section) provides the operator-theoretic machinery for keeping CG kinetics faithful.

Two cross-section entries complete this layer. **OpenCafeMol** — catalogued under *MD Engines-Frameworks* — is a GPU-accelerated CG biomolecular dynamics simulator built on the OpenMM library, making it the most direct "engine-grade" CG option in the catalog. **UniSim** — catalogued under *Datasets and Package* and again in AI4MD — reframes the problem entirely: a unified simulator for **time-coarsened** dynamics, where the model learns to take effectively larger temporal strides rather than spatial coarsening.

| Framework | Reduction axis | Mechanism | Location in repo |
|---|---|---|---|
| OpenCafeMol | Spatial (beads) | GPU CG simulator on OpenMM | MD Engines-Frameworks |
| ENM_BD | Spatial + stochastic | Elastic networks + Brownian dynamics | CGMD section |
| Data-driven particle dynamics | Spatial + non-equilibrium | Structure-preserving learned coarse-graining | CGMD section |
| Kernel-based eDMD coarse-graining | Kinetics | Kernel eDMD operator consistency | AI4MD section |
| UniSim | Temporal | Learned time-coarsened dynamics simulator | Datasets + AI4MD |

Sources: [README.md](/README.md#L834-L836), [README.md](/README.md#L882-L884), [README.md](/README.md#L659-L661), [README.md](/README.md#L224-L226), [README.md](/README.md#L1093-L1095), [README.md](/README.md#L1129-L1131)

---

## Application Domains Covered

The application-facing entries demonstrate where CGMD is currently delivering production value in the AI-for-conformations context. Two pharmaceutical-formulation studies apply CG machinery to antibody/biologic developability questions: *Guiding protein formulation development with transfer free energy-enhanced coarse-grained molecular dynamics* and *Rapid Assessment of Protein Self-Association Using Coarse-Grained Molecular Dynamics in Implicit Solvent* — the latter's implicit-solvent formulation is a deliberate throughput play for screening-scale campaigns. *RNA phase separation with Martini 3* extends the Martini chemistry to RNA condensates (liquid–liquid phase separation), and *Understanding Viscoelasticity of an Entangled Silicone Copolymer via Coarse-Grained Molecular Dynamics Simulations* shows the materials-science reach of the same methodology. A survey on the frontier — *Recent Advances in Machine Learning and Coarse-Grained Potentials for Biomolecular Simulations and Their Applications* — is catalogued in the Reviews section and serves as the best single entry point into this literature body.

| Application | Method | Venue / Year |
|---|---|---|
| Protein formulation development | Transfer free energy-enhanced CGMD | J. Pharm. Sci. 2026 |
| Protein self-association screening | CGMD in implicit solvent | JCTC 2026 |
| RNA liquid–liquid phase separation | Martini 3 | ChemRxiv 2025 |
| Silicone copolymer viscoelasticity | CGMD | Macromolecules 2025 |
| Field-wide survey | ML + CG potentials review | ChemRxiv 2025 |

Sources: [README.md](/README.md#L814-L820), [README.md](/README.md#L870-L872), [README.md](/README.md#L886-L888), [README.md](/README.md#L143-L145)

---

## Cross-Listed Entries and the Curation Pattern

For an advanced user navigating the full 5078-line README, knowing which CG resources appear in multiple sections prevents redundant reading and reveals the catalog's implicit domain mapping. The table below consolidates every verified cross-listing involving CG-relevant resources. The general rule: **the CGMD section holds the canonical, application-and-automation layer; method-class sections (force fields, AI4MD, datasets) hold the same resources under their method lens.**

| Resource | CGMD section | Additional listing(s) |
|---|---|---|
| SMartini | L826–L828 | Molecular Force Fields (L326–L328) |
| Martini Mapper (journal + preprint) | L854–L856, L902–L904 | — (both forms inside CGMD) |
| Probabilistic Forecasting (journal + preprint) | L858–L860, L866–L868 | — (both forms inside CGMD) |
| amaro (unified CG NNP) | L830–L832 | AI4MD (L973–L975) |
| Operator Forces For CGMD | — | Neural Molecular Force Fields (L519–L521) + AI4MD (L1085–L1087) |
| UniSim | — | Datasets and Package (L224–L226) + AI4MD (L1093–L1095) |
| Martini3-IDP | — | Molecular Force Fields (L374–L376) |
| Martini force field in OpenMM | — | Neural Molecular Force Fields (L611–L613) |
| OpenCafeMol | — | MD Engines-Frameworks (L659–L661) |

This pattern is the repository's answer to a multi-dimensional taxonomy: rather than forcing every resource into one bucket, entries are seeded wherever a reader's entry query is likely to land. The CGMD section remains the authoritative aggregation point — it is the only section where the mapping, force-field, backmapping, and application layers are visible together.

Sources: [README.md](/README.md#L826-L868), [README.md](/README.md#L519-L521), [README.md](/README.md#L973-L975), [README.md](/README.md#L1085-L1087), [README.md](/README.md#L224-L226), [README.md](/README.md#L374-L376), [README.md](/README.md#L611-L613), [README.md](/README.md#L659-L661)

---

## Suggested Reading Progression

For the *Simulation Software & Tooling* track, the natural path into CGMD runs through engine fundamentals first: start with [MD Engines & Frameworks](8-md-engines-and-frameworks) to understand the host simulation software (note OpenCafeMol and the OpenMM-Martini binding both target OpenMM), then [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization) for the post-processing side of CG ensembles. From here, two deep-dive branches extend this page: the **potential-learning branch** — [Neural Network Potentials](12-neural-network-potentials) and [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) — for the training methodology underlying amaro, MLCG, and Operator Forces; and the **generative branch** — [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) — for the generative machinery reused by CGBack and StruCloze backmappers. Domain applications built on CG foundations are documented in [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) and [Materials & Polymer Ensembles](28-materials-and-polymer-ensembles). For orientation, the curated-list navigation strategy is explained in [Navigating the Curated List](2-navigating-the-curated-list).

```mermaid
flowchart LR
    CG["CGMD<br/>You are here"] --> ENG["MD Engines<br/>& Frameworks"]
    CG --> TRJ["Trajectory Analysis<br/>& Visualization"]
    CG --> NNP["Neural Network<br/>Potentials"]
    CG --> DIFF["Diffusion & Score-<br/>Based Models"]
    NNP --> PROT["Protein & Enzyme<br/>Dynamics"]
    DIFF --> MAT["Materials & Polymer<br/>Ensembles"]
```
