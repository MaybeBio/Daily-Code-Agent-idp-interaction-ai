

This page examines the **MD Engines-Frameworks** section of the curated list — the classical simulation software layer of the repository. Of the 5,000+ lines of curated literature, exactly fifteen resources form the engine/framework tier: six production-grade simulation programs, five orchestration frameworks, and four specialized tooling projects, supplemented by three 2025 research papers that signal where this tooling is heading. The curated list itself frames the domain as spanning *small molecules, RNA, peptides, proteins, enzymes, antibodies, and PPIs* — the full conformational landscape that these engines exist to sample.

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L3-L7), [figure/README](figure/README#L1-L2)

## The Layered Landscape of Simulation Tooling

The fifteen resources are not homogeneous — they occupy three distinguishable architectural layers. The **engine layer** computes forces and integrates equations of motion; the **orchestration layer** automates and standardizes how scientists drive those engines; and the **specialized tooling layer** extends or accelerates specific execution capabilities (steered MD, replica exchange, GPU force-field kernels). Recognizing this layering is the prerequisite for reading the taxonomy below: each node is a curated resource, grouped by the role its own description claims.

```mermaid
graph TB
    MD["MD Engines-Frameworks<br/>15 curated resources"]
    MD --> L1["Layer 1<br/>Production Engines"]
    MD --> L2["Layer 2<br/>Orchestration Frameworks"]
    MD --> L3["Layer 3<br/>Specialized Tooling"]
    L1 --> Amber["Amber"]
    L1 --> Gromacs["Gromacs"]
    L1 --> OpenMM["OpenMM"]
    L1 --> CHARMM["CHARMM"]
    L1 --> NAMD["NAMD"]
    L1 --> ACEMD["ACEMD"]
    L2 --> HTMD["HTMD"]
    L2 --> BSS["BioSimSpace"]
    L2 --> StreaMD["StreaMD"]
    L2 --> BEMM["BEMM-GEN"]
    L2 --> CCD2MD["CCD2MD"]
    L3 --> STORMM["STORMM"]
    L3 --> multiSMD["multiSMD"]
    L3 --> cuPotential["cuPotential"]
    L3 --> Replix["Replix"]
```

The boundary discipline of this catalog matters: everything on this page consumes **classical force fields** ([Classical & Molecular Force Fields](7-classical-and-molecular-force-fields)). The immediately preceding section of the README — machine-learned force field literature such as Grappa and MACE-OFF — is deliberately excluded and belongs to the neural-potential pages instead.

Sources: [README.md](README.md#L13-L20), [README.md](README.md#L550-L626), [README.md](README.md#L630-L646)

## Layer 1: Production-Grade Simulation Engines

Six programs form the computational core. Four of them — **Amber**, **CHARMM**, **Gromacs**, and **NAMD** — are long-established academic lineages whose names are effectively synonymous with biomolecular MD itself; **OpenMM** and **ACEMD** represent the GPU-first generation. Note the distribution models visible in the access points: five link to open project or university sites, while ACEMD links to a commercial vendor page — a practical consideration when planning production pipelines.

| Engine | Access Point | Curated Description | Distribution Model |
|---|---|---|---|
| Amber | ambermd.org | A suite of biomolecular simulation programs | Academic project |
| Gromacs | gromacs.org | MD package mainly designed for simulations of proteins, lipids and nucleic acids | Open project |
| OpenMM | openmm.org | Toolkit for molecular simulation using high-performance GPU code | Open project |
| CHARMM | charmm.org | Molecular simulation program with broad application to many-particle systems | Project site |
| NAMD | ks.uiuc.edu (UIUC) | Parallel MD code for large biomolecular systems | Academic project |
| ACEMD | acellera.com/acemd | "Next generation" molecular dynamics simulation software | Commercial vendor |

> [!TIP]
> OpenMM is described as a *toolkit* rather than a program — and the 2025 papers at the bottom of this section confirm why that distinction matters: newer simulators (OpenCafeMol) are built **on top of** OpenMM's library API rather than replacing it. When evaluating this tier, treat OpenMM as an integration substrate as much as an engine.

Sources: [README.md](README.md#L632-L638), [README.md](README.md#L659-L661)

## Layer 2: Interoperable Orchestration Frameworks

Five frameworks exist to compress the distance between *intent* and *running simulation*. Their one-line descriptions reveal three distinct automation concerns: **interoperability** (BioSimSpace positions itself explicitly as an interoperable Python framework), **throughput** (StreaMD and HTMD target high-throughput and programmatic discovery), and **system preparation** (BEMM-GEN generates biomolecular environment-mimicking models; CCD2MD prepares co-folded outputs — bridging from predicted complexes into simulation-ready form). HTMD and ACEMD share the Acellera organizational namespace in their URLs, an open programming environment paired with a commercial GPU engine.

| Framework | Access Point | Stated Purpose |
|---|---|---|
| HTMD | github.com/Acellera/htmd | Programming Environment for Molecular Discovery |
| BioSimSpace | github.com/OpenBioSim/biosimspace | Interoperable Python framework for biomolecular simulation |
| StreaMD | github.com/ci-lab-cz/streamd | High-throughput automated molecular dynamics simulations |
| BEMM-GEN | github.com/y4suda/BEMM-GEN | Generating a biomolecular environment-mimicking model for MD simulation |
| CCD2MD | github.com/keb721/CCD2MD | Preparing co-folded outputs for MD simulations |

Sources: [README.md](README.md#L636-L644), [README.md](README.md#L651-L657)

## Layer 3: Specialized Execution & GPU-Native Tooling

The remaining four resources modify *how* simulations execute rather than *whether* they run. Two are performance-native: **cuPotential** is a CUDA-X library from NVIDIA for computing standard force-field interactions on GPUs, and **Replix** is a JAX library for massively parallel replica-exchange MD — the JAX choice signals composability with machine-learning pipelines. Two are method extensions: **multiSMD** provides multidirectional steered MD as a Python toolset, and **STORMM** (Structure and TOpology Replica Molecular Mechanics) rounds out the tier from the Psivant organization.

| Tool | Access Point | Interface Layer | Stated Capability |
|---|---|---|---|
| STORMM | github.com/Psivant/stormm | — | Structure and TOpology Replica Molecular Mechanics |
| multiSMD | github.com/kszewc/multiSMD | Python toolset | Multidirectional steered molecular dynamics |
| cuPotential | github.com/nvidia/cupotential | CUDA-X library | Efficient computation of standard force-field molecular interactions |
| Replix | github.com/transferable-samplers/replix | JAX library | High-throughput, massively parallel replica-exchange MD |

Sources: [README.md](README.md#L642-L646)

## The 2025 Research Instrumentation Signal

Three papers beneath the tool list function as the section's forward-looking radar. Two of them are the publication counterparts of tools already in the list (CCD2MD, multiSMD) — both appearing in *J. Chem. Inf. Model.* — while the third, OpenCafeMol, introduces a GPU-accelerated **coarse-grained** biomolecular dynamics simulator built with the OpenMM library, pointing toward the coarse-grained domain covered in [Coarse-Grained MD Resources](11-coarse-grained-md-resources).

| Resource | Year | Venue | Code |
|---|---|---|---|
| CCD2MD — Co-Folded Outputs for MD Simulations | 2025 | J. Chem. Inf. Model. | github.com/keb721/CCD2MD |
| multiSMD — Multidirectional Steered MD | 2025 | J. Chem. Inf. Model. | github.com/kszewc/multiSMD |
| OpenCafeMol — GPU-accelerated CG simulator with OpenMM | 2025 | bioRxiv | — (OpenMM-based) |

> [!TIP]
> The recurring 2025 pattern is **composition over construction**: the newest engines in this section (OpenCafeMol on OpenMM, cuPotential for CUDA kernels) extend existing GPU substrates instead of writing integrators from scratch. For intermediate developers, this means the highest-leverage contribution path into this ecosystem is building *on* the Layer 1 toolkits, not beside them.

Sources: [README.md](README.md#L651-L661), [README.md](README.md#L645-L646)

## Choosing Between the Classical and AI-Native Stacks

The catalog maintains a deliberate split that you should respect when architecting a pipeline: this page holds the **classical, force-field-consuming** stack, while the neighboring README section — BioEmu, DeePMD-kit, TorchMD, TorchMD-NET, OpenMM-Torch, AI²BMD — belongs to [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks). The selection flow below is derived strictly from the curated one-line descriptions; it maps stated capabilities to candidate tools, then routes automation and sampling needs to Layers 2 and 3.

```mermaid
flowchart TD
    A["Simulation requirement"] --> B{"What drives the choice?"}
    B -->|"Biomolecular simulation suites"| C["Amber"]
    B -->|"Proteins, lipids, nucleic acids"| D["Gromacs"]
    B -->|"Broad many-particle systems"| E["CHARMM"]
    B -->|"Large-scale parallel execution"| F["NAMD"]
    B -->|"GPU code, toolkit extensibility"| G["OpenMM / ACEMD"]
    C --> H{"Reduce orchestration overhead?"}
    D --> H
    E --> H
    F --> H
    G --> H
    H -->|"Yes"| I["Layer 2:<br/>HTMD · BioSimSpace · StreaMD<br/>BEMM-GEN · CCD2MD"]
    H -->|"Need enhanced sampling / GPU kernels"| J["Layer 3:<br/>multiSMD · Replix · cuPotential"]
    I --> K{"ML potentials required?"}
    J --> K
    K -->|"Yes"| L["AI4MD Simulation Frameworks"]
    K -->|"No"| M["Remain in classical stack"]
```

Sources: [README.md](README.md#L630-L679)

## Navigating From Here

Within the catalog's *Simulation Software & Tooling* cluster, this page sits between the force-field foundations and the AI-native engine stack. The recommended progression for an intermediate developer is: consolidate theory via [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals), pair it with [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) since every engine on this page consumes one, then advance to [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks) for neural-potential engines — and finally close the loop with [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization), since a running simulation without analysis tooling (MDAnalysis, MDTraj, VMD) produces trajectories no one can interpret. For the broader map of the repository, start from [Overview](1-overview) and [Navigating the Curated List](2-navigating-the-curated-list).
