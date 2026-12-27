

This page documents the **AI4MD Engines-Frameworks** section of the curated awesome-AI4MolConformation-MD list: simulation engines and frameworks where machine learning is woven into the dynamics loop itself — either as the force engine, as a plugin delivering neural forces, or as a generative emulator that replaces time-stepping entirely. It catalogues 11 frameworks and one signal paper, and is positioned deliberately between the classical simulation tooling and the machine-learned potential literature.

Sources: [README.md](README.md#L1-L10), [README.md](README.md#L667-L687)

## Scope and Section Boundaries

The README organizes its ~5,000-line inventory into strictly delimited sections, and this page's material is isolated in a single `### AI4MD Engines-Frameworks` block (lines 667–687). Understanding what sits immediately adjacent is essential for navigation: the preceding `### MD Engines-Frameworks` block (lines 630–663) covers classical engines such as Amber, GROMACS, OpenMM, and NAMD, and belongs to the [MD Engines & Frameworks](8-md-engines-and-frameworks) page. The following `### MD Trajectory Processing-Analysis` block (lines 692–703) covers post-simulation tooling and belongs to [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization).

The defining criterion for this page is **AI/ML integrated at the simulation-engine level**. Frameworks that *train* neural potentials without owning a simulation loop belong to [Neural Network Potentials](12-neural-network-potentials); literature on generative conformation-sampling *methods* (VAE, diffusion, flow models) belongs to the Generative Conformation Modeling domain starting at [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling).

Sources: [README.md](README.md#L630-L663), [README.md](README.md#L667-L687), [README.md](README.md#L692-L703)

## Position in the AI4MD Tooling Pipeline

The curated list reflects a layered simulation stack. Classical force fields and engines feed a separate lane where neural network potentials supply forces to AI-native frameworks, and every lane converges on trajectory/ensemble output for downstream analysis. This page is the junction where the machine-learned force lane meets the simulation engine layer.

```mermaid
flowchart LR
    subgraph UP["Upstream force sources"]
        FF["Force fields<br/>[page 7]"]
        NNP["Neural network potentials<br/>[page 12]"]
    end
    CE["Classical MD engines<br/>[page 8]"]
    AIF["AI4MD frameworks<br/>[page 9 - this page]"]
    GEN["Generative conformation models<br/>[pages 16-22]"]
    TA["Trajectory analysis & visualization<br/>[page 10]"]
    FF --> CE
    NNP --> AIF
    CE --> AIF
    GEN -.-> AIF
    AIF --> TA
```

Sources: [README.md](README.md#L13-L27), [README.md](README.md#L315-L340), [README.md](README.md#L667-L679)

## The Framework Inventory

The section lists 11 entries, each a maintained repository rather than a paper-only reference. The table below preserves the README's descriptions and adds an architectural classification derived from how each framework's own description states it obtains dynamics.

| Framework | Classification | Documented role | Repository |
|---|---|---|---|
| **BioEmu2** | Generative emulator | Foundation model for biomolecular structure and dynamics | [microsoft/bioemu2](https://github.com/microsoft/bioemu2) |
| **BioEmu** | Generative emulator | Scalable emulation of protein equilibrium ensembles with generative deep learning | [microsoft/bioemu](https://github.com/microsoft/bioemu) |
| **OpenMM 8** | Plugin host engine | Molecular dynamics simulation with machine learning potentials | [openmm/openmm](https://github.com/openmm/openmm) |
| **DeePMD-kit** | Native ML engine | Deep learning package for many-body potential energy representation and MD | [deepmodeling/deepmd-kit](https://github.com/deepmodeling/deepmd-kit) |
| **TorchMD** | Native ML engine | End-to-end MD engine using PyTorch | [torchmd/torchmd](https://github.com/torchmd/torchmd) |
| **TorchMD-NET** | NNP training layer | State-of-the-art neural network potentials (NNPs) and a mechanism to train them | [torchmd/torchmd-net](https://github.com/torchmd/torchmd-net) |
| **OpenMM-Torch** | Force plugin | OpenMM plugin to define forces with neural networks | [openmm/openmm-torch](https://github.com/openmm/openmm-torch) |
| **AI²BMD** | Native ML pipeline | AI-powered ab initio biomolecular dynamics simulation | [microsoft/AI2BMD](https://github.com/microsoft/AI2BMD) |
| **NeuralMD** | Neural dynamics model | Multi-grained symmetric differential equation model for learning protein-ligand binding dynamics | [chao1224/NeuralMD](https://github.com/chao1224/NeuralMD) |
| **TorchSim** | Native ML engine | Next-generation open-source atomistic simulation engine for the MLIP era | [Radical-AI/torch-sim](https://github.com/Radical-AI/torch-sim) |
| **DFTB+** | Fast QM baseline | Fast quantum mechanical atomistic calculations via the Density Functional Tight Binding method | [dftbplus/dftbplus](https://github.com/dftbplus/dftbplus) |

Two structural observations follow directly from this inventory. First, the **TorchMD ecosystem appears twice** — the engine (`TorchMD`) and its potential-training companion (`TorchMD-NET`) are listed as separate entries, signalling that the curator treats the engine/potential split as architecturally meaningful. Second, **OpenMM appears in both adjacent sections**: as a classical engine on page 8 (line 634) and as an ML-capable host on this page (line 671) — the same codebase bridges both worlds via its plugin interface.

Sources: [README.md](README.md#L667-L679), [README.md](README.md#L630-L646)

## Architectural Integration Patterns

Despite surface diversity, the 11 frameworks resolve into three repeatable integration patterns. The distinction is *where* the neural computation enters the simulation pipeline:

```mermaid
flowchart LR
    subgraph TRAIN["Force-model layer"]
        TMN["TorchMD-NET"]
        DFTBP["DFTB+ fast QM baseline"]
    end
    subgraph NAT["Pattern 1: Native ML engines"]
        TMD["TorchMD"]
        TSIM["TorchSim"]
        DPK["DeePMD-kit"]
    end
    subgraph PLUG["Pattern 2: Plugin architecture"]
        OMT["OpenMM-Torch"]
        OM8["OpenMM 8"]
        A2B["AI2BMD"]
    end
    subgraph EMU["Pattern 3: Generative emulation"]
        BE["BioEmu"]
        BE2["BioEmu2"]
        NMD["NeuralMD"]
    end
    TMN -->|"trained forces"| NAT
    TMN -->|"forces as plugin"| PLUG
    DFTBP -.->|"non-NN accuracy reference"| PLUG
    NAT -->|"MD trajectories"| OUT["Ensembles / trajectories<br/>to page 10"]
    PLUG --> OUT
    EMU -->|"equilibrium ensembles"| OUT
```

Sources: [README.md](README.md#L667-L679)

### Pattern 1 — Native ML Engines

TorchMD, TorchSim, and DeePMD-kit are engines built around a machine-learned description of the potential energy surface from the ground up. Their descriptions share a common signature: PyTorch-based or deep-learning-native execution ("End-To-End MD Engine using PyTorch", "simulation engine for the MLIP era", "deep learning package for... molecular dynamics"). The simulation integrator, the potential, and often the training pipeline share one differentiable framework, which is what makes these engines "end-to-end" in the README's own vocabulary. The practical consequence for a developer is a single dependency stack: train a model in the engine's framework, then run dynamics without format conversion or inter-process bridges.

Sources: [README.md](README.md#L667-L679)

### Pattern 2 — Plugin and Extension Architecture

OpenMM 8, OpenMM-Torch, AI²BMD, and DFTB+ represent the extension strategy: keep a mature simulation core, and attach the ML component at a defined interface. OpenMM-Torch is the clearest specimen — its documented role is "OpenMM plugin to define forces with neural networks", meaning the neural model is mounted as one force term inside the existing engine rather than replacing it. AI²BMD ("AI-powered ab initio biomolecular dynamics simulation") extends this idea to ab initio-level accuracy, and DFTB+ anchors the pattern's boundary: it is listed here as a fast quantum-mechanical engine, i.e., the non-neural accuracy reference that ML potentials are typically benchmarked against.

> [!TIP]
> The plugin pattern is surgical, not total: with OpenMM-Torch only the neural force term is substituted while the remainder of the force field stays classical. This is why OpenMM legitimately appears on both page 8 and page 9 — the same engine host supports either strategy depending on which plugins are loaded.

Sources: [README.md](README.md#L667-L679)

### Pattern 3 — Generative Emulation

BioEmu, BioEmu2, and NeuralMD change the physics-to-sampling relationship itself. The BioEmu entries are described as "emulation of protein equilibrium ensembles" — the generative model produces ensemble-level structure distributions directly rather than integrating an energy surface step by step. NeuralMD takes a related but distinct route: it learns binding dynamics with a neural differential-equation model ("Multi-Grained Symmetric Differential Equation Model for Learning Protein-Ligand Binding Dynamics") rather than evaluating a trained potential at every classical timestep. These entries form the conceptual bridge from this tooling page to the generative modeling catalog.

> [!TIP]
> Pattern 3 trades timestep-level dynamics for ensemble-level output. When your deliverable is an equilibrium conformational ensemble (the dominant use case in this repository's protein-conformation focus), emulation avoids the cost of long integration; when your deliverable is kinetic detail, Patterns 1–2 retain the integration loop.

Sources: [README.md](README.md#L667-L679)

## The Signal Paper: AI Agents Writing MD Engines

The section carries exactly one paper entry, and its title is a trend statement in itself: **"AI agents write the fastest GPU molecular dynamics engine"** (De Fabritiis & Doerr, arXiv:2612.15283, 2026, code at `acellera/acemd-engine`). Placed inside an engines-and-frameworks section rather than the reviews or AI4MD literature sections, it indicates that the curator reads autonomous code generation not as a method paper but as a *new way engines get built*. For teams evaluating build-vs-adopt decisions in this space, it is the section's only forward-looking entry.

Sources: [README.md](README.md#L685-L687)

## Framework Selection Guide

Mapping documented roles to common engineering objectives yields a direct selection matrix:

| Engineering objective | Candidate frameworks | Why, per documented role |
|---|---|---|
| Fast protein equilibrium ensembles | BioEmu, BioEmu2 | "Scalable emulation of protein equilibrium ensembles"; "foundation model for biomolecular structure and dynamics" |
| One-stack training + simulation in PyTorch | TorchMD, TorchMD-NET | "End-To-End MD Engine using PyTorch" paired with NNP training mechanism |
| Extend an existing OpenMM workflow with NN forces | OpenMM 8, OpenMM-Torch | Engine "with machine learning potentials"; "plugin to define forces with neural networks" |
| Many-body potential representation at scale | DeePMD-kit | "Deep learning package for many-body potential energy representation and molecular dynamics" |
| Ab initio-level biomolecular dynamics | AI²BMD | "AI-powered ab initio biomolecular dynamics simulation" |
| Protein–ligand binding dynamics | NeuralMD | Learned binding dynamics via symmetric differential equation model |
| MLIP-era atomistic simulation beyond single molecules | TorchSim | "Next-generation... atomistic simulation engine for the MLIP era" |
| Fast quantum-mechanical reference calculations | DFTB+ | "Fast quantum mechanical atomistic calculations" via DFTB |

Sources: [README.md](README.md#L667-L679)

## Repository Layout and Visual Identity

The repository itself is a deliberately thin artifact: a single 5,078-line `README.md` carrying the entire curated list, a GPL license, and one figure. There is no code, no build system, and no per-section source files — all documentation on this catalog site is a structured projection of that README.

```
awesome-AI4MolConformation-MD/
├── LICENSE                          # GPL
├── README.md                        # entire curated list (5,078 lines)
└── figure/
    ├── README                       # caption: AlphaFold protein universe
    └── afpro.png                    # repository banner image
```

The banner frames the repository's scientific motivation — structural coverage of the protein universe — which is precisely the conformational space the frameworks on this page are engineered to sample:

![AlphaFold reveals the structure of the protein universe](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L1-L10), [figure/README](figure/README#L1)

## Recommended Reading Path

For intermediate developers entering through this page, the catalog supports three productive continuations. To understand the classical engines these frameworks extend or replace, read [MD Engines & Frameworks](8-md-engines-and-frameworks) first. To go one layer deeper into how the force models consumed by Pattern 1 and Pattern 2 frameworks are built and validated, proceed to [Neural Network Potentials](12-neural-network-potentials). To handle what these frameworks produce, continue to [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization).

Two lateral paths are also valuable: because Pattern 3 frameworks border on generative modeling, the conceptual foundations are developed in [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models); and to see these engines applied to real systems, jump to the application domain starting at [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics).
