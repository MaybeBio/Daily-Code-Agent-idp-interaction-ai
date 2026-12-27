

This page gives you a sequenced route through **awesome-AI4MolConformation-MD**, a curated bibliography covering molecular conformations (small molecules, RNA, peptides, proteins, enzymes, antibodies, PPIs) and molecular dynamics studied with generative AI and deep learning [README.md](/README.md#L3-L4). The repository packs roughly 5,000 lines of literature into 40+ topic categories, which is overwhelming when read front-to-back — so this path converts the raw list into six ordered stages, each anchored to one catalog page. Follow the stages in order and you will build vocabulary first, get hands on data second, acquire physics context third, and only then enter the deep technical sections. If you have not yet seen how the list is organized, read [Navigating the Curated List](2-navigating-the-curated-list) before continuing.

Sources: [README.md](/README.md#L3-L4), [README.md](/README.md#L13-L38)

## What You Are Navigating

The repository is deliberately minimal in structure: one `README.md` holds all curated entries, and the `figure/` folder stores the hero image visualizing the protein conformational space that the whole collection targets.

```
awesome-AI4MolConformation-MD/
├── LICENSE                      # GPL license
├── README.md                    # ~5,078 lines — all curated papers live here
└── figure/
    ├── README
    └── afpro.png                # hero figure: protein space & conformations
```

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Every entry in `README.md` follows the same anatomy, so once you learn to parse one entry you can parse all of them: a bolded paper title with a year tag, the author list, and one or more links — journal DOI, plus optional `code`, `data`, or `Zenodo` links when the authors released artifacts. The menu at the top of the file organizes these entries into two halves: methods/architectures (Reviews through Agent-based-MD) and molecule-type applications (Small molecule through Material ensembles) [README.md](/README.md#L17-L38).

Sources: [README.md](/README.md#L7), [README.md](/README.md#L17-L38), [README.md](/README.md#L196-L198)

> [!TIP]
> The two-part menu is your mental map for the whole field: Part 1 answers *"which method should I use?"* while Part 2 answers *"what has been done for my molecule type?"*. Beginners should always resolve Part 1 questions before Part 2, because application papers assume the method vocabulary.

## The Reading Path at a Glance

The path below mirrors how knowledge actually stacks in this field: survey literature gives you the vocabulary, datasets give you something concrete to touch, physics fundamentals explain what the AI is approximating, tooling shows you how simulations run, machine-learned potentials bridge physics and AI, and generative architectures produce the conformational ensembles the repository is named for. Each stage points to exactly one catalog page so you never lose your place.

```mermaid
flowchart TD
    S1["Stage 1<br/>Orient: Read 2-3 survey papers<br/>to build vocabulary"]
    S2["Stage 2<br/>Ground: Download one benchmark<br/>dataset or package"]
    S3["Stage 3<br/>Physics: MD + force field basics<br/>(what AI is approximating)"]
    S4["Stage 4<br/>Tooling: engines, AI4MD frameworks,<br/>trajectory analysis"]
    S5["Stage 5<br/>Bridge: Neural network potentials<br/>(physics + ML)"]
    S6["Stage 6<br/>Generate: AlphaFold-based, VAE/GAN,<br/>diffusion, flow models"]
    S7{"Stage 7<br/>Which molecule<br/>type interests you?"}
    D1["Small molecules & peptides"]
    D2["Proteins & enzymes"]
    D3["RNA & nucleic acids"]
    D4["Antibodies"]
    D5["Complexes & PPIs"]
    D6["Materials & polymers"]

    S1 --> S2 --> S3 --> S4 --> S5 --> S6 --> S7
    S7 --> D1
    S7 --> D2
    S7 --> D3
    S7 --> D4
    S7 --> D5
    S7 --> D6
```

*Diagram prerequisite: read the boxes top-to-bottom — each arrow means "complete the earlier stage before starting the next," because application papers at Stage 7 assume you understand the methods from Stages 5–6.*

| Stage | Goal | Catalog Page | Approx. Effort |
|-------|------|--------------|----------------|
| 1 — Orient | Learn field vocabulary from surveys | [Reviews & Survey Literature](4-reviews-and-survey-literature) | 2–3 papers |
| 2 — Ground | Touch real benchmark data | [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) | 1 dataset |
| 3 — Physics | Understand MD & force fields | [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) + [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) | 2 papers |
| 4 — Tooling | Know the software landscape | [MD Engines & Frameworks](8-md-engines-and-frameworks), [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks), [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization) | skim + 1 tutorial |
| 5 — Bridge | Learn neural network potentials | [Neural Network Potentials](12-neural-network-potentials) | 2 papers |
| 6 — Generate | Study generative conformation models | [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) → [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models) → [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) | 3–4 papers |
| 7 — Apply | Pick your molecule domain | [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics), [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics), and peers | 2–3 papers |

Sources: [README.md](/README.md#L17-L38)

## Stage 1 — Orient with Reviews

The `Reviews` section sits at the very top of the curated list (line 47 onward), and this placement is intentional: survey papers compress thousands of primary papers into readable narratives. Start with the 2026 **good-practices guide for MD simulations in the FAIR-data era** to learn how simulations are stored, shared, and validated — this is process knowledge you will need regardless of specialization [README.md](/README.md#L55-L57). Follow it with the *"Beyond AlphaFold: from structure to function"* survey, which frames the central question of the entire repository — AlphaFold predicts static structures, but biology needs conformational ensembles [README.md](/README.md#L59-L61). A third anchor is *"From static structures to conformational ensembles: AI for protein sampling and dynamics"*, which directly previews every generative method you will meet in Stage 6 [README.md](/README.md#L67-L69).

Two more reviews deserve attention if you plan to go deeper into the ML side: *"Enhanced Sampling in the Age of Machine Learning"* covers how ML accelerates rare-event sampling [README.md](/README.md#L99-L101), and *"AI Enhanced Molecular Simulations"* (2023) remains one of the most cited orientation papers in the field [README.md](/README.md#L175-L177). Full coverage of this section lives in [Reviews & Survey Literature](4-reviews-and-survey-literature).

Sources: [README.md](/README.md#L47), [README.md](/README.md#L55-L57), [README.md](/README.md#L59-L61), [README.md](/README.md#L67-L69), [README.md](/README.md#L99-L101), [README.md](/README.md#L175-L177)

## Stage 2 — Ground Yourself with Data

Reading alone does not build intuition; the `Datasets and Package` section (starting line 187) lets you touch the objects this field studies. For protein-focused beginners, **PED** (Protein Ensemble Database) aggregates experimentally derived conformational ensembles with a browsable web interface [README.md](/README.md#L196-L198), and **DynaRepo** offers macromolecular conformational dynamics data [README.md](/README.md#L200-L202). If you want ML-ready training data instead, **mdCATH** is a large-scale MD dataset built specifically for data-driven computational biophysics [README.md](/README.md#L240-L242), and **nablaDFT** provides a conformational energy benchmark with public code [README.md](/README.md#L244-L246). The section also lists **MMolearn**, a Python package for streamlining generative models of biomolecular dynamics — the single entry in the `Package` subsection and a good first code artifact to star on GitHub [README.md](/README.md#L251-L259).

| Entry | Type | Best For | Artifact Links |
|-------|------|----------|----------------|
| PED | Database | Browsing real protein ensembles | web data portal |
| DynaRepo | Database | Macromolecular dynamics data | web data portal |
| mdCATH | MD dataset | Training/testing ML models on trajectories | code on GitHub |
| nablaDFT | Benchmark | Conformational energy prediction | code on GitHub |
| MMolearn | Package | Building your first generative model | code on GitHub |

The dedicated catalog page [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) expands this into a complete data landscape including quantum-chemistry-scale sets like OMol25 [README.md](/README.md#L212-L214).

Sources: [README.md](/README.md#L187-L190), [README.md](/README.md#L196-L198), [README.md](/README.md#L200-L202), [README.md](/README.md#L240-L242), [README.md](/README.md#L244-L246), [README.md](/README.md#L251-L259), [README.md](/README.md#L212-L214)

## Stage 3 — Physics Fundamentals

Before the AI sections make sense, you need the two concepts the machine learning is approximating: the molecular dynamics trajectory and the force field that drives it. The `Molecular dynamics` section (line 270) contains practice-oriented papers — for instance, the 2024 **STORMM** engine paper shows what a modern simulation engine actually computes [README.md](/README.md#L305-L307), and a 2026 paper on porting Amber force fields to GROMACS exposes how engines and force fields interlock [README.md](/README.md#L277-L279). The adjacent `Molecular Force Fields` subsection (line 315) covers parametrization, with entries like SURFF and SMartini demonstrating automated parameter assignment [README.md](/README.md#L322-L328). Treat this stage as conceptual, not exhaustive — the full treatment is in [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) and [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields).

Sources: [README.md](/README.md#L270), [README.md](/README.md#L277-L279), [README.md](/README.md#L305-L307), [README.md](/README.md#L315), [README.md](/README.md#L322-L328)

## Stage 4 — Survey the Tooling Landscape

Stage 4 is a skim, not a study: you need to know which software exists so that later papers make sense when they mention their stack. Three catalog pages cover this layer — [MD Engines & Frameworks](8-md-engines-and-frameworks) for classical simulation engines, [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks) for frameworks that fuse AI into the simulation loop, and [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization) for post-processing. Coarse-grained methods have their own page at [Coarse-Grained MD Resources](11-coarse-grained-md-resources) (the `CGMD` menu category), which you can defer until a project demands it. A practical beginner exercise: pick one engine mentioned in Stage 3 and find its analysis tooling on the trajectory page — this closes the simulation-to-insight loop mentally before you ever run one.

Sources: [README.md](/README.md#L19-L21), [README.md](/README.md#L270-L307)

## Stage 5 — Cross the Bridge with Neural Network Potentials

Neural network potentials (NNPs) are the hinge between the physics half of this repository and the AI half, and the catalog dedicates an entire cluster to them. The concept: replace the hand-parameterized force field from Stage 3 with a neural network trained on quantum-chemistry data like those from Stage 2. Entry points in the README include the `Neural Network Potentials` menu category [README.md](/README.md#L21), the `Neural Reactive Potential` section for bond-breaking chemistry [README.md](/README.md#L2059), and `AI-QuantumChem` for AI applied directly to electronic structure [README.md](/README.md#L2668). The MACE foundation model paper near the end of the file is a landmark example — a single pretrained potential serving materials chemistry at scale [README.md](/README.md#L5002-L5004). Begin with the survey *"Replacing Quantum Chemistry With Machine-Learned Interatomic Potentials: Revolution or Evolution?"* listed back in Reviews [README.md](/README.md#L87-L89), then continue to the full treatment in [Neural Network Potentials](12-neural-network-potentials), with reactive systems reserved for [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields).

Sources: [README.md](/README.md#L21), [README.md](/README.md#L87-L89), [README.md](/README.md#L2059), [README.md](/README.md#L2668), [README.md](/README.md#L5002-L5004)

> [!TIP]
> Notice the deliberate pedagogy in the list's ordering: quantum chemistry sections (`QuantumChem`, `Ab Initio`, `AI-QuantumChem`) appear *between* force fields and generative models because NNPs are trained on quantum data — if Stage 5 confuses you, a quick pass through [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio) fixes it.

## Stage 6 — Enter Generative Conformation Modeling

This is the repository's namesake territory, and the README's menu table arranges the generative families as a progression you can follow in order of increasing complexity. The `AlphaFold-based` section (line 2885) is the friendliest entry because it builds on tools many beginners already know: papers here perturb AlphaFold2/3 to make it output *ensembles* instead of single structures — examples include AFsample3 [README.md](/README.md#L2898-L2900), AlphaFold-RandomWalk [README.md](/README.md#L2974-L2976), and af2rave, which couples AlphaFold sampling with physics-based reweighting [README.md](/README.md#L2994-L2996). The VAE/GAN/autoregressive families trace back to classics like **ConfVAE** [README.md](/README.md#L3845-L3847). The diffusion family contains the field's most influential baselines — **GeoDiff** [README.md](/README.md#L3833-L3835) and **Torsional Diffusion** [README.md](/README.md#L3829-L3831) — plus recent protein-scale systems like BioEmu, which emulates protein equilibrium ensembles with generative deep learning [README.md](/README.md#L4275-L4277).

The recommended sub-order matches both difficulty and the catalog: [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) → [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models) → [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) → [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) → [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models). You can stop after the first three if your goal is application rather than method development.

Sources: [README.md](/README.md#L24-L28), [README.md](/README.md#L2885), [README.md](/README.md#L2898-L2900), [README.md](/README.md#L2974-L2976), [README.md](/README.md#L2994-L2996), [README.md](/README.md#L3829-L3835), [README.md](/README.md#L3845-L3847), [README.md](/README.md#L4275-L4277)

## Stage 7 — Branch into Your Molecule Domain

The second half of the README (`Molecular conformational dynamics by methods`, lines 32–38 of the menu) organizes papers by molecule type, and this is where you specialize. Choose the single branch matching your project and read 2–3 entries there — application papers now make sense because you carry the full method stack from Stages 1–6. The branching options and their catalog pages:

| If Your Target Is… | Catalog Page | First README Section to Scan |
|--------------------|--------------|------------------------------|
| Small molecules & peptides | [Small Molecule & Peptide Conformations](23-small-molecule-and-peptide-conformations) | conformer generation models (GeoDiff lineage) |
| Proteins & enzymes | [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) | protein ensemble literature near line 4150+ |
| RNA & nucleic acids | [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics) | `RNA conformational dynamics` at line 3856 |
| Antibodies | [Antibody Conformational Dynamics](26-antibody-conformational-dynamics) | AlphaFold-based VHH/antibody entries |
| Complexes & PPIs | [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) | Ligand-Protein / PPI menu categories |
| Materials & polymers | [Materials & Polymer Ensembles](28-materials-and-polymer-ensembles) | file-tail materials section (PolyConf, foundation potentials) |

Sources: [README.md](/README.md#L32-L38), [README.md](/README.md#L3856-L3865), [README.md](/README.md#L5026-L5028)

## Suggested Reading Order as a Weekly Plan

Translating the seven stages into a concrete schedule prevents the most common failure mode — stalling in survey reading forever. The plan below assumes roughly 4–6 focused hours per week and produces a working mental model of the field in about a month:

| Week | Activity | Deliverable |
|------|----------|-------------|
| 1 | Stage 1: read the FAIR-practices review + one AlphaFold-beyond survey | one-page glossary of 15 terms |
| 2 | Stage 2: clone one dataset repo (mdCATH or nablaDFT), inspect file formats | running data-loading notebook |
| 3 | Stage 3–4: read one MD fundamentals paper; skim engine/analysis pages | list of 3 tools matching your OS/GPU |
| 4 | Stage 5–6: read one NNP survey + one AlphaFold-based ensemble paper + GeoDiff | short note comparing physics vs. generative sampling |
| 5 | Stage 7: read 2 papers in your domain branch; identify one open-source codebase to reproduce | chosen specialization + repo shortlist |

Sources: [README.md](/README.md#L55-L57), [README.md](/README.md#L240-L246), [README.md](/README.md#L3833-L3835), [README.md](/README.md#L3856-L3865)

## Common Beginner Pitfalls

Reading a 5,000-line curated list has predictable failure patterns. The table below maps each pitfall to its remedy within the path structure:

| Pitfall | Symptom | Remedy |
|---------|---------|--------|
| Skipping Stage 1 | Unknown jargon in every later paper | Return to [Reviews & Survey Literature](4-reviews-and-survey-literature); never skip surveys |
| Only reading, never touching data | Concepts stay abstract | Stage 2 is mandatory — open one dataset portal |
| Jumping straight to diffusion models | Math without physical grounding | Insert [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) before [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) |
| Ignoring physics-only sections | Cannot evaluate AI-generated ensembles | Stage 3 exists precisely to prevent this |
| Reading all 28 catalog pages linearly | Burnout before Stage 7 | Read Stages 1–6 once, then branch once at Stage 7 |
| Confusing duplicate entries | Double-counting papers (the list has some) | Match by DOI link, not title |

Sources: [README.md](/README.md#L17-L38)

## Where to Go Next

You have the map; now walk it. Begin Stage 1 at [Reviews & Survey Literature](4-reviews-and-survey-literature), and keep [Navigating the Curated List](2-navigating-the-curated-list) open as your index reference while you move between stages. When you reach Stage 7 and commit to a domain, the [Overview](1-overview) page will help you re-frame the entire repository from your specialized vantage point. The repository is marked "Updating ..." [README.md](/README.md#L10), so revisit the Reviews section periodically — new survey papers are the field's signal that the reading path itself has shifted.
