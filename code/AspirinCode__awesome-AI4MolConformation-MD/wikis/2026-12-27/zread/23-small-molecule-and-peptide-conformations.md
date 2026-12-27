

This page documents the **Small Molecule & Peptide Conformations** domain of the `awesome-AI4MolConformation-MD` curated list — a community-maintained index of papers applying generative AI and deep learning to molecular conformations and molecular dynamics. Within the repository's README, this domain corresponds to two dedicated sections: **"Small molecule conformational dynamics"** (29 curated entries spanning 2021–2026) and **"Peptide conformational dynamics"** (7 entries spanning 2023–2026). Every entry follows a uniform citation format: paper title with year, author list, and links to the publication DOI plus optional code, data, or archived (Zenodo) resources. This page explains what each section contains, how entries are organized, and how beginners should read them.

Sources: [README.md](README.md#L3-L4), [README.md](README.md#L3724-L3848), [README.md](README.md#L3921-L3957)

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L7)

## Where This Page Sits in the Repository Architecture

The README organizes its content along **two orthogonal axes**. The first axis, "Deep Learning-molecular conformations," catalogs resources **by algorithmic method** — Reviews, Diffusion-based, Flow-based, GNN-based, LLM-MD, and so on. The second axis, "Molecular conformational dynamics by methods," catalogs resources **by molecule type** — small molecules, RNA, peptides, proteins, enzymes, antibodies, and complexes. This page is your guide to the first two stops of that molecule-type axis: small molecules and peptides. The diagram below shows this positioning:

```mermaid
graph TD
    A["awesome-AI4MolConformation-MD<br/>README.md curated list"] --> B["Axis 1: by method<br/>Diffusion, Flow, GNN, LLM..."]
    A --> C["Axis 2: by molecule type"]
    C --> D["Small molecule<br/>29 entries"]
    C --> E["RNA"]
    C --> F["Peptide<br/>7 entries"]
    C --> G["Protein / Enzymes /<br/>Antibody / Complexes / Materials"]
    D --> H["THIS PAGE:<br/>Small Molecule &<br/>Peptide Conformations"]
    F --> H
```

The two axes deliberately overlap: a peptide-diffusion paper appears under both the "Diffusion-based" method section and the "Peptide conformational dynamics" domain section. This is intentional design — method sections answer *"which algorithms exist?"* while domain sections answer *"what has been done for this molecule class?"*

> [!TIP]
> When estimating the state of the field from entry counts, remember entries are cross-listed. For example, PepFlow appears in both the Diffusion-based section and the Peptide section — the same paper is reachable through two different mental models.

Sources: [README.md](README.md#L13-L38), [README.md](README.md#L3718-L3724)

## Anatomy of a Curated Entry

Every entry in these sections follows an identical three-line structure, making the list scannable and machine-parseable. Consider the most recent small-molecule entry as a template:

| Field | Meaning | Example from entry |
|---|---|---|
| **Title [Year]** | Paper name with publication year in brackets | Scalable Low-Energy Molecular Conformer Generation with Quantum Mechanical Accuracy [2026] |
| **Authors** | Full author list | Filipp Nikitin, Dylan M. Anstine, Roman Zubatyuk, et al. |
| **Venue link** | Journal/conference DOI | Nat Comput Sci (2026) |
| **Preprint link** *(optional)* | arXiv/ChemRxiv/bioRxiv version | ChemRxiv (2025) |
| **Code link** *(optional)* | `[code]` → implementation repository | github.com/isayevlab/LoQI |
| **Archive link** *(optional)* | `[Zenodo]`/`[data]` → versioned DOI snapshot | Zenodo DOI |

> [!TIP]
> The list distinguishes `[code]` (a live repository that may change) from `[Zenodo]`/`[data]` (an immutable, citable archive). For reproducible experiments, prefer the archived DOI; for active development, follow the GitHub link.

Sources: [README.md](README.md#L3733-L3735)

## Small Molecule Conformational Dynamics

**The problem being solved:** given only a 2D molecular graph (e.g., a SMILES string), predict the ensemble of low-energy 3D conformations the molecule can adopt. This is foundational for drug discovery — a ligand must adopt the right 3D shape to bind its target — and for chemistry, where transition-state geometries determine reaction rates. The section's 29 entries span six years and cover conformer generation, bioactive conformation prediction for drug-like molecules, transition-state sampling, and ML-accelerated enhanced sampling of conformational free-energy landscapes.

Sources: [README.md](README.md#L3724-L3732), [README.md](README.md#L3745-L3747), [README.md](README.md#L3777-L3779)

The entries organize naturally into a **taxonomy of generative paradigms**, each with a distinct mathematical approach to sampling the conformational space:

```mermaid
graph LR
    G["2D molecular graph"] --> P["Generative conformer sampler"]
    P --> D["Diffusion<br/>GeoDiff / Torsional Diffusion"]
    P --> FM["Flow matching<br/>ET-Flow"]
    P --> V["VAE / bilevel optimization<br/>ConfVAE"]
    P --> RL["Reinforcement learning<br/>Conformer-RL"]
    P --> ADV["Adversarial / GAN<br/>COSMIC"]
    P --> TR["SE(3) transformers<br/>WGFormer"]
    P --> ES["Enhanced-sampling hybrids<br/>Twister / DL-assisted MD"]
    P --> TS["Transition-state models<br/>TSDiff / SphereDiff-TS"]
    P --> O["3D conformer ensemble"]
```

The table below maps representative entries to their paradigms, so a beginner can pick a starting point by preferred technique:

| Paradigm | Representative Entry | Year | Venue | Code | Beginner Takeaway |
|---|---|---|---|---|---|
| Diffusion (torsion-space) | Torsional diffusion for molecular conformer generation | 2022 | NeurIPS | gcorso/torsional-diffusion | Generate conformers by denoising torsion angles only — ignores bond lengths/angles |
| Diffusion (full geometry) | GeoDiff: A Geometric Diffusion Model | 2022 | ICLR | MinkaiXu/GeoDiff | Diffusion directly on 3D coordinates |
| Diffusion (accelerated) | EC-Conf: Ultra-fast Diffusion with Equivariant Consistency | 2023 | arXiv | — | Fewer denoising steps for speed |
| Diffusion (local+global) | DihedralsDiff | 2025 | J. Chem. Inf. Model. | Harvard Dataverse | Unifies local rings and global chain geometry |
| Flow matching | ET-Flow: Equivariant Flow-Matching for Molecular Conformer Generation | 2024 | NeurIPS | shenoynikhil/ETFlow | Deterministic-probability alternative to diffusion |
| Flow matching (template-guided) | Template-Guided 3D Molecular Pose Generation | 2025 | arXiv | Zenodo 15395813 | Uses a known template structure as a scaffold |
| VAE / bilevel programming | An End-to-End Framework via Bilevel Programming | 2021 | ICML | MinkaiXu/ConfVAE-ICML21 | Early foundational work for the whole field |
| Reinforcement learning | Conformer-RL | 2022 | J. Comput. Chem. | ZimmermanGroup/conformer-rl | RL library framing conformer search as reward optimization |
| Energy-inspired optimization | Energy-inspired molecular conformation optimization | 2022 | ICLR | guanjq/confopt_official | Learns to mimic physics-based relaxation |
| Adversarial / GAN | COSMIC: Internal Coordinates with an Adversarial Framework | 2024 | J. Chem. Inf. Model. | insilicomedicine/COSMIC | GAN operating in internal (torsion) coordinates |
| SE(3) transformer | WGFormer (Wasserstein Gradient Flows) | 2025 | ICML | FanmengWang/WGFormer | Transformer variant with geometric equivariance |
| Enhanced-sampling hybrid | Sampling Free Energy Landscapes of Active Pharmaceutical Ingredients | 2025 | J. Chem. Theory Comput. | ucecvan/Twister | ML applied to real drug molecules' landscapes |
| Transition-state generation | Diffusion-based generative AI for exploring transition states (TSDiff) | 2024 | Nat Commun | seonghann/tsdiff | 2D graph → transition-state 3D geometry |
| Benchmark / dataset | Learning Over Molecular Conformer Ensembles: Datasets and Benchmarks (MARCEL) | 2023 | NeurIPS AI4Science WS | SXKDZ/MARCEL | Standardized evaluation for this task |

Sources: [README.md](README.md#L3829-L3847), [README.md](README.md#L3813-L3815), [README.md](README.md#L3761-L3767), [README.md](README.md#L3785-L3791), [README.md](README.md#L3837-L3843), [README.md](README.md#L3753-L3755), [README.md](README.md#L3777-L3779), [README.md](README.md#L3821-L3823)

Beyond the paradigm table, the section reveals three **application threads** worth following independently. First, *industrial workflows*: conformer pipelines for COSMO-RS solvation calculations and rapid transition-state ensembles via constrained distance geometry show how these methods plug into real computational chemistry toolchains. Second, *physics-informed generation*: approaches that inject physical priors into diffusion models for drug-like molecules, or evaluate machine-learned potentials for transition-path sampling on canonical testbeds (alanine dipeptide, azobenzene). Third, *bioactive conformation prediction*: AI that predicts which conformer a small molecule adopts when actually bound to a protein target, rather than just any low-energy shape.

Sources: [README.md](README.md#L3737-L3743), [README.md](README.md#L3781-L3783), [README.md](README.md#L3773-L3775), [README.md](README.md#L3745-L3747)

## Peptide Conformational Dynamics

**The problem being solved:** peptides (short amino-acid chains) occupy an awkward middle ground — too large and flexible for standard small-molecule conformer tools, yet too small to benefit from protein-folding models. The section's 7 entries concentrate heavily on **macrocyclic peptides** (rings of 6+ residues), whose closed-loop topology makes conformational sampling notoriously difficult: every torsion change propagates ring-strain globally.

Sources: [README.md](README.md#L3921-L3930)

Unlike the small-molecule section, the peptide section is compact enough to list completely — a realistic weekend's reading for a beginner:

| Entry | Year | Approach | Resource |
|---|---|---|---|
| Graph Learning on Ensembles of Cyclic Peptides | 2026 | Graph neural networks (EGNN) applied to peptide ensemble modeling | [code](https://github.com/AaronFeller/EnsembleEGNN) |
| Extending AIMNet2 to Macrocyclic Peptides | 2026 | Data-efficient continual training of a neural network potential | ChemRxiv |
| Memory kernel minimization-based neural networks | 2025 | Discovering slow collective variables of peptide dynamics | [code](https://github.com/markovmodel/mdshare) |
| Scoring Conformational Metastability of Macrocyclic Peptides | 2025 | Binding-pose metadynamics to rank metastable states | J. Chem. Inf. Model. |
| CREMP: Conformer-rotamer ensembles of macrocyclic peptides | 2024 | **Dataset** — ML-ready conformer/rotamer ensembles | [code](https://github.com/Genentech/cremp) |
| Direct conformational sampling from peptide energy landscapes (PepFlow) | 2024 | Hypernetwork-conditioned diffusion sampling energy landscapes | [code](https://gitlab.com/oabdin/pepflow) |
| Structural Ensemble Generation of Macrocyclic Peptides (Ringer) | 2023 | **Internal-coordinate diffusion** — diffusion over torsions to respect ring closure | [code](https://github.com/genentech/ringer) |

Sources: [README.md](README.md#L3931-L3957)

Two entries deserve special beginner attention. **CREMP** (2024) is a dataset rather than a model — it provides machine-learning-ready conformer-rotamer ensembles of macrocyclic peptides, which means you can train and benchmark your own models without running expensive simulations first. **Ringer** (2023) demonstrates the key domain insight of this section: performing diffusion in *internal coordinates* (torsion angles) rather than Cartesian coordinates automatically respects the geometric constraints that make macrocycles hard, a design pattern that echoes the torsion-space strategy in the small-molecule entry Torsional Diffusion.

Sources: [README.md](README.md#L3947-L3957), [README.md](README.md#L3829-L3831)

## Small Molecules vs. Peptides: A Comparative View

The two sections of this page solve related but structurally distinct problems. This comparison table summarizes the differences a newcomer should internalize before choosing which literature to read first:

| Dimension | Small Molecules | Peptides |
|---|---|---|
| Typical scale | Tens of atoms | ~10–50 amino-acid residues |
| Dominant degrees of freedom | Rotatable bonds (torsions) | Backbone torsions (φ/ψ), rotamers, cis/trans isomerization |
| Hard mode | Multiple low-energy wells; bioactive vs. free conformer mismatch | **Ring closure strain** in macrocycles; global coupling of torsions |
| Generative answer | Coordinate-space or torsion-space diffusion/flow; RL; GANs | Internal-coordinate diffusion; hypernetwork conditioning; ML potentials |
| Benchmark resource in list | MARCEL benchmark (2023) | CREMP dataset (2024) |
| Primary application | Drug discovery, transition-state chemistry | Macrocyclic drug scaffolds, binder design |
| Catalog method page to deepen | [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) | [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) |

Sources: [README.md](README.md#L3724-L3848), [README.md](README.md#L3921-L3957)

## A Beginner's Reading Path Through This Page

Because every entry carries a code or data link, this page works as a hands-on curriculum, not just a bibliography. The recommended path:

```mermaid
flowchart TD
    S["Start: read this page"] --> Q{"Which molecule type?"}
    Q -->|Small molecule| SM["Scan paradigm table<br/>pick ONE row"]
    Q -->|Peptide| PE["Read peptide table<br/>start with CREMP dataset"]
    SM --> C["Clone the code repo of<br/>1-2 entries and run demos"]
    PE --> C
    C --> M["Deepen theory on the<br/>matching method page"]
    M --> N["Cross over to neighbor<br/>molecule-type pages"]
```

Concretely: (1) pick a paradigm row from the small-molecule table and follow its `[code]` link — the 2021–2022 entries (ConfVAE, GeoDiff, Torsional Diffusion) have the most mature documentation and community usage; (2) for peptides, begin with CREMP to get data before models; (3) only then move to the theoretical method pages to understand *why* the algorithms work.

Sources: [README.md](README.md#L3833-L3847), [README.md](README.md#L3947-L3949)

## Where to Go Next

This page is the first of six molecule-type application domains. Natural continuations:

- **Method theory for the papers above**: [Diffusion & Score-Based Models](19-diffusion-and-score-based-models), [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models), [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models), [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning), and [GNN & Transformer Backbones](18-gnn-and-transformer-backbones)
- **Datasets & benchmarks** (including MARCEL-style evaluation infrastructure): [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages)
- **Larger, more structured molecules**: [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) and [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics)
- **Small molecules in context** (bound inside binding pockets and complexes): [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions)
- **Orientation material** if you arrived here directly: [Overview](1-overview), [Navigating the Curated List](2-navigating-the-curated-list), and [Beginner Reading Path](3-beginner-reading-path)
