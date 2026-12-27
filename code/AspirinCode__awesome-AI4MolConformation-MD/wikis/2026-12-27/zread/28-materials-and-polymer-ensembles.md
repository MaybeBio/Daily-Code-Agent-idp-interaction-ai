

This page documents the **`### Material dynamics`** section of the curated list — the terminal entry in the *Molecule-Type Application Domains* group. While every other section in that group covers a biomolecular class (proteins, RNA, antibodies, complexes), this section inverts the lens: it curates literature where machine-learned potentials, generative models, and agentic frameworks are applied to **non-biological condensed matter** — polymers, metal-organic frameworks (MOFs), covalent organic frameworks (COFs), crystalline solids, electrolytes, catalysts, and nuclear fuels. For advanced developers, it functions as an index into the materials-science wing of the AI4MD ecosystem.

Sources: [README.md](/README.md#L37), [README.md](/README.md#L4903-L5068)

## Scope and Position in the Catalog

The section is anchored as `#material-dynamics` under the menu label **"Material ensembles"**, listed alongside biomolecular sibling sections in the second menu table. It is the final substantive section of the README: its header sits at line 4903, its last entry terminates at line 5068, and only blank lines follow to EOF. The section contains **40 entries** (39 unique — one entry is duplicated verbatim), spanning publication years **2023 through 2026**. Its placement at the end of the catalog is deliberate in the list's own ordering: it is grouped under "Molecular conformational dynamics by methods", meaning these entries are selected for their treatment of *ensemble-level conformational behavior* in materials, not merely for isolated property prediction.

Sources: [README.md](/README.md#L37), [README.md](/README.md#L4866-L4868), [README.md](/README.md#L4903-L4909), [README.md](/README.md#L5066-L5078)

## Anatomy of a Curated Entry

Every entry follows a strict four-part schema, which makes the section machine-parseable and consistent for scripted ingestion:

| Slot | Format | Example (from SimPoly entry) |
|------|--------|------------------------------|
| Title | `**Bold title** [year]` | `**SimPoly: Simulation of polymers with machine learning force fields derived from first principles** [2026]` |
| Authors | Plain text, second line | `Simm, G.N.C., Hélie, J., Schulz, H. et al.` |
| Venue link | Markdown link with DOI/arXiv | `[Nat Commun (2026)](https://doi.org/10.1038/s41467-026-78736-x)` |
| Artifacts | Pipe-delimited extras | `\| [code](https://github.com/microsoft/simpoly)` |

Artifact suffixes observed in this section include `[code]` (GitHub/GitLab repositories), `[data]` and `[Zenodo]` (archived datasets), and rarely a standalone DOI. Roughly **two-thirds of entries carry at least one executable or archival artifact** — a deliberately high engineering signal-to-citation ratio for an advanced audience.

> [!TIP]
> When parsing this section programmatically, split artifact links on the literal ` | ` delimiter and classify them by link text (`code`, `data`, `Zenodo`) rather than URL pattern — Zenodo DOI-style links appear both as `[Zenodo]` and `[data]` labels.

Sources: [README.md](/README.md#L4914-L4916), [README.md](/README.md#L4910-L4912), [README.md](/README.md#L5026-L5028)

## Temporal Composition

The section's year distribution reveals a catalog that is heavily front-loaded with the most recent literature:

| Year | Entries | Representative anchors |
|------|---------|------------------------|
| 2023 | 1 | MD-GNN graph convolutional energy prediction |
| 2024 | 5 | GPUMD 16-metal potential; MOF active learning; proton transport NN-MD |
| 2025 | 11 | MACE-MP-0 foundation model; PolyConf; bamboo electrolyte MLFF; DREAMS agentic engine |
| 2026 | 23 | GRACE cluster expansion; uMOF; OTF-MLFF-Tg glass transition; MolCryst database |

This skew is not accidental: the materials-MLIP field inflected in 2024–2025 with the release of universal foundation potentials, and the 2026 entries are dominated by **fine-tuning, benchmarking, and domain-specialization** work built on top of those foundations. One exact duplicate exists — *"Universal Thermodynamic Interatomic Potentials for Crystalline Materials"* (Nam et al., arXiv:2608.14502) appears at both L4954 and L4966 — a deduplication target for maintainers. A second near-duplicate pattern exists within the GRACE work itself: the `grace-runtime` entry (latent-space extrapolation grading) and `grace-tensorpotential` entry (the underlying architecture) are companion artifacts of the same ICAMS line of work, not duplicates.

Sources: [README.md](/README.md#L4954-L4956), [README.md](/README.md#L4966-L4968), [README.md](/README.md#L4926-L4932), [README.md](/README.md#L5002-L5004)

## Thematic Architecture

Although the README presents the section as a flat list, the 40 entries decompose into six verifiable thematic clusters with a clear dependency structure: **foundation potentials** feed **domain adaptation**, which in turn enables **generative ensemble sampling**, **property evaluation**, and **autonomous/scaled simulation**. The following concept map encodes these relationships:

```mermaid
graph TD
    subgraph F["Foundation Potentials (universal)"]
        MACE["mace-mp: atomistic foundation model<br/>(JCP 2025)"]
        MATGL["MatGL: charge-aware linear-scaling<br/>(Nat Comput Sci 2026)"]
        GRACE["GRACE: graph atomic cluster expansion<br/>(npj Comput Mater 2026)"]
        METALS["16-element metal potential<br/>(Nat Commun 2024)"]
    end

    subgraph A["Domain Adaptation"]
        OTF["OTF-MLFF-Tg: on-the-fly MLFF<br/>polymer glass transition (JCIM 2026)"]
        BAMBOO["bamboo: liquid electrolytes<br/>(Nat Mach Intell 2025)"]
        MOFAL["MOF temperature-driven<br/>active learning (npj 2024)"]
        AUTO["AutoBADDIE: Li polymer<br/>electrolytes (Chem Mater 2025)"]
    end

    subgraph G["Generative Ensemble Sampling"]
        POLY["PolyConf: hierarchical generative<br/>polymer conformations (ICML 2025)"]
        SIMPOLY["SimPoly: first-principles<br/>polymer MLFF (Nat Commun 2026)"]
        GRAPH["Architected graphene<br/>design (EML 2024)"]
    end

    subgraph E["Benchmarks & Property Evaluation"]
        MECH["Mechanical properties across<br/>material classes (Commun Chem 2026)"]
        UMOLF["uMOF / MolCryst:<br/>MLIP databases & benchmarks"]
        EMB["ElectrolyteMD-Bench:<br/>AI-agent MD benchmark (2026)"]
    end

    subgraph S["Scale & Autonomy"]
        CT["chemtrain-deploy:<br/>million-atom MD (JCTC 2025)"]
        ARK["ARK: relational knowledge<br/>distillation (npj 2026)"]
        DREAMS["DREAMS: agentic materials<br/>simulation (2025)"]
    end

    F --> A
    F --> E
    A --> G
    A --> S
    G --> E
    S --> E
```

Sources: [README.md](/README.md#L5002-L5004), [README.md](/README.md#L4938-L4940), [README.md](/README.md#L5026-L5028), [README.md](/README.md#L5018-L5020), [README.md](/README.md#L5010-L5012)

### Cluster 1 — Polymer Conformations and Mechanics

This is the cluster that most directly justifies the page's catalog title. **SimPoly** delivers polymer simulation with machine learning force fields derived from first principles, while **OTF-MLFF-Tg** targets the *glass transition temperature* — one of polymer physics' hardest ensemble observables — using on-the-fly learned force fields. On the generative side, **PolyConf** (ICML 2025) produces polymer conformations through *hierarchical generative models*, and a 2024 Extreme Mechanics Letters entry uses a generative AI model trained on MD for rapid mechanical design of **architected graphene**. The cluster closes the loop with **AutoBADDIE**, which learns classical interatomic potentials end-to-end to benchmark anion polarization effects in lithium polymer electrolytes.

Sources: [README.md](/README.md#L4914-L4916), [README.md](/README.md#L4938-L4940), [README.md](/README.md#L5026-L5028), [README.md](/README.md#L5054-L5056), [README.md](/README.md#L5042-L5044)

### Cluster 2 — Universal Foundation Potentials

Four entries establish the substrate on which the rest of the section operates. **mace-mp** (the MACE-MP-0 foundation model, J. Chem. Phys. 2025) is the canonical universal atomistic materials model. **GRACE** (graph atomic cluster expansion, npj Computational Materials 2026) contributes a foundational MLIP architecture, with a companion `grace-runtime` entry adding a *latent-space extrapolation grade* — an explicit out-of-distribution confidence signal for when the foundation model leaves its training manifold. **MatGL** provides a *linear-scaling, charge-aware* foundation potential, and a Nature Communications 2024 entry delivers a general-purpose potential for **16 elemental metals and their alloys**. A separate arXiv entry formalizes *universal thermodynamic interatomic potentials for crystalline materials*.

Sources: [README.md](/README.md#L5002-L5004), [README.md](/README.md#L4926-L4932), [README.md](/README.md#L4910-L4912), [README.md](/README.md#L5046-L5048), [README.md](/README.md#L4954-L4956)

### Cluster 3 — Frameworks, MOFs, and Molecular Crystals

Porous and crystalline framework materials receive dedicated database-and-benchmark treatment. **uMOF** unifies a database, benchmark suite, and MLIPs for metal-organic frameworks; **MolCryst-MLIPs** provides a machine-learned interatomic potential *database* for molecular crystals; and a temperature-driven **active learning** pipeline (npj Comput Mater 2024) achieves quantum-accurate MOF potentials. A high-temperature MOF chemistry benchmark stress-tests universal MLIPs outside their comfort zone, and a *Chemistry of Materials* entry extends transferability to the **elastic and vibrational properties of 2D covalent organic frameworks** across C/H/O/N chemistry.

Sources: [README.md](/README.md#L4934-L4936), [README.md](/README.md#L4994-L4996), [README.md](/README.md#L5050-L5052), [README.md](/README.md#L4990-L4992), [README.md](/README.md#L4978-L4980)

### Cluster 4 — Electrochemical and Energy Materials

The largest application cluster targets batteries, electrocatalysis, and transport phenomena: fine-tuned universal potentials for **Li electrode potentials** in battery electrolytes (JACS 2026), the **bamboo** framework for predictive liquid-electrolyte MLFF development (Nature Machine Intelligence 2025), coordination/diffusion in a **lithiated gallium electrode** (PCCP 2026), universal-NNP dynamics of the **Li-metal/garnet solid electrolyte interface** (2024), energetically-anchored MLIP embeddings for **hydrogen evolution electrocatalysts**, ML-driven discovery of a bulk phase transformation driving **ammonia synthesis on barium hydride** (Nat Commun 2025), **proton transport** in water gated by sequential hydrogen-bond exchange (Nature Chemistry 2024), and **fission gas diffusion in uranium oxide nuclear fuels** (Physical Review B 2026).

Sources: [README.md](/README.md#L4922-L4924), [README.md](/README.md#L5030-L5032), [README.md](/README.md#L4998-L5000), [README.md](/README.md#L5062-L5064), [README.md](/README.md#L4918-L4920), [README.md](/README.md#L5034-L5036), [README.md](/README.md#L5058-L5060), [README.md](/README.md#L4962-L4964)

### Cluster 5 — Benchmarks, Defects, and Long-Range Physics

A verification-oriented cluster audits the field's claims: mechanical-property prediction evaluated **across material classes** with universal MLIPs (Communications Chemistry 2026), DFT-versus-MLP accuracy of **elastic properties** of inorganic materials, **ElectrolyteMD-Bench** — which asks how well *AI agents* (not just potentials) conduct MD across electrolyte solvation regimes — universal-MLIP **defect screening** (Small 2025), **long-range** MLIPs for defect energetics in SrTiO₃, a symmetry-adapted ML program (**SALTED**) for predicting **electron densities** in molecules and materials, an ML-augmented MD–Monte Carlo framework for **nanoconfined fluid adsorption**, and graph-convolutional prediction of **MD potential-energy profiles** (the section's 2023 seed entry).

Sources: [README.md](/README.md#L4986-L4988), [README.md](/README.md#L5006-L5008), [README.md](/README.md#L4950-L4952), [README.md](/README.md#L5014-L5016), [README.md](/README.md#L4946-L4948), [README.md](/README.md#L4958-L4960), [README.md](/README.md#L4982-L4984), [README.md](/README.md#L5066-L5068)

### Cluster 6 — Scale, Distillation, and Agentic Simulation

The engineering-forward cluster: **chemtrain-deploy** scales ML-potential MD to **million-atom systems** with a parallel JAX-based framework (JCTC 2025); **ARK** performs angular relational **knowledge distillation** of MLIPs for scalable catalyst exploration; **PolymorphGen** navigates polymorph generation and *distilled-potential* development via entropy-symmetry landscapes for metal plasticity; scalable **Bayesian optimization** parameterizes high-dimensional coarse-grained models; and **DREAMS** wraps DFT-based research in an **agentic** engine for autonomous materials simulation.

Sources: [README.md](/README.md#L5018-L5020), [README.md](/README.md#L4970-L4972), [README.md](/README.md#L4974-L4976), [README.md](/README.md#L5022-L5024), [README.md](/README.md#L5010-L5012)

## Open-Source Artifact Matrix

For developers who act rather than read, the following table consolidates every entry in this section that ships a code repository, sorted by architectural role:

| Artifact | Repository | Role | Entry |
|----------|-----------|------|-------|
| mace-mp | `acesuit/mace-mp` | Universal foundation model (MACE-MP-0) | [README.md](/README.md#L5002-L5004) |
| matgl | `materialyzeai/matgl` | Charge-aware linear-scaling foundation potential | [README.md](/README.md#L4910-L4912) |
| grace-tensorpotential | `ICAMS/grace-tensorpotential` | Graph atomic cluster expansion MLIP | [README.md](/README.md#L4930-L4932) |
| grace-runtime | `ICAMS/grace-runtime` | Extrapolation-graded inference runtime | [README.md](/README.md#L4926-L4928) |
| GPUMD | `brucefan1983/GPUMD` | 16-element metal/alloy potential engine | [README.md](/README.md#L5046-L5048) |
| simpoly | `microsoft/simpoly` | First-principles polymer MLFF | [README.md](/README.md#L4914-L4916) |
| PolyConf | `FanmengWang/PolyConf` | Hierarchical generative polymer conformers | [README.md](/README.md#L5026-L5028) |
| OTF-MLFF-Tg | `Ramprasad-Group/OTF-MLFF-Tg` | On-the-fly MLFF for glass transition | [README.md](/README.md#L4938-L4940) |
| AutoBADDIE | `learningmatter-mit/AutoBADDIE` | Classical potentials for Li polymer electrolytes | [README.md](/README.md#L5042-L5044) |
| bamboo | `bytedance/bamboo` | Liquid electrolyte MLFF framework | [README.md](/README.md#L5030-L5032) |
| ml-peg (uMOF) | `ddmms/ml-peg` | MOF database + benchmark + MLIPs | [README.md](/README.md#L4934-L4936) |
| MOF_MLP_2024 | `asharma-ms/MOF_MLP_2024` | Temperature-driven active learning for MOFs | [README.md](/README.md#L5050-L5052) |
| MolCryst | `adamlaho/MolCryst` | Molecular-crystal MLIP database | [README.md](/README.md#L4994-L4996) |
| ARK | `hyukjunlim/ARK` | Knowledge distillation for catalyst exploration | [README.md](/README.md#L4970-L4972) |
| PolymorphGen | `LZYUCL/PolymorphGen` | Entropy-symmetry polymorph generation | [README.md](/README.md#L4974-L4976) |
| chemtrain | `tummfm/chemtrain` | Million-atom scalable ML-potential MD | [README.md](/README.md#L5018-L5020) |
| HamGNN | `QuantumLab-ZY/HamGNN` | E(3)-equivariant neural Hamiltonians for solids | [README.md](/README.md#L5038-L5040) |
| material_agent (DREAMS) | `BattModels/material_agent` | Agentic DFT materials simulation | [README.md](/README.md#L5010-L5012) |
| MD-GNN | `nodematerial/MD-GNN` | GCN energy-profile prediction | [README.md](/README.md#L5066-L5068) |

Additional archived artifacts include Zenodo-hosted datasets for MACE catalysis fine-tuning, nanoconfined adsorption, mechanical-property evaluation, ammonia synthesis, proton transport, and defect screening, plus a DOI-archived high-temperature MOF benchmark code release.

Sources: [README.md](/README.md#L4942-L4944), [README.md](/README.md#L4982-L4988), [README.md](/README.md#L5034-L5036), [README.md](/README.md#L5058-L5060), [README.md](/README.md#L4990-L4992)

## Methodological Through-Lines

Three engineering patterns recur across clusters and are worth internalizing before deep-diving into individual papers:

| Pattern | Mechanism | Exemplars in section |
|---------|-----------|---------------------|
| **Foundation → fine-tune** | Start from a universal MLIP, specialize to a chemical domain with targeted data | MACE catalysis fine-tuning; Li electrode potentials; bamboo electrolytes; AutoBADDIE |
| **Active / on-the-fly learning** | Train during simulation, querying the reference method only where uncertainty is high | MOF temperature-driven active learning; OTF-MLFF-Tg on-the-fly force fields |
| **Distill to scale** | Compress expensive potentials into cheap students to reach larger length/time scales | ARK relational distillation; PolymorphGen distilled potentials; chemtrain-deploy parallel scaling |
| **Generative ensemble prior** | Sample conformational ensembles directly instead of simulating every member | PolyConf hierarchical generation; architected graphene generative design |
| **Agent-in-the-loop** | Delegate workflow orchestration (setup → run → analyze) to LLM-style agents | DREAMS materials agent; ElectrolyteMD-Bench agent evaluation |

> [!TIP]
> The section's dependency structure matters for onboarding order: read the foundation-potential entries first (mace-mp, GRACE, MatGL), because nearly every 2026 adaptation entry presupposes fluency with the fine-tuning APIs and training-data conventions those papers established.

Sources: [README.md](/README.md#L4942-L4944), [README.md](/README.md#L5050-L5052), [README.md](/README.md#L4974-L4976), [README.md](/README.md#L5010-L5012)

## Boundary Discipline: What Does *Not* Belong Here

Advanced readers navigating the catalog should be aware of deliberate overlaps with adjacent pages — this section is scoped to **materials *applications***, and the following topics are curated elsewhere:

- **General MLIP architectures and training theory** → [Neural Network Potentials](12-neural-network-potentials). Entries like the MACE foundation model appear here only in their *materials-application* capacity.
- **Reactive chemistry and nonadiabatic dynamics theory** → [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields); HamGNN's E(3)-equivariant neural Hamiltonians for solids appear here because their *target* is solid-state materials.
- **Ab initio and electronic-structure ML methods** → [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio); SALTED's electron-density prediction is included here for its materials focus.
- **General agentic/LLM-driven MD workflows** → [LLM & Agent-Driven Molecular Dynamics](22-llm-and-agent-driven-molecular-dynamics); DREAMS and ElectrolyteMD-Bench are the materials-science instances of that pattern.
- **Coarse-grained methodology** → [Coarse-Grained MD Resources](11-coarse-grained-md-resources); only the Bayesian CG *parameterization-for-materials* entry crosses the boundary.
- **Diffusion/score-based generative machinery** → [Diffusion & Score-Based Models](19-diffusion-and-score-based-models); PolyConf is catalogued here as a *polymer ensemble* result, not as a generative-backbone study.

Sources: [README.md](/README.md#L5038-L5040), [README.md](/README.md#L4958-L4960), [README.md](/README.md#L5022-L5024)

## Suggested Reading Path

As the final page of the catalog, this section works best as a **synthesis destination** rather than an entry point. A recommended traversal for advanced developers: first build potential-theory grounding in [Neural Network Potentials](12-neural-network-potentials), then study orchestration infrastructure in [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks), examine generative-backbone mechanics in [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [GNN & Transformer Backbones](18-gnn-and-transformer-backbones), and only then return here to see every technique instantiated against polymers, frameworks, crystals, and electrochemical systems. If the agentic pattern in DREAMS and ElectrolyteMD-Bench resonates, continue the thread in [LLM & Agent-Driven Molecular Dynamics](22-llm-and-agent-driven-molecular-dynamics); if the coarse-grained parameterization entry caught your attention, its methodological home is [Coarse-Grained MD Resources](11-coarse-grained-md-resources). For the survey-level context that frames all of these domains, [Reviews & Survey Literature](4-reviews-and-survey-literature) and [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) provide the connective tissue.
