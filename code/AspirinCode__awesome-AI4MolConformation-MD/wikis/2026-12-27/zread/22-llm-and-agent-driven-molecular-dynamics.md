

This page documents the final and most recent method family in the *Generative Conformation Modeling* unit of the `awesome-AI4MolConformation-MD` catalog. It covers two adjacent sections of the curated list — **LLM-MD** (6 entries) and **Agent-based-MD** (5 entries) — which together catalog 10 unique works exploring how large language models either *act as* molecular dynamics models themselves, or *orchestrate* the execution of conventional MD pipelines as autonomous agents. The repository explicitly tracks this space as a live frontier: the top-level README is marked "**Updating ...**", and this is the only method family where every entry dates from 2024 onward.

Sources: [README.md](README.md#L3-L10), [README.md](README.md#L27), [README.md](README.md#L3650-L3679), [README.md](README.md#L3685-L3711)

## Where This Page Sits in the Taxonomy

The README's method menu places `LLM-MD` and `Agent-based-MD` as the terminal columns of the generative-methods grid, immediately following GNN-based, Active Learning-based, Bayesian-based, Energy-based, Score-based, Diffusion-based, Flow Matching-based, Flow-based, GAN-based, VAE-based, Transformer-based, LSTM-based, Autoregressive-based, and AlphaFold-based families. The section boundary is deliberately porous rather than strictly partitioned: **MDAgent2** is cataloged under *both* headers — in LLM-MD as "Large Language Model for Code Generation and Knowledge Q&A in Molecular Dynamics" and again in Agent-based-MD — demonstrating that a single system can legitimately occupy both the "LLM as domain model" and "LLM as orchestrator" roles. A second cross-listing confirms the pattern at the catalog level: "Search, Edit, and Fold: LLM-Guided MSA Optimization" appears here and again under *Protein conformational dynamics* in the application-domain section that follows.

<details>
<summary>Architecture overview — the two capability archetypes</summary>

```mermaid
flowchart TB
    subgraph GEN["Generative Conformation Modeling family (pages 16–21)"]
        AF["AlphaFold-based"]
        DIFF["Diffusion / Score-based"]
        SEQ["Autoregressive / Transformer / GNN"]
    end

    subgraph LLMMD["LLM-MD — the model IS the simulator"]
        SL["Structure Language Models"]
        SM["SeaMoon"]
        ML["MD-LLM-1"]
        SEF["Search, Edit & Fold (MSA optimization)"]
    end

    subgraph AGMD["Agent-based-MD — the agent RUNS the simulator"]
        MA["MD-Agent (toolset)"]
        MA2["MDAgent2 (cross-listed)"]
        DM["DynaMate"]
        MF["MDForge"]
        EAP["El Agente Potente"]
        AR["MDArena (benchmark)"]
    end

    ENG["MD simulation engines / simulators"]

    GEN -->|"family precedes"| LLMMD
    LLMMD ---|"boundary shared via MDAgent2"| AGMD
    AGMD <-->|"plan → code → execute → interpret"| ENG
```

</details>

Sources: [README.md](README.md#L24-L27), [README.md](README.md#L3650-L3679), [README.md](README.md#L3685-L3711), [README.md](README.md#L3705-L3707), [README.md](README.md#L3991-L3993)

## LLM-MD: The Language Model as a Domain Model

The `### LLM-MD` section catalogs works where the language model itself performs dynamics-relevant prediction — either by treating conformational states as sequences in a structure vocabulary, or by using an LLM's reasoning to shape the inputs of downstream structure-prediction systems. The entry set spans four capability classes discernible from the cataloged titles: **sequence-model conformation generation** (Structure Language Models), **motion prediction** (SeaMoon), **direct MD-domain LLMs** (MD-LLM-1), and **LLM-guided input curation** (Search, Edit, and Fold).

| Entry | Year | Capability class | Source | Code |
|---|---|---|---|---|
| Search, Edit, and Fold: LLM-Guided MSA Optimization for Protein Conformation Prediction | 2026 | LLM-guided MSA curation | [arXiv:2612.06780](https://doi.org/10.48550/arXiv.2612.06780) | — |
| MDAgent2: Large Language Model for Code Generation and Knowledge Q&A in Molecular Dynamics | 2026 | MD code generation + domain Q&A | [arXiv:2601.02075](https://doi.org/10.48550/arXiv.2601.02075) | [FredericVAN/PKU_MDAgent2](https://github.com/FredericVAN/PKU_MDAgent2) |
| MD-LLM-1: A Large Language Model for Molecular Dynamics | 2025 | Domain-specific LLM for MD | [arXiv:2508.03709](https://doi.org/10.48550/arXiv.2508.03709) | — |
| Structure Language Models for Protein Conformation Generation | 2024 | Structure-as-sequence generation | [arXiv:2410.18403](https://arxiv.org/abs/2410.18403) | [lujiarui/esmdiff](https://github.com/lujiarui/esmdiff) |
| SeaMoon: Prediction of molecular motions based on language models | 2024 | LM-based motion prediction | [bioRxiv (2024)](https://doi.org/10.1101/2024.09.23.614585) | [PhyloSofS-Team/seamoon](https://github.com/PhyloSofS-Team//seamoon) |
| Molecular simulation with an LLM-agent (MD-Agent) | 2024 | LLM-agent toolset for MD | GitHub release | [ur-whitelab/md-agent](https://github.com/ur-whitelab/md-agent) |

Sources: [README.md](README.md#L3650-L3679)

Three entries define the conceptual center of gravity here. **MD-LLM-1** (Murtada, Brotzakis, Vendruscolo) is the catalog's only entry whose title claims a *general-purpose LLM for molecular dynamics* rather than a task-specific wrapper — notable because its author group (Vendruscolo) is historically associated with ensemble refinement from experiment. **Structure Language Models** (Lu, Chen, Lu, Shi, Guo, Bengio, Tang) extends the sequence-language paradigm into conformational space, with its linked implementation `esmdiff` signaling the family's hybrid identity: the same lead author's earlier score-based work (Str2Str) is cataloged under [Diffusion & Score-Based Models](19-diffusion-and-score-based-models), making this entry a concrete bridge between the LLM and diffusion sub-taxonomies. **Search, Edit, and Fold** occupies the opposite pole — instead of learning dynamics, it deploys the LLM as a *search agent over MSA inputs*, steering conformational diversity of an existing structure-prediction stack; its cross-listing under Protein conformational dynamics reflects that application-first identity.

Sources: [README.md](README.md#L3656-L3658), [README.md](README.md#L3664-L3666), [README.md](README.md#L3668-L3670), [README.md](README.md#L3991-L3993)

Code availability in this section is strong for a preprint-era field: 4 of 6 entries publish implementations, and the two entries without code links (MD-LLM-1, Search-Edit-Fold) are both 2025–2026 preprints, consistent with a field moving faster than release cycles.

Sources: [README.md](README.md#L3656-L3678)

## Agent-based-MD: The Agent as Simulation Orchestrator

The `### Agent-based-MD` section shifts the unit of intelligence from the *model* to the *controller*. Every entry here wraps conventional MD software in an agentic loop that plans workflows, generates simulator code, executes runs, and interprets or repairs results from simulator feedback. The catalog distinguishes three functional roles: **end-to-end autonomous agents** (DynaMate), **pipeline-synthesis agents** (MDForge, El Agente Potente), and **evaluation infrastructure** (MDArena) — the latter being the section's only benchmark, a maturity signal that this sub-field has begun standardizing how agent quality is measured.

| Entry | Year | Agent role | Source | Code |
|---|---|---|---|---|
| El Agente Potente: High-Throughput Agentic Atomistic Simulations | 2026 | High-throughput execution | [arXiv:2609.14840](https://doi.org/10.48550/arXiv.2609.14840) | — |
| MDArena: Evaluating Coding Agents on Realistic Molecular Dynamics Workflows | 2026 | Benchmark / evaluation harness | [arXiv:2608.02642](https://doi.org/10.48550/arXiv.2608.02642) | [weitse-hsu/MDArena](https://github.com/weitse-hsu/MDArena) |
| MDForge: Agentic Molecular Dynamics Pipeline Design under Sparse Simulator Feedback | 2026 | Pipeline synthesis | [arXiv:2606.12916](https://doi.org/10.48550/arXiv.2606.12916) | [Zehong-Wang/MDForge](https://github.com/Zehong-Wang/MDForge) |
| MDAgent2 *(cross-listed from LLM-MD)* | 2026 | Code generation + Q&A | [arXiv:2601.02075](https://doi.org/10.48550/arXiv.2601.02075) | [FredericVAN/PKU_MDAgent2](https://github.com/FredericVAN/PKU_MDAgent2) |
| DynaMate: An Autonomous Agent for Protein-Ligand Molecular Dynamics Simulations | 2025 | Autonomous end-to-end agent | [arXiv:2512.10034](https://doi.org/10.48550/arXiv.2512.10034) | [schwallergroup/DynaMate](https://github.com/schwallergroup/DynaMate) |

Sources: [README.md](README.md#L3685-L3711)

The engineering contracts named in the titles are worth reading closely. **MDForge**'s subtitle — "Pipeline Design under Sparse Simulator Feedback" — explicitly identifies the core control problem of agentic simulation: the agent receives thin, often error-only signals from the simulator and must still converge on a valid pipeline. **DynaMate** (Guilbert, Masschelein, Goumaz, Naida, Schwaller) constrains the agent's scope to a well-bounded chemistry task (protein–ligand MD), which is the most tractable setting for full autonomy; its host group's background in ML for chemistry is consistent with that scoping choice. **El Agente Potente** (Ko et al., incl. Aspuru-Guzik) pushes in the orthogonal direction — *throughput* rather than autonomy depth, parallelizing agentic atomistic simulation across many runs. **MDArena** closes the loop as infrastructure: rather than being an agent, it evaluates coding agents against "realistic" MD workflows, providing the field's first cataloged yardstick for agent-vs-agent comparison.

Sources: [README.md](README.md#L3693-L3711)

> [!TIP]
> When curating or extending this catalog, place multi-role systems by their *primary* interface: a system that both reasons about dynamics and executes simulators (like MDAgent2) belongs in both sections, following the cross-listing precedent already established at lines 3660–3662 and 3705–3707. Preserving that duplication is intentional taxonomy, not an error.

Sources: [README.md](README.md#L3660-L3662), [README.md](README.md#L3705-L3707)

## The Agentic MD Control Loop

Synthesizing the control-flow vocabulary embedded in the cataloged titles ("Autonomous Agent", "Pipeline Design under Sparse Simulator Feedback", "Code Generation and Knowledge Q&A", "LLM-agent based toolset"), a common architecture emerges across the Agent-based-MD entries: an outer LLM-driven loop wrapped around an inner deterministic simulator. The agent decomposes a research intent into a pipeline plan, generates the simulator-driving code, executes it, then reads back trajectories, logs, or errors as its only perceptual channel — which is precisely the "sparse feedback" regime MDForge names.

```mermaid
flowchart LR
    A["Researcher intent"] --> B["Agent planning"]
    B --> C["Code / pipeline generation"]
    C --> D["Simulator execution"]
    D --> E["Trajectory + log analysis"]
    E --> F{"Feedback signal"}
    F -->|"sparse / error-driven repair"| C
    F -->|"converged"| G["Result + knowledge Q&A"]
```

The distribution of cataloged work across this loop is uneven in an informative way. Planning-and-generation (stages B–C) is covered by MD-Agent, MDAgent2, MDForge, and DynaMate; execution throughput (stage D) by El Agente Potente; and evaluation of the whole loop (stage F) exclusively by MDArena. For a developer entering this space, the practical reading is: the *write-side* of the loop is crowded, while the *measure-side* has exactly one cataloged entry — making MDArena the reference point for any new agent's empirical claims.

> [!TIP]
> The single most consequential design constraint in this sub-field is feedback sparsity: MD simulators return trajectories and errors, not reward gradients. Cataloged agent systems differentiate themselves almost entirely by how they compress that sparse signal back into the LLM's decision loop — a lens that explains why MDForge foregrounds it in its title.

Sources: [README.md](README.md#L3676-L3678), [README.md](README.md#L3693-L3711)

## Paradigm Comparison: LLM-MD vs. Agent-based-MD

The two sections answer different questions about where the language model's intelligence should live. The comparison below is derived strictly from the cataloged titles, venues, and artifact types — the two sub-families differ on every architectural axis:

| Dimension | LLM-MD | Agent-based-MD |
|---|---|---|
| Role of the LLM | Domain model / input curator | Orchestrator wrapping external simulators |
| Unit of operation | Conformation or motion *prediction* | Plan → code → execute → interpret *loop* |
| Knowledge source | Trained weights over MD-relevant corpora | Runtime interaction with simulator outputs |
| Feedback channel | Offline (training corpus) | Online, sparse (trajectory + errors) |
| Human's role | Prompt / constraint designer | Task specifier only |
| Representative works | MD-LLM-1, Structure LMs, SeaMoon, Search-Edit-Fold | DynaMate, MDForge, El Agente Potente, MD-Agent |
| Evaluation | Application-specific | Standardized (MDArena benchmark) |
| Time span | 2024–2026 | 2024–2026 |
| Code availability | 4 / 6 entries | 4 / 5 entries |

Both sub-families sit downstream of the classical simulation stack documented in [MD Engines & Frameworks](8-md-engines-and-frameworks) and [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks): agent systems cannot replace the engines they drive, and LLM-MD models compete directly with the learned-dynamics approaches in [Neural Network Potentials](12-neural-network-potentials) and the generative backbones of [GNN & Transformer Backbones](18-gnn-and-transformer-backbones).

Sources: [README.md](README.md#L3650-L3679), [README.md](README.md#L3685-L3711)

## Reading Progression

This page is the closing entry of the *Generative Conformation Modeling* deep-dive unit. For the arc of the field, read it after the model-centric families: [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning) provide the contrast points against which LLM-MD's sequence-language framing is best understood. If your interest is the orchestrator side, first ground yourself in the simulation tooling the agents wrap — [MD Engines & Frameworks](8-md-engines-and-frameworks) and [Trajectory Analysis & Visualization](10-trajectory-analysis-and-visualization) — since agent competence is ultimately measured against those layers, as MDArena's "realistic workflows" framing implies.

From here the catalog transitions from *methods* to *application domains*: the next page, [Small Molecule & Peptide Conformations](23-small-molecule-and-peptide-conformations), begins the molecule-type unit, where cross-listed works like Search-Edit-Fold reappear in their application context under [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics). For survey-level orientation before any deep dive, the foundational reviews are cataloged at [Reviews & Survey Literature](4-reviews-and-survey-literature).
