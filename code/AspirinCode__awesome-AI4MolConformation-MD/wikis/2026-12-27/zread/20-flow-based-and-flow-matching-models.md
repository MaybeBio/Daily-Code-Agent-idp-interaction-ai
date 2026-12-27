
This page documents the repository's two flow-family sections — `### Flow-based` and `### Flow Matching-based` — which together catalog 13 generative models for molecular conformational ensembles, MD trajectories, transition paths, and machine-learned force fields. Unlike the energy-model families covered elsewhere in the catalog, this family learns an explicit transport between a simple base distribution and the distribution of physically valid structures, making it the entry point for **invertible flow** and **flow matching (FM)** methodology in AI-driven molecular dynamics. All entries are curated paper-and-artifact links; the analysis below is restricted to what the entries verifiably state in their titles, venues, and linked repositories.

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L3-L7), [README.md](README.md#L13-L27)

## Position in the Generative Modeling Landscape
Within the catalog's *Generative Conformation Modeling* cluster, this page sits between [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning), with [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling), [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models), and [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) as upstream siblings. The repository organizes its generative families as flat `###` subsections under the `## Deep Learning-molecular conformations` umbrella, and the menu maps both flow sections as distinct categories — `Flow-based` and `Flow Matching-based` — rather than merging them. That separation is deliberate: the two tracks differ in training objective and inference procedure, which is why the comparison tables later in this page treat them as distinct deployment patterns rather than synonyms.

The taxonomy is not perfectly disjoint, and that is informative. The entry **AlphaFold Meets Flow Matching for Generating Protein Ensembles** (AlphaFlow) is cross-listed in both the [AlphaFold-Based](16-alphafold-based-conformation-sampling) section and this page's `Flow-based` section, signaling that AlphaFold-frame backbones and flow-based sampling objectives are orthogonal axes the curators track independently. When reading this page alongside its neighbors, treat the flow family as a **sampling-mechanism category**, not a backbone category.

```mermaid
graph LR
    subgraph GCM["Generative Conformation Modeling cluster"]
        AF["AlphaFold-Based<br/>Conformation Sampling"] --> VG["VAE, GAN &<br/>Autoregressive Models"]
        VG --> GT["GNN & Transformer<br/>Backbones"]
        GT --> DS["Diffusion & Score-<br/>Based Models"]
        DS --> FL["Flow-Based & Flow<br/>Matching Models"]
        FL --> EB["Energy-Based, Bayesian<br/>& Active Learning"]
    end
    FL --> T1["### Flow-based<br/>9 entries · L3322–L3369"]
    FL --> T2["### Flow Matching-based<br/>4 entries · L3377–L3399"]
```

Sources: [README.md](README.md#L2851-L2885), [README.md](README.md#L3102-L3104), [README.md](README.md#L3365-L3367)

## Two Tracks Inside the Flow Family
The 13 entries decompose cleanly along three capability dimensions: **sampling objective** (static ensembles vs. trajectories/transition paths vs. force fields), **structural representation** (SE(3) residue frames, all-atom, coarse-grained, RNA–protein complexes), and **conditioning signal** (sequence/evolution, reference structure, energy preference). The `Flow-based` track spans 2024–2026 and is anchored by the Jing–Berger–Jaakkola lineage (AlphaFlow, MDGen), while the `Flow Matching-based` track is a recent 2025–2026 cluster focused on **conditional flow matching** with fast, conditioned ensemble generation.

> [!TIP]
> A naming boundary worth internalizing before you cite: several `Flow-based` entries are themselves flow-matching models by title — P2DFlow ("SE(3) Flow Matching"), Frame-to-Frame ("SE(3) Guided Flow Matching"), and AlphaFlow ("AlphaFold Meets Flow Matching") — while UniFlow is the only entry explicitly titled as a *normalizing* flow. The section boundary tracks the historical lineage of ensemble generation, whereas the `Flow Matching-based` section isolates the conditional-FM frontier. Verify which mechanism a given entry uses by its title before classifying it in your own work.

```mermaid
flowchart TD
    ROOT["Flow-family generative models<br/>for molecular conformation & dynamics"]
    ROOT --> OBJ["Sampling objective"]
    ROOT --> REP["Structural representation"]
    ROOT --> COND["Conditioning signal"]

    OBJ --> E1["Static ensemble generation<br/>AlphaFlow · P2DFlow · trFlow ·<br/>TopoFlow · Generative Flow Models · EPO"]
    OBJ --> E2["Trajectory & transition-path modeling<br/>MDGen · Langevin Flow Maps ·<br/>Drug–protein dissociation"]
    OBJ --> E3["Coarse-grained dynamics<br/>Operator Forces · Frame-to-Frame SE(3) FM"]
    OBJ --> E4["Force-field unification<br/>UniFlow"]

    REP --> R1["SE(3) residue frames"]
    REP --> R2["All-atom"]
    REP --> R3["Coarse-grained"]
    REP --> R4["RNA–protein complexes"]

    COND --> C1["Sequence / evolutionary signal"]
    COND --> C2["Reference structure"]
    COND --> C3["Energy preference"]
```

Sources: [README.md](README.md#L3322-L3369), [README.md](README.md#L3377-L3399)

## The Flow-Based Track: From AlphaFold Frames to Force Fields
The `### Flow-based` section contains nine entries spanning three years. For advanced developers, the practical reading order is the **AlphaFlow → MDGen → P2DFlow/Frame-to-Frame** lineage: AlphaFlow establishes flow matching over AlphaFold2 conformational frames, MDGen extends the same group's approach to generating full MD trajectories (trained on simulation data from PDB and MD analyses), and the 2024 SE(3) works push the objective toward ensemble generation and coarse-grained frame dynamics. The remaining entries extend the family into transition path sampling, normalizing-flow force-field unification, and dataset-backed dissociation modeling.

| Work | Year · Venue | Target | Artifact |
| --- | --- | --- | --- |
| AlphaFlow | 2024 · arXiv:2402.04845 | Protein ensembles via flow matching on AlphaFold frames | [Code](https://github.com/bjing2016/alphaflow) |
| MDGen (Generative Modeling of MD Trajectories) | 2024 · ICML Workshop | MD trajectory generation | [Code](https://github.com/bjing2016/mdgen) |
| P2DFlow | 2024 · arXiv:2411.17196 | SE(3) flow-matching protein ensemble generator | [Code](https://github.com/BLEACH366/P2DFlow) |
| Frame-to-Frame CG MD | 2024 · arXiv:2405.00751 | SE(3)-guided flow matching for coarse-grained dynamics | Paper only |
| Operator Forces for CG MD | 2025 · arXiv:2506.19628 | Operator forces for coarse-grained MD | [Data](https://github.com/noegroup/OperatorForces4CG) |
| Drug–Protein Dissociation Dynamics | 2025 · arXiv:2504.18367 | Enhanced sampling + generative model for dissociation | [Data](https://huggingface.co/SZBL-IDEA) |
| Generative Flow Models for Ensembles | 2026 · NeurIPS | High-accuracy protein structural ensembles | Paper only |
| Langevin Flow Maps | 2026 · arXiv:2610.05998 | Efficient MD and transition path sampling | [Code](https://github.com/sammccallum/lfm) |
| UniFlow | 2026 · bioRxiv | Scalable normalizing flow unifying ensembles + ML force fields | [Code](https://github.com/Harrydirk41/UniFlow) |

Two entries in this track are **data-first** rather than code-first, which matters if you are building training corpora: the Noé-group *Operator Forces* release publishes a coarse-grained dataset without a linked model repo, and the dissociation-dynamics entry publishes a public dataset via HuggingFace (org `SZBL-IDEA`) alongside its generative model paper. UniFlow is the section's only explicitly normalizing-flow architecture, and its title states the unification thesis directly — one scalable flow serving both conformational ensemble generation and machine-learned force fields — making it the reference point if you need exact-likelihood training on molecular coordinates rather than velocity-field regression.

Sources: [README.md](README.md#L3322-L3369), [README.md](README.md#L3345-L3351), [README.md](README.md#L3341-L3343)

## The Flow Matching-Based Track: Conditional Generation Frontier
The `### Flow Matching-based` section is the compact 2025–2026 cluster where the conditional-FM pattern is applied with explicit, named conditioning signals. Three of the four entries ship code; all four target **ensemble generation** as the sampling objective, making this the most homogeneous section in the flow family from a deployment standpoint.

| Work | Year · Venue | Conditioning / scope | Artifact |
| --- | --- | --- | --- |
| trFlow | 2026 · bioRxiv | Ultrafast **all-atom** conditional flow matching | [Code](https://github.com/YangLab-SDU/trFlow) |
| TopoFlow | 2026 · bioRxiv | **Evolutionarily conditioned** ensemble generation | [Code](https://github.com/iobio-zjut/Topoflow) |
| RPDynaFlow | 2026 · bioRxiv | Atomic conditional FM for **RNA–protein** ensembles | [Code](https://github.com/YuntaoOvO/RPDynaFlow) |
| EPO | 2025 · arXiv:2511.10165 | **Energy preference optimization** for diverse, realistic ensembles | Paper only |

The conditioning axes here are complementary rather than redundant. trFlow pushes the representation ceiling (all-atom) and the speed ceiling (title claims "ultrafast"); TopoFlow conditions on evolutionary information; RPDynaFlow extends the pattern across molecular types to RNA–protein complexes — an entry that also connects directly to [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics). EPO is the structural outlier: it is titled as an optimization method (energy preference) rather than a flow-matching architecture, so treat it as a post-hoc refinement pattern applied to ensemble generators.

Sources: [README.md](README.md#L3377-L3399)

## Mechanism Comparison: Normalizing Flow vs Flow Matching
For implementation decisions, the two tracks differ at the level of the training objective and the inference procedure. A **normalizing flow** requires an invertible transformation whose Jacobian determinant is computable, so training minimizes an exact negative log-likelihood via change of variables — the constraint is architectural (bijection), but likelihood access is exact. **Flow matching** instead regresses a velocity field along a probability path interpolating noise and data; training is "simulation-free" (no per-step ODE solving during training), architectures are unconstrained by invertibility, and inference integrates the learned ODE from noise to structure. Every entry on this page that names SE(3) frames (AlphaFlow, P2DFlow, Frame-to-Frame) demonstrates the practical payoff of FM's architectural freedom: velocity fields compose naturally with equivariant frame parameterizations.

```mermaid
flowchart LR
    subgraph NF["Normalizing flow track"]
        direction LR
        z1["z ~ p_base"] -- "invertible transform<br/>x = g(z)" --> x1["conformation x"]
        x1 -- "change of variables<br/>+ log-det Jacobian" --> nll["exact NLL training loss"]
    end
    subgraph FM["Flow matching track"]
        direction LR
        z2["noise x_0"] -- "probability path p_t<br/>noise → data" --> x2["conformation x_1"]
        reg["regress velocity field<br/>v(x_t, t) · simulation-free"] --> ode["integrate ODE<br/>at inference"] --> x2
    end
```

| Dimension | Normalizing flow (`UniFlow`) | Flow matching (`AlphaFlow`, `P2DFlow`, `trFlow`) |
| --- | --- | --- |
| Training signal | Exact change-of-variables likelihood | Velocity-field regression on probability path |
| Architecture constraint | Invertible bijection required | Unconstrained (SE(3) frames compose freely) |
| Likelihood access | Exact log-probability | Not the operating point in curated entries |
| Inference | Single forward pass | ODE integration (step count ↔ fidelity trade-off) |
| Repository positioning | 1 entry, unification thesis | Majority of both tracks |

For **pros/cons against sibling families**: relative to [Diffusion & Score-Based Models](19-diffusion-and-score-based-models), flow matching offers simulation-free training with an ODE (not SDE) sampler — typically fewer integration steps and deterministic paths at the cost of a single learned field rather than a score at every noise level. Relative to [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models), the flow family avoids posterior-matching heuristics (VAE) and training instability (GAN), trading this for more structured generative machinery. These are method-level properties of the model classes themselves; the curated entries above are the empirical evidence points where each trade-off has been tested on molecular data.

Sources: [README.md](README.md#L3341-L3367), [README.md](README.md#L3385-L3399)

## Engineering Entry Points: Code and Data Artifacts
Nine of the thirteen entries ship linked artifacts, split between seven code repositories and two data releases. For developers, the highest-leverage starting points are the MIT-licensed-lineage **AlphaFlow** and **MDGen** repositories (same research group, same codebase family — flow matching over AlphaFold frames, then over MD trajectories), because they are the most forked pattern in the section and P2DFlow inherits the SE(3)-FM design from that lineage. The **Noé-group Operator Forces** dataset and the **HuggingFace `SZBL-IDEA`** dissociation dataset are the only training-data assets in the family, useful for benchmarking coarse-grained force learning and ligand-dissociation sampling respectively.

| Artifact | Type | Entry | What you get |
| --- | --- | --- | --- |
| `bjing2016/alphaflow` | Code | AlphaFlow | FM on AlphaFold2 frames for ensembles |
| `bjing2016/mdgen` | Code | MDGen | Trajectory-conditioned generative modeling |
| `BLEACH366/P2DFlow` | Code | P2DFlow | SE(3) FM ensemble generator |
| `sammccallum/lfm` | Code | Langevin Flow Maps | MD + transition path sampling |
| `Harrydirk41/UniFlow` | Code | UniFlow | Normalizing flow + ML force field |
| `YangLab-SDU/trFlow` | Code | trFlow | All-atom conditional FM |
| `iobio-zjut/Topoflow` | Code | TopoFlow | Evolutionarily conditioned FM |
| `YuntaoOvO/RPDynaFlow` | Code | RPDynaFlow | RNA–protein atomic conditional FM |
| `noegroup/OperatorForces4CG` | Data | Operator Forces | Coarse-grained training dataset |
| `huggingface.co/SZBL-IDEA` | Data | Dissociation Dynamics | Drug–protein dissociation dataset |

Sources: [README.md](README.md#L3322-L3369), [README.md](README.md#L3377-L3399)

## Where to Go Next
Continue the deep dive along two axes. Down the **mechanism axis**, [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) is the natural next page — it contains the largest generative cluster in the repository (including SE(3)-parameterized diffusion and peptide-focused works) and completes the probability-path model family. Up the **integration axis**, [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) documents the AlphaFold-side of the dual-listed AlphaFlow entry, and [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) covers the neural architectures that typically serve as the velocity-field backbone inside these flow models.

For **application grounding**, route through the molecule-type pages: [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) for the protein ensemble applications of AlphaFlow/TopoFlow, [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics) for RPDynaFlow's cross-molecular setting, and [Coarse-Grained MD Resources](11-coarse-grained-md-resources) for the Operator Forces and Frame-to-Frame coarse-grained lineages. Finally, [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning) is the methodological complement for the energy-preference refinement pattern that EPO demonstrates.
