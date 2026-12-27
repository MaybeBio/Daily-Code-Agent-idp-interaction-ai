

This page documents the **Energy-based, Bayesian-based, and Active Learning-based** sections of the `awesome-AI4MolConformation-MD` curated list — a single-page bibliography of roughly 5,000 lines covering molecular conformation and dynamics with generative AI and deep learning. Within the *Generative Conformation Modeling* track, this page consolidates three README sections totaling **seven curated entries** that share one theme: rather than sampling directly from a learned generator, these methods structure the conformational sampling problem around **energy landscapes, probabilistic inference, or closed-loop data acquisition**.

![AlphaFold reveals the structure of the protein universe](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L3-L4), [README.md](README.md#L7), [figure/README](figure/README#L1-L2), [LICENSE](LICENSE#L1-L4)

## Scope and Position in the Catalog

This page (catalog ID `21-energy-based-bayesian-and-active-learning`) is a **fusion of three raw README anchors**: `#energy-based`, `#bayesian-based`, and `#active-learning-based`, which sit consecutively between the Score-based and GNN-based sections of the README's *Deep Learning-molecular conformations* part. For code archaeology purposes, the mapping below is the exact evidence trail from catalog page back to source lines.

| Catalog concern | README anchor | Source lines | Entries |
|---|---|---|---|
| Energy-based models | `### Energy-based` | L3538–L3552 | 2 |
| Bayesian methods | `### Bayesian-based` | L3564–L3588 | 4 |
| Active learning | `### Active Learning-based` | L3594–L3601 | 1 |

The positioning matters: in the README, **Energy-based** directly follows **Score-based**, and both follow Diffusion. This is not arbitrary curation — an energy-based model defines p(x) ∝ exp(−E(x)), so the score function (∇ log p) is exactly the negative gradient of the learned energy. Diffusion and score models learn that gradient field; EBMs learn the potential itself. Understanding this duality is the prerequisite for reading this page's place in the track.

```mermaid
graph LR
    subgraph TRACK["Catalog: Generative Conformation Modeling"]
        P18["18 · GNN & Transformer"] --> P19["19 · Diffusion & Score"] --> P20["20 · Flow & Flow Matching"] --> P21["21 · Energy, Bayesian & AL"] --> P22["22 · LLM & Agent MD"]
    end
    P21 -.->|fuses| S1["README Energy-based · L3538"]
    P21 -.->|fuses| S2["README Bayesian-based · L3564"]
    P21 -.->|fuses| S3["README Active Learning · L3594"]
```

Sources: [README.md](README.md#L26-L27), [README.md](README.md#L3413-L3512), [README.md](README.md#L3538-L3601), [README.md](README.md#L3608)

## Conceptual Map: Three Views of One Problem

All three paradigms target the same objective — producing **conformational ensembles** that exploration-heavy MD would otherwise take prohibitive compute to reach — but they differ in *where the inductive bias lives*. Energy-based methods put physics-like structure in a scalar potential; Bayesian methods put it in probability distributions and uncertainty; active learning puts it in the **data acquisition policy**. The diagram below makes the information flow explicit; the dotted edges show the two cross-paradigm bridges you should keep in mind.

```mermaid
graph TB
    GOAL["Conformational ensemble generation"]
    subgraph EB["Energy-based"]
        E1["Learn energy function E on structures"] --> E2["Sample low-energy conformers"]
    end
    subgraph BAY["Bayesian-based"]
        B1["Encode priors over structures / dynamics"] --> B2["Infer posteriors with uncertainty"]
    end
    subgraph AL["Active Learning"]
        A1["Train on initial ensemble"] --> A2["Select most informative simulations"] --> A3["Retrain on augmented data"]
    end
    E2 --> GOAL
    B2 --> GOAL
    A3 --> GOAL
    A3 -.->|"closed loop"| A1
    E1 -.->|"gradient of E = score field"| SCORE["Score-based → page 19"]
```

| Axis | Energy-Based | Bayesian-Based | Active Learning |
|---|---|---|---|
| What is learned | Scalar energy over 3D conformations | Priors/posteriors over states, trajectories, or bias potentials | Which simulation to run next |
| Primary output | Ensemble via sampling the potential | Uncertainty-annotated dynamics or ensembles | Progressively refined ensemble |
| Distinct strength | Direct physical grounding of likelihoods | Principled uncertainty and error control | Data efficiency against expensive MD |
| Representative code | `facebookresearch/protein-ebm` | `bandyt-group/bandyt`, `MiaoLab20/DBMD` | `ShuklaGroup/MaxEntVAMPNet` |

Sources: [README.md](README.md#L3538-L3601)

## Energy-Based Models

The section is compact but contains a **five-year lineage from the same research group**: both entries carry the identical author block (Du, Meier, Ma, Fergus, Rives). The 2020 ICLR paper is the foundational work learning energy-based models over atomic-resolution protein conformations, and the 2025 ICML paper revisits the problem as *alignment* — steering ensemble generation with physical feedback. For an advanced reader, this pair is best consumed in chronological order: the 2020 paper establishes the EBM formulation for protein structure, the 2025 paper layers a feedback/alignment mechanism on top of ensemble generation.

| Year | Entry | Venue / preprint | Code artifact | README ref |
|---|---|---|---|---|
| 2020 | Energy-based models for atomic-resolution protein conformations (Du et al.) | ICLR 2020 | `github.com/facebookresearch/protein-ebm` | L3549–L3551 |
| 2025 | Aligning Protein Conformation Ensemble Generation with Physical Feedback (Du et al.) | ICML 2025 + arXiv:2505.24203 | `github.com/lujiarui/eba` | L3545–L3547 |

> [!TIP]
> When auditing the 2025 entry, note the linked repository slug is `lujiarui/eba` — the same GitHub handle that owns `lujiarui/Str2Str`, the score-based conformation sampler listed in the adjacent Score-based section (README L3523–L3525). Cross-referencing repo owners across sections is a fast way to map which research clusters span multiple generative paradigms in this list.

Sources: [README.md](README.md#L3545-L3551), [README.md](README.md#L3523-L3529)

## Bayesian-Based Methods

The Bayesian section is the most methodologically heterogeneous of the three, spanning **four distinct roles** that probability plays in biomolecular modeling: (1) *BaNDyT* applies Bayesian network modeling to molecular dynamics trajectories — an analysis-layer method; (2) the Lehmann et al. 2024 paper uses Bayesian modeling to enable **population-level** protein dynamics; (3) *DBMD* uses a probabilistic Bayesian deep neural network to generate Gaussian boost potentials, i.e., a Bayesian method acting as an **enhanced-sampling accelerator**; and (4) *DeepUrfold* applies deep generative models to uncover distant relationships across a continuous protein fold space. Note the split between trajectory-analysis applications (BaNDyT) and sampling/acceleration applications (DBMD) — the same umbrella term covers different integration points in the simulation pipeline.

| Year | Entry | Venue | Code artifact | README ref |
|---|---|---|---|---|
| 2025 | BaNDyT: Bayesian Network Modeling of Molecular Dynamics Trajectories (Mukhaleva et al.) | J. Chem. Inf. Model. | `github.com/bandyt-group/bandyt` | L3573–L3575 |
| 2024 | Enabling Population Protein Dynamics Through Bayesian Modeling (Lehmann et al.) | Bioinformatics | none linked | L3577–L3579 |
| 2023 | Deep Boosted Molecular Dynamics (DBMD): Gaussian boost potentials via probabilistic Bayesian deep neural network (Do & Miao) | bioRxiv | `github.com/MiaoLab20/DBMD` | L3581–L3583 |
| 2023 | Deep Generative Models of Protein Structure Uncover Distant Relationships Across a Continuous Fold Space (Draizen et al.) | bioRxiv | `github.com/bouralab/DeepUrfold` | L3585–L3587 |

The DBMD entry connects this page to the broader **enhanced sampling** literature: if you need the algorithmic context for boost-potential methods, the survey *"Enhanced Sampling in the Age of Machine Learning: Algorithms and Applications"* is cataloged in the Reviews page. Likewise, Tiwary-lab-adjacent probabilistic framework comparisons (*A comparison of probabilistic generative frameworks for molecular simulations*, 2025) provide the conceptual scaffolding for the whole Bayesian-vs-generative question.

Sources: [README.md](README.md#L3564-L3588), [README.md](README.md#L99-L101), [README.md](README.md#L139-L141)

## Active Learning

The Active Learning-based section contains exactly **one entry**, but it is a methodologically complete specimen of the paradigm: *Active Learning of the Conformational Ensemble of Proteins Using Maximum Entropy VAMPNets* (Kleiman & Shukla, J. Chem. Theory Comput. 2023, with `ShuklaGroup/MaxEntVAMPNet` on GitHub). The method combines a variational approach for Markov processes (VAMPnets — learned dynamical models over conformations) with a **maximum-entropy objective** and an active-learning loop: the model identifies where the ensemble is least informative, requests new simulations, and retrains. For developers, the practical takeaway is that this page's AL entry is a *closed-loop* method — unlike the one-shot generators elsewhere in this track, its cost profile is a sequence of MD runs interleaved with training, which changes how you benchmark it.

> [!TIP]
> Do not confuse this active-learning entry with reinforcement-learning sampling in this list — *Enhancing Biomolecular Sampling with Reinforcement Learning: A Tree Search MD Simulation Method* (TSMD, 2019) lives in the AI4MD Engines-Frameworks section (README L1165–L1167) and is documented under [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks). RL selects actions inside a search tree; active learning selects which *training data* to collect.

Sources: [README.md](README.md#L3594-L3601), [README.md](README.md#L1165-L1167)

## Cross-Cutting Curation Observations

Three verifiable patterns characterize this page's slice of the list. First, **coverage asymmetry**: the neighboring Diffusion-based section alone lists over twenty entries (README L3413–L3502), while Active Learning-based lists one — these three paradigms are the least-populated corners of the generative track, likely reflecting that they are newer or more specialized integration patterns rather than standalone generative backbones. Second, **code availability is high**: six of the seven entries link a repository (only Lehmann et al. 2024 lacks one), so this page is unusually executable end-to-end for its size. Third, **temporal spread is 2020–2025** with venues split between ML conferences (ICLR, ICML) and domain journals (JCIM, JCTC, Bioinformatics) — mirroring the field's dual audience.

| Observation | Evidence |
|---|---|
| Temporal range | 2020 (protein-ebm) → 2025 (eba, BaNDyT) |
| Code-linked entries | 6 / 7 |
| Venue mix | ICLR, ICML, JCIM, JCTC, Bioinformatics, bioRxiv |
| Entries target proteins | 7 / 7 |

Sources: [README.md](README.md#L3413-L3502), [README.md](README.md#L3538-L3601)

## Where to Go Next

Reading progression from this page follows the catalog's own logic. Upstream conceptually: [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) supplies the architectures these methods build on, and [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) plus [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models) cover the density-estimation paradigms that score–energy duality connects to this page. Downstream: [LLM & Agent-Driven Molecular Dynamics](22-llm-and-agent-driven-molecular-dynamics) continues the track. For application context — since every entry here targets proteins — [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics) is the natural domain page, and [Reviews & Survey Literature](4-reviews-and-survey-literature) holds the probabilistic-framework surveys cited above.
