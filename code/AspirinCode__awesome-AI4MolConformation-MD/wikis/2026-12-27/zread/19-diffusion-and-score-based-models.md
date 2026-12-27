

This page documents the **Diffusion-based** and **Score-based** sections of the curated list — the generative families that sample molecular conformational ensembles through *iterative noise reduction* rather than one-shot decoding. The repository entries span 24 resources (21 diffusion, 3 score-based, years 2023–2026) covering protein conformational transitions, intrinsically disordered proteins (IDPs), peptide and small-molecule conformers, and SE(3)-parameterized backbone architectures.
Sources: [README.md](README.md#L3413-L3537), [README.md](README.md#L26-L27)

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L7)

## Position in the Generative Modeling Taxonomy

Within the catalog's *Generative Conformation Modeling* group, this page occupies the structural midpoint between discrete latent-space families and physically-grounded families. The menu table orders the generative sections as a spectrum: AlphaFold-based → autoregressive/LSTM/Transformer → VAE → GAN → Flow → Flow Matching → **Diffusion** → **Score-Based** → Energy → Bayesian → Active Learning → GNN. Diffusion models sit deliberately downstream of the flow families (they share the continuous-time formalism but replace invertible maps with learned denoising) and upstream of energy-based methods (which they increasingly hybridize with).
Sources: [README.md](README.md#L24-L27), [README.md](README.md#L3377), [README.md](README.md#L3538)

```mermaid
graph TD
    A["Generative Conformation Modeling"] --> B["VAE, GAN & Autoregressive<br/>17-vae-gan-and-autoregressive-models"]
    A --> C["GNN & Transformer Backbones<br/>18-gnn-and-transformer-backbones"]
    A --> D["Diffusion & Score-Based<br/>this page"]
    A --> E["Flow-Based & Flow Matching<br/>20-flow-based-and-flow-matching-models"]
    A --> F["Energy-Based, Bayesian & AL<br/>21-energy-based-bayesian-and-active-learning"]
    D --> D1["Diffusion-based<br/>21 entries · 2023–2026"]
    D --> D2["Score-based<br/>3 entries · 2023–2026"]
    style D fill:#1e88e5,color:#fff
    style D1 fill:#bbdefb,stroke:#1e88e5
    style D2 fill:#bbdefb,stroke:#1e88e5
```

Sources: [README.md](README.md#L25-L27), [README.md](README.md#L3413), [README.md](README.md#L3512)

## Why Denoising Fits Conformational Sampling

The methodological appeal of this family for molecular conformations rests on three properties visible across the curated entries. First, the **score function** ∇ₓ log p(x) is the natural quantity for sampling from a Boltzmann-like conformational distribution, and score-driven Langevin dynamics is mathematically adjacent to the stochastic dynamics molecular simulators already trust. Second, **iterative denoising** turns a hard global generation problem into many small local corrections — the same error-tolerance regime as MD integrators. Third, the denoising loop is an **intervention point**: physical priors (restraints, forces, electron density, repulsive biases) can be injected at every denoising step, which is exactly how entries like distance-restraint-guided diffusion and AF3 repulsive-bias sampling are built.
Sources: [README.md](README.md#L3444-L3454), [README.md](README.md#L3468-L3474), [README.md](README.md#L3527-L3529)

```mermaid
graph LR
    X0["Conformation x₀<br/>PDB / sequence prior"] --> N["Forward noising<br/>q(x_t given x₀)"]
    N --> T["Noised state x_t"]
    T --> U["Score network<br/>estimate ∇ log p"]
    G["Conditioning signals:<br/>restraints · forces · density ·<br/>GNM modes · repulsive bias"] --> U
    U --> S["Langevin / DDPM sampler<br/>iterative denoise"]
    S --> E["Ensemble or<br/>transition path"]
    S -.->|intermediate x_t| U
```

Sources: [README.md](README.md#L3436-L3450), [README.md](README.md#L3468-L3474)

## The Diffusion-based Collection: Inventory

The `### Diffusion-based` section is the second-largest generative section in the repository. Its 21 entries distribute as 8 from 2026, 4 from 2025, 8 from 2024, and 1 from 2023; 17 of 21 link public code. Venues split into 11 preprints (6 arXiv, 5 bioRxiv) and 10 peer-reviewed publications: 2 × Nature, 2 × Nature Machine Intelligence, 1 × Nature Computational Science, 2 × JCIM, 1 × JCTC, 1 × ICML, 1 × PLOS Computational Biology. This skew toward 2026 and preprints marks the section as the current frontier of the list's *Generative Conformation Modeling* group.
Sources: [README.md](README.md#L3413-L3511)

| Cluster | Entries (year) | Venue | Code |
|---|---|---|---|
| **Transitions & guided sampling** | Gen-COMPAS (2026), Mac-Diff (2026), GNMCADS (2026), DynaMode / Spectral Diffusion (2026), boltz_restr (2026), af3_mmm (2025), PTraj-Diff (2025), PDB energy-landscape DL (2024), 4D Diffusion (2024), P-type ATPases (2024) | Nature ×1, Nat Mach Intell ×1, JCIM ×1, JCTC ×1, rest preprints | 8/10 |
| **IDPs & multidomain proteins** | IDPFold2 (2026), zephyr (2026), IDP-Sam (2024) | Nature ×1, PLOS ×1 | 3/3 |
| **Peptides & small molecules** | LoQI (2026), PepFlow (2024), RingER (2023) | Nat Comput Sci ×1, Nat Mach Intell ×1 | 3/3 |
| **Architecture & conditioning innovations** | ConfDiff (2024), Uni-Fold ufconf (2024), LD-FPG (2025), electron-density-guided (2024), autoregressive hybrid (2025) | ICML ×1, JCIM ×1 | 3/5 |

Sources: [README.md](README.md#L3420-L3502)

### Cluster analysis: conformational transitions and guided sampling

The largest cluster targets **state-to-state transition sampling** — the highest-value and hardest target, since a static structure predictor gives you end states but not pathways. Gen-COMPAS (Nature 2026) explicitly claims breaking timescales for conformational transitions; Mac-Diff (Nature Machine Intelligence 2026) conditions a diffusion model with locality-aware modal alignment for ensemble diversity; GNMCADS anneals a Gaussian-network-model-guided condition through the sampler; and boltz_restr guides Boltzmann-style backbone diffusion with distance restraints to sample both conformational changes and ligand dissociation pathways. Two entries treat **pretrained structure predictors themselves as the diffusion engine**: af3_mmm adds repulsive biases inside AlphaFold3's diffusion module to escape its mode collapse, and the PDB-trained energy-landscape entry distills conformational dynamics directly from deposited structures.
Sources: [README.md](README.md#L3432-L3454), [README.md](README.md#L3476-L3486)

The remaining transition-cluster entries address the **output representation**: PTraj-Diff parameterizes dynamics of proteins and protein–protein complexes with SE(3) diffusion variables; 4D Diffusion adds a temporal axis with reference-guided motion alignment; DynaMode approaches dynamics through spectral decomposition of the diffusion process. For an advanced reader, the pattern is consistent — the contribution lives either in the *conditioning channel* (what physics you inject per step) or in the *state variable* (what geometric object is denoised), rarely in the base denoiser itself.
Sources: [README.md](README.md#L3440-L3458), [README.md](README.md#L3480-L3482)

### Cluster analysis: disordered proteins, peptides, and small molecules

The disordered-protein cluster is the diffusion family's strongest showcase because IDP ensembles are intrinsically broad distributions that one-shot predictors undersample: IDPFold2 (Nature 2026) extends ensemble prediction to multidomain proteins and complexes; zephyr generates full-atom IDP structural ensembles; IDP-Sam demonstrates transferable generative modeling across sequence space. In the small-molecule-adjacent cluster, LoQI (Nature Computational Science 2026) targets low-energy conformer generation with quantum-mechanical accuracy, PepFlow conditions diffusion through hypernetworks to sample peptide energy landscapes directly, and RingER — the section's oldest entry (2023) — established the **internal-coordinate diffusion** trick (denoising torsions instead of Cartesian coordinates) for macrocyclic peptides, a pattern several later entries implicitly inherit.
Sources: [README.md](README.md#L3420-L3430), [README.md](README.md#L3488-L3502), [README.md](README.md#L3424-L3426)

### Cluster analysis: architectural and conditioning innovations

The remaining five entries are the section's systems papers — contributions to *how* diffusion is parameterized rather than to which molecule is sampled. ConfDiff (ICML 2024) introduces **force-guided SE(3) diffusion**, aligning denoising with gradient forces so the sampler respects directional physics; Uni-Fold's ufconf branch implements Protein Structural Diffusion for accurate conformation sampling; LD-FPG moves generation into a **latent space over graph embeddings** for full-atom conformations; the electron-density-guided entry conditions generation on crystallographic data; and the autoregressive hybrid interleaves autoregressive decomposition with diffusion-style refinement. These five are the closest relatives of the backbones cataloged in [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) — read them as evidence that diffusion here is a *sampling wrapper*, and the differentiating component is usually an equivariant GNN or transformer denoiser.
Sources: [README.md](README.md#L3460-L3474), [README.md](README.md#L3496-L3498)

> [!TIP]
> The section's classification boundary is the **sampling paradigm, not the network architecture**: the "Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression" entry (L3464) lives under Diffusion-based despite an autoregressive core, because it adopts diffusion-style iterative refinement. Do not browse these sections by backbone family — you will find transformer denoisers here and diffusion decoders under the autoregressive page.

## The Score-based Collection: The Str2Str Lineage

The `### Score-based` section is deliberately minimal — three entries forming essentially one research lineage plus one successor. The canonical pair is **Str2Str**: the 2023 arXiv paper frames score-based models as *enhanced sampling* for protein MD (predicting Boltzmann-weighted conformer transport), and the ICLR 2024 paper upgrades this to **zero-shot conformation sampling** — transferring to unseen proteins without task-specific training, using a pretrained structure model's score field. Both share one repository (`lujiarui/Str2Str`), so the two rows represent a progression, not two systems. The 2026 entry on implicit bias in generative spaces extends the idea to accelerating full protein-dynamics emulation.
Sources: [README.md](README.md#L3512-L3529)

| Entry | Year | Venue | Framing | Code |
|---|---|---|---|---|
| Score-based enhanced sampling for protein MD | 2023 | arXiv | Score model as enhanced-sampling operator | Str2Str |
| Str2str: zero-shot protein conformation sampling | 2024 | ICLR | Zero-shot transfer, no task training | Str2Str (same repo) |
| Learning implicit bias in generative spaces | 2026 | arXiv | Dynamics emulation acceleration | none linked |

Sources: [README.md](README.md#L3519-L3529)

> [!TIP]
> When citing from this section, prefer the ICLR 2024 Str2str row over the 2023 arXiv row — the venue version subsumes it, and both resolve to the same repository. The section's three-entry size is signal, not omission: in this curated list, "score-based" denotes models that *explicitly* learn the score field for sampling (Langevin-style), while most denoising entries above use the DDPM formalism and are filed under Diffusion-based.

## Diffusion vs. Score-Based: What the Collection Encodes

The asymmetry between the two sections (21 vs. 3) encodes a real community trend rather than curator neglect: DDPM-style denoising absorbed the score-matching formalism and became the default implementation, while standalone "score-based" branding survives mainly where the **sampling physics** (Langevin dynamics, enhanced sampling) is the selling point rather than the network. The table below contrasts the two sections as cataloged.
Sources: [README.md](README.md#L3413-L3537)

| Dimension | Diffusion-based section | Score-based section |
|---|---|---|
| Entries | 21 | 3 |
| Year span | 2023–2026 | 2023–2026 |
| Code availability | 17/21 (81%) | 2/3 (same repo) |
| Typical target | Ensembles, transition paths, IDP distributions, conformers | Enhanced sampling / zero-shot ensemble transfer |
| Conditioning emphasis | Restraints, forces, density, GNM modes, repulsive bias | Pretrained score fields, generative-space bias |
| Publication skew | Balanced journal/conference + preprints | arXiv + one ICLR flagship |

Sources: [README.md](README.md#L3420-L3502), [README.md](README.md#L3519-L3529)

## Boundary Notes and Cross-References

Several adjacent resources are intentionally **excluded** from this page because the catalog files them elsewhere, and navigating the seams correctly matters: flow and flow-matching entries (AlphaFlow, P2DFlow, TopoFlow, trFlow) are the continuous-time limit of diffusion and are cataloged under [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models); AlphaFold-guided sampling methods that share the AF3-diffusion intervention style belong to [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling); pure autoregressive and VAE/GAN ensembles live under [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models); and Boltzmann generators / EBM–diffusion hybrids belong to [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning). Domain-specific applications of these same models (e.g., IDP ensembles, antibody dynamics, ATPase machines) resurface with molecule-type context on the domain pages.
Sources: [README.md](README.md#L3377-L3411), [README.md](README.md#L3220-L3313), [README.md](README.md#L3538-L3587)

| If you want… | Belongs to | Why not this page |
|---|---|---|
| SE(3) flow matching for ensembles | [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models) | ODE-based, not iterative denoising |
| MSA/sequence-guided AF2 sampling | [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) | Predictor steering, no learned score |
| Latent VAE ensemble sampling | [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models) | One-shot latent decoding |
| EBM-regularized sampling | [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning) | Explicit energy functions |

Sources: [README.md](README.md#L3322-L3411), [README.md](README.md#L2995-L3064), [README.md](README.md#L3220-L3287)

## Suggested Reading Progression

For developers entering through this page, the catalog supports a principled path: ground the problem first with [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) and [Reviews & Survey Literature](4-reviews-and-survey-literature), understand what the diffusion entries replace by reading [Neural Network Potentials](12-neural-network-potentials), then take this page's Gen-COMPAS / ConfDiff / Str2Str as anchors before continuing to [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models) — the mathematically continuous sibling — and finishing with application depth on [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics), [Small Molecule & Peptide Conformations](23-small-molecule-and-peptide-conformations), or [Antibody Conformational Dynamics](26-antibody-conformational-dynamics). Newcomers should start at [Beginner Reading Path](3-beginner-reading-path) instead of diving here first.
Sources: [README.md](README.md#L3413-L3537), [README.md](README.md#L17-L27)