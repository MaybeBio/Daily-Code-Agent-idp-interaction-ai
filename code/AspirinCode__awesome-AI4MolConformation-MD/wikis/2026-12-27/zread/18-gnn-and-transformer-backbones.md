

This page dissects the **`### Transformer-based`** and **`### GNN-based`** sections of the repository — the two *architecture-native* families inside the "Deep Learning-molecular conformations" catalog. While neighboring pages (AlphaFold-based, diffusion, flow) organize entries by **sampling strategy**, this page organizes them by the **neural backbone** that generates or scores molecular conformations: attention-based sequence models versus message-passing graph networks. The repository curates exactly eight entries under each family, each annotated with year, venue/preprint link, and (where available) source code.

Sources: [README.md](README.md#L3-L4), [README.md](README.md#L3175-L3219), [README.md](README.md#L3608-L3649)

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

## Position in the Curated List

The repository's method taxonomy is declared in the menu tables, where `Transformer-based` and `GNN-based` appear as first-class anchor entries alongside fifteen other generative families. Both sections live under the `## Deep Learning-molecular conformations` umbrella (line 2851), which itself sits between the quantum-chemistry/AI-ab-initio blocks and the application-domain blocks (`## Molecular conformational dynamics by methods`, line 3718). This placement is meaningful for readers: the two families on this page are the **generic neural architectures** of the catalog, whereas diffusion, flow, and energy-based pages treat them as *sampling objectives layered on top of such backbones*.

Sources: [README.md](README.md#L17-L27), [README.md](README.md#L2851-L2857), [README.md](README.md#L3718-L3724)

Reading order within the deep-dive cluster follows a natural conceptual ladder: AlphaFold-based and autoregressive/LSTM families come first, then **this page**, then diffusion/score, flow/flow-matching, and finally energy/Bayesian/active-learning families. If you have just finished [VAE, GAN & Autoregressive Models](17-vae-gan-and-autoregressive-models), you already know how latent-variable and sequential decoders sample conformations — this page shows what happens when the decoder itself is an attention stack (transformer) or an equivariant message-passing network (GNN). If you plan to continue to [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) or [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models), treat this page as the prerequisite on the architectures those methods typically wrap.

Sources: [README.md](README.md#L3134-L3220), [README.md](README.md#L3295-L3649)

```mermaid
flowchart LR
    subgraph CLUSTER["Deep Learning-molecular conformations"]
        direction TB
        AF["AlphaFold-based<br/>structure-prior sampling"]
        AR["Autoregressive / LSTM<br/>sequential decoders"]
        TR["Transformer-based<br/>(this page)"]
        GN["GNN-based<br/>(this page)"]
        DF["Diffusion / Score"]
        FM["Flow / Flow Matching"]
        EB["Energy / Bayesian /<br/>Active Learning"]
    end
    TR -- "denoiser / decoder<br/>backbone inside" --> DF
    GN -- "equivariant backbone<br/>inside" --> DF
    GN -- "dynamics step<br/>generator" --> FM
    TR -- "direct ensemble<br/>generation" --> OUT["Conformational ensembles<br/>& state sequences"]
    GN -- "direct ensemble +<br/>dynamics emulation" --> OUT
```

**How to read this diagram**: the solid nodes are catalog method families; arrows indicate the functional role each backbone plays in the family that consumes it. Transformer and GNN entries in this repository either *directly* emit ensembles/state sequences (the arrow to `OUT`) or serve as the *internal network* for diffusion, score, and flow objectives — which is why mastering these two pages first lowers the barrier for the four downstream pages. This relationship is observable in the data: for example, EquiJump (a GNN-family entry) implements stochastic interpolants, a flow-family objective, on an SO(3)-equivariant backbone.

Sources: [README.md](README.md#L3608-L3649), [README.md](README.md#L3377-L3399)

## The Transformer-Based Family

The `### Transformer-based` section (lines 3175–3219) contains eight entries spanning 2022–2026. The unifying pattern is **token-style generation of conformational state**: entries either invert a transformer decoder to emit coordinates directly (MDiT), treat physicochemical states as a sequence for GPT-style kinetic prediction, or condition generation on sequence-derived priors (MANTA for intrinsically disordered proteins). The family also demonstrates two practical engineering strategies visible directly in the list: **hierarchical decomposition** (backbone-to-side-chain transformers generate side-chain ensembles separately to reduce data requirements) and **complex-level attention** (AlphaPPImd generates ensembles of protein–protein complexes).

Sources: [README.md](README.md#L3175-L3211)

| Entry | Year | Modeling focus | Venue / Preprint | Code |
|---|---|---|---|---|
| Modelling realistic protein evolution in time (`peint`) | 2026 | Protein evolution trajectories in time | Nature | `songlab-cal/peint` + Zenodo |
| Simple inverted transformer conformer generation (`MDiT`) | 2026 | Direct protein conformer generation | arXiv:2611.19321 | `llpalese/MDiT` |
| `MANTA` — sequence-derived geometric priors | 2026 | Controllable IDP ensemble generation | bioRxiv | `kucm-lsbi/MANTA` |
| `DynaReason-Pro` | 2026 | Linking protein dynamics to function | arXiv:2610.33804 | — |
| GPT-style physicochemical state prediction | 2025 | Kinetic sequence of physicochemical states | Chem. Sci. | `palash892/gpt_state_generation` |
| Transformer-based PPI complex ensembles | 2024 | Protein–protein complex conformational ensembles | J. Chem. Theory Comput. + bioRxiv | `AspirinCode/AlphaPPImd` |
| Backbone-to-side-chain transformers | 2024 | Data-efficient side-chain conformational ensembles | J. Phys. Chem. B | `rotskoff-group/transformer-backmapping` |
| MD without molecules | 2022 | Generative search of conformational space | arXiv:2206.04683 | `dgattiwsu/MD_without_molecules` |

Sources: [README.md](README.md#L3181-L3211)

Three curation-level observations matter when consuming this section. First, venue tagging is inconsistent by design of the raw list: the `peint` entry is titled [2026] but links to a Nature DOI labeled 2025, and MDiT is tagged [2026] with an arXiv link labeled 2025 — verify dates at the source. Second, several entries are **cross-listed** in multiple method families: "MD without molecules" appears under Transformer-based (lines 3209–3211), VAE-based (3276–3278), and GAN-based (3310–3312), and the backbone-to-side-chain transformer paper reappears in a later application section (4459–4461). Third, entry granularity varies: some rows are bare-paper citations while others carry code, data, or Zenodo links — the code coverage here is 6 of 8 entries.

Sources: [README.md](README.md#L3181-L3211), [README.md](README.md#L3276-L3312), [README.md](README.md#L4459-L4461)

> [!TIP]
> The AlphaPPImd entry (`github.com/AspirinCode/AlphaPPImd`) is maintained under the **same GitHub account as this awesome-list itself** — a rare case where the curator's own research tool is cataloged alongside the literature it belongs to. For intermediate developers, this makes it one of the few transformer entries where you can trace curation intent end-to-end: paper → bioRxiv preprint → working code → list entry.

## The GNN-Based Family

The `### GNN-based` section (lines 3608–3649) contains eight entries spanning 2024–2026. The defining pattern is **message passing over molecular graphs with built-in geometric bias**: EnsembleEGNN learns ensembles of cyclic peptides with equivariant graph neural networks, GISTnet-MD applies spatiotemporal GNNs to expose conformational binding signatures in protein dynamics, and EquiJump uses SO(3)-equivariant networks inside stochastic interpolants to simulate protein dynamics steps. Compared with the transformer family, the GNN entries skew toward **dynamics emulation and analysis** (RevGraphVAMP couples graph convolutions with physical constraints for simulation analysis; GNN-SPIB learns collective variables for thermodynamics and kinetics via an information bottleneck) rather than pure ensemble emission.

Sources: [README.md](README.md#L3608-L3645)

| Entry | Year | Modeling focus | Venue / Preprint | Code |
|---|---|---|---|---|
| Graph learning on cyclic peptide ensembles (`EnsembleEGNN`) | 2026 | Molecular ensemble modeling investigation | arXiv:2607.21561 | `AaronFeller/EnsembleEGNN` |
| `GISTnet-MD` — spatiotemporal GNNs | 2026 | Conformational binding signatures in protein dynamics | bioRxiv | `MottaStefano/GISTnet-MD` |
| Graph neural networks for MD simulations (review) | 2026 | Survey of GNNs in MD | Curr. Opin. Struct. Biol. | — |
| `GNN-SPIB` — state predictive information bottleneck | 2024 | Learning molecular thermodynamics and kinetics | Digital Discovery | `connorzzou/PLUMED-NEST` |
| Graph theory approaches for MD (review) | 2024 | Graph methods in MD | Q. Rev. Biophys. | — |
| `EquiJump` — SO(3)-equivariant stochastic interpolants | 2024 | Protein dynamics simulation | arXiv:2410.09667 | — |
| `AbFlex` — antibody CDR flexibility | 2024 | Conformational flexibility of antibody CDR loops | ICML'24 workshop (OpenReview) | OpenReview link |
| `RevGraphVAMP` — GCN + physical constraints | 2024 | Protein molecular simulation analysis | bioRxiv | `DS00HY/RevGraphVamp` |

Sources: [README.md](README.md#L3615-L3645)

This family carries the strongest **survey coverage** of any method family in the catalog: the 2026 "Graph neural networks for molecular dynamics simulations" review appears both in the GNN-based section (lines 3623–3625) and in the global Reviews section (lines 95–97), and a companion "Graph theory approaches for molecular dynamics simulations" review (2024) sits two rows below it. For an intermediate developer entering the field, the efficient path is to read these two reviews before attempting the specialized entries — particularly before equivariant-methods papers like EquiJump, where SO(3)/E(3) equivariance prerequisites matter. Domain overlap is also visible: AbFlex belongs equally to antibody modeling, which the catalog handles at [Antibody Conformational Dynamics](26-antibody-conformational-dynamics).

Sources: [README.md](README.md#L95-L97), [README.md](README.md#L3615-L3645)

## Backbone Patterns: Transformer vs. GNN

The two families are complementary rather than competing, and the contrast is legible directly from the cataloged entries. **Transformer backbones** in this list treat conformations or conformational *states* as sequences — enabling direct decoders (MDiT), kinetic state-sequence prediction (GPT-style generation), and conditioning on sequence-level priors (MANTA). **GNN backbones** encode the molecular graph explicitly and frequently bake in equivariance (EGNN, SO(3)), which makes them the default choice when the learned quantity is a *dynamics step* or a *collective variable* rather than a full structure. Neither family lists a dedicated review on the transformer side, while the GNN side has two — a reflection of graph methods' longer lineage in MD.

Sources: [README.md](README.md#L3175-L3211), [README.md](README.md#L3608-L3645)

| Dimension | Transformer backbone | GNN backbone |
|---|---|---|
| Structural bias | Sequential tokenization of states/residues; geometry learned from data | Explicit graph connectivity; often built-in E(3)/SO(3) equivariance (EquiJump, EnsembleEGNN) |
| Typical role in entries | Direct ensemble generation, state-sequence prediction, complex-level attention | Dynamics emulation, collective-variable learning, flexibility scoring |
| Data-efficiency strategy | Hierarchical decomposition (backbone → side-chain transformers) | Physics constraints fused into training (RevGraphVAMP) |
| Conditioning inputs | Sequence-derived priors (MANTA), kinetic state histories | Trajectory context (spatiotemporal GISTnet-MD) |
| Review coverage in repo | None dedicated | Two dedicated reviews (2026, 2024) |
| Code availability | 6/8 entries | 5/8 entries |
| Year range in list | 2022–2026 | 2024–2026 |

Sources: [README.md](README.md#L3181-L3211), [README.md](README.md#L3615-L3645)

> [!TIP]
> When you cross-reference entries from this page into downstream generative pages, watch for **family-blurring duplicates**: "AlphaFold Meets Flow Matching" (`alphaflow`) is listed under AlphaFold-based (3102–3104), Flow-based (3365–3367), and again in the protein application section (4467–4469). Any single-family reading of the list will undercount or double-count such papers — grep the code repository name rather than the title when building a deduplicated bibliography.

## Where to Go Next

If your goal is **generative sampling objectives** built on these backbones, continue to [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models); if you want **physics-grounded scoring and sampling control**, [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning) is the natural successor. For structure-prior-driven sampling that predates both families here, revisit [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling), and for a methodological on-ramp to the GNN entries, the two graph-for-MD reviews are indexed on [Reviews & Survey Literature](4-reviews-and-survey-literature). Application-specific instantiations of these backbones are cataloged under [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics), [Antibody Conformational Dynamics](26-antibody-conformational-dynamics), and [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) — for instance, AbFlex and AlphaPPImd respectively.
