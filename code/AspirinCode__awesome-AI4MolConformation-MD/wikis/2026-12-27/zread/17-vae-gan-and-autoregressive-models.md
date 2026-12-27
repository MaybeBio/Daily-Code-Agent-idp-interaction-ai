

This page catalogs the **latent-structure and sequential generative families** — Variational Autoencoders (VAE), Generative Adversarial Networks (GAN), and autoregressive/LSTM models — applied to molecular conformational sampling and dynamics. These three families represent the pre-diffusion generation of deep generative modeling for molecular simulation: they learn explicit compressed representations, adversarial data distributions, or step-by-step transition kernels rather than score functions or probability-flow ODEs. The curated entries span protein conformational ensembles, intrinsically disordered proteins (IDPs), transition pathways, and force-free trajectory generation across 2020–2026 literature.

Sources: [README.md](README.md#L3-L10), [README.md](README.md#L24-L27)

## Scope and Position in the Catalog

Within the *Generative Conformation Modeling* group of this documentation, this page sits between structure-prediction-driven methods and continuous-distribution methods. The upstream neighbor [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) repurposes pretrained structure predictors; this page covers architectures that **learn their generative process from molecular data directly**. The downstream neighbors — [GNN & Transformer Backbones](18-gnn-and-transformer-backbones), [Diffusion & Score-Based Models](19-diffusion-and-score-based-models), and [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models) — treat backbone architecture and continuous-time generative processes as their primary organizing principle.

```mermaid
graph TD
    A["Generative Conformation Modeling"] --> B["AlphaFold-Based<br/>Page 16"]
    A --> C["VAE, GAN & Autoregressive<br/>Page 17 · This Page"]
    A --> D["GNN & Transformer<br/>Page 18"]
    A --> E["Diffusion & Score-Based<br/>Page 19"]
    A --> F["Flow-Based & Flow Matching<br/>Page 20"]
    C --> C1["Autoregressive-Based"]
    C --> C2["LSTM-based"]
    C --> C3["VAE-based"]
    C --> C4["GAN-based"]
```

The repository implements this scope as four anchor sections in the master README menu table, with `Transformer-based` deliberately excluded from this page and deferred to page 18. Boundary discipline matters here: at least one paper (`Molecular dynamics without molecules`) is legitimately cataloged under three different families, which the menu table makes navigable through separate anchors.

Sources: [README.md](README.md#L24-L27), [README.md](README.md#L3175-L3175)

## Architectural Landscape: Three Generative Paradigms

The three families answer the same question — *how do we sample realistic molecular conformations or trajectories?* — through fundamentally different mechanisms. VAEs compress conformational space into a continuous latent manifold and generate by decoding sampled latent codes; autoregressive models (including LSTM-based sequence models over MD microstates) generate structures one step at a time conditioned on history; GANs train a generator against a discriminator that learns to distinguish real from synthesized conformations.

```mermaid
graph LR
    subgraph VAE["VAE Family · Latent Manifold"]
        ENC["Encoder<br/>structure → z"] --> Z["Latent Space<br/>conformational manifold"]
        Z --> DEC["Decoder<br/>z → structure"]
    end
    subgraph AR["Autoregressive / LSTM · Sequential"]
        X1["state x_t"] --> X2["predict x_t+1"]
        X2 --> X3["unroll trajectory"]
    end
    subgraph GAN["GAN Family · Adversarial"]
        GEN["Generator<br/>noise → structure"] --> DIS["Discriminator<br/>real vs fake"]
        DIS -->|adversarial feedback| GEN
    end
    DEC --> OUT[("Conformational<br/>Ensembles")]
    X3 --> OUT
    GEN --> OUT
```

> [!TIP]
> The README's categorization follows the **primary generative lens**, not exclusivity: the entry *Molecular dynamics without molecules* (Schwing et al., 2022) appears in the VAE-based, GAN-based, and Transformer-based sections simultaneously ([L3276](README.md#L3276-L3278), [L3310](README.md#L3310-L3312), [L3209](README.md#L3209-L3211)). When surveying literature via this list, always cross-check adjacent sections — a paper's family assignment reflects editorial framing, not architectural exclusivity.

Sources: [README.md](README.md#L3134-L3312)

## Autoregressive-Based: Sequential Trajectory Generation

The Autoregressive-Based section is compact (three entries) but targets an ambitious goal: **generating molecular dynamics trajectories without computing forces at every step**. The flagship work, *Force-free molecular dynamics through autoregressive equivariant networks* (Thiemann et al.), trains equivariant networks to predict the next conformation directly from the current one, bypassing the force-field integration loop. The entry appears twice by design — as an arXiv preprint (2025) and as its published Nature Machine Intelligence version (2026) — both pointing to the `IBM/trajcast` implementation.

The companion entry, *Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression* (Shen et al., 2025), extends the paradigm from trajectories to joint conformation-and-dynamics generation for proteins, positioning autoregression as a unified sampler rather than a dynamics surrogate.

| Entry | Venue | Code / Artifact | Focus |
|---|---|---|---|
| Force-free molecular dynamics through autoregressive equivariant networks [2026] | Nat Mach Intell | [trajcast](https://github.com/IBM/trajcast) | Force-free trajectory generation |
| Force-Free Molecular Dynamics Through Autoregressive Equivariant Networks [2025] | arXiv:2503.23794 | [trajcast](https://github.com/IBM/trajcast) | Preprint of the 2026 version |
| Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression [2025] | arXiv:2505.17478 | — | Joint conformation + dynamics sampling |

> [!TIP]
> The duplicate autoregressive entries illustrate a **preprint→journal pairing pattern** used throughout the README. Prefer the journal version (2026, DOI-registered) for citations; use the arXiv version only to access the earliest revision history or reviewer discussions.

Sources: [README.md](README.md#L3134-L3151)

## LSTM-Based: The Sequence-Model Pioneer

The LSTM-based section contains a single foundational entry: *Learning molecular dynamics with simple language model built upon long short-term memory neural network* (Tsai, Kuo & Tiwary, Nature Communications 2020). This work reframes MD trajectory generation as **language modeling over discretized microstates** — an LSTM learns the "grammar" of state transitions and can hallucinate new trajectory segments, with code available at `tiwarylab/LSTM-predict-MD`. Chronologically it anchors the entire sequential family in this list: everything in the Autoregressive-Based section is conceptually downstream of this 2020 result, and the later transition to transformer sequence models (page 18) continues the same trajectory.

Sources: [README.md](README.md#L3157-L3167)

## VAE-Based: Latent-Space Conformational Exploration

The VAE-based section is the largest in this page (15 entries, 2021–2026) and exhibits the clearest thematic clustering. Four recurring application patterns organize the collection:

**Latent manifold ensemble generation.** The founding pattern samples latent codes and decodes them into structures: *Explore protein conformational space with variational autoencoder* (Tian et al., 2021, `smu-tao-group/protein-VAE`) established the workflow, *ProGAE* (Tatro et al., ICLR 2022) added geometric autoencoding to disentangle conformational space, and the Baker lab's *Protein Ensemble Generation Through Variational Autoencoder Latent Space Sampling* (JCTC 2024) demonstrated the approach at production quality. *Enhancing Conformational Sampling... by Variational Autoencoder* (Zhu et al., 2023) and the interface-encoding work (Su et al., 2023) extend the pattern to ordered proteins and protein–protein binding interfaces.

**Latent-space-guided adaptive sampling.** *LAST: Latent Space-Assisted Adaptive Sampling for Protein Trajectories* (JCIM 2022) closes the loop between the VAE latent space and simulator-driven sampling, while the *Reinforced molecular dynamics* line (Ruzmetov et al. 2025/2026, Kolossváry 2026) infuses physics into the generative process itself, with the 2026 PNAS Nexus version validated on the CRBN activation process.

**Intrinsically disordered protein (IDP) ensembles.** IDPs recur as the stress-test domain: *Artificial intelligence guided conformational mining of intrinsically disordered proteins* (Gupta et al., Commun Biol 2022, `aaayushg/generative_IDPs`), *Phanto-IDP* (Zhu et al., 2024), *Sampling Conformational Ensembles of Highly Dynamic Proteins* (ICoN, 2024), and the Mansoor et al. disordered-protein review (ACS Chem. Neurosci. 2024).

**Biophysics- and evolution-augmented decoding.** *PATHpre* (Hu et al., Advanced Science 2024, `qwang897/PATHpre`) augments the decoder with large-scale biophysical sampling, and *Deciphering the Coevolutionary Dynamics of L2 β-Lactamases* (JCIM 2024) couples VAEs with coevolutionary signals.

| Pattern | Representative Entries | Code / Data |
|---|---|---|
| Ensemble generation | protein-VAE [2021], ProGAE [2022], Baker-lab VAE sampling [2024] | protein-VAE, ICLR openreview |
| Adaptive sampling | LAST [2022], Reinforced MD [2025, 2026] | LAST, PNAS Nexus Zenodo |
| IDP ensembles | generative_IDPs [2022], Phanto-IDP [2024], ICoN [2024] | all three with code/data |
| Biophysics/evolution-augmented | PATHpre [2024], β-Lactamase coevolution [2024] | PATHpre, Zenodo dataset |

Sources: [README.md](README.md#L3220-L3287)

## GAN-Based: Adversarial Ensemble and Pathway Synthesis

The GAN-based section is the smallest (three entries) but covers a distinct capability the other families lack: **transition-pathway synthesis**. *DeepPath: Overcoming data scarcity for protein transition pathway prediction using physics-based deep learning* (Pang et al., Chem. Sci. 2026, weights on Hugging Face) targets the rare-event regime where MD transition paths are too scarce to train on directly, injecting physics-based priors to compensate. *Direct generation of protein conformational ensembles via machine learning* (idpGAN, Janson et al., Nat Commun 2023, `feiglab/idpgan`) generates IDP ensembles directly in a single adversarial forward pass — no iterative decoding or denoising steps. The third entry is the cross-listed *Molecular dynamics without molecules* (2022), shared with the VAE and Transformer sections as noted above.

| Entry | Venue | Code / Artifact | Distinct Capability |
|---|---|---|---|
| DeepPath [2026] | Chem. Sci. | [Hugging Face weights](https://huggingface.co/andrewytp/deeppath) | Physics-based transition pathway prediction |
| Direct generation of protein conformational ensembles (idpGAN) [2023] | Nat Commun | [idpgan](https://github.com/feiglab/idpgan) | Single-pass IDP ensemble generation |
| Molecular dynamics without molecules [2022] | arXiv:2206.04683 | [MD_without_molecules](https://github.com/dgattiwsu/MD_without_molecules) | Cross-listed: simulator-free conformational search |

Sources: [README.md](README.md#L3295-L3312)

## Family Comparison: Selecting a Generative Paradigm

For an intermediate developer choosing which entries to study first, the three families trade off sample quality, training stability, and controllability. The table synthesizes patterns verifiable from the cataloged entries themselves — none of the families in this page require iterative refinement at inference (unlike diffusion, page 19), which is precisely why single-pass generation and latent interpolation dominate the code artifacts.

| Dimension | VAE-based | GAN-based | Autoregressive / LSTM |
|---|---|---|---|
| Generation mechanism | Encode → sample latent z → decode | Generator forward pass, adversarially trained | Sequential next-state prediction |
| Structured intermediate | Explicit latent manifold (enables interpolation, adaptive sampling) | None (direct mapping) | Transition kernel between states |
| Strongest cataloged use case | Ensemble generation, IDP mining, adaptive sampling loops | Transition pathways, direct ensemble synthesis | Force-free trajectory rollouts |
| Cataloged entry count | 15 (largest) | 3 | 4 (3 AR + 1 LSTM) |
| Notable artifact | protein-VAE, LAST, Phanto-IDP | DeepPath, idpgan | trajcast, LSTM-predict-MD |
| Recurring limitation signal | Latent blurring (motivates ProGAE geometry, PATHpre augmentation) | Data scarcity (DeepPath's explicit target) | Long-horizon drift (motivates equivariant AR nets) |

The chronological arc visible in the sections is also instructive: LSTM [2020] → VAE founding wave [2021–2022] → VAE maturation + GAN consolidation [2023–2024] → physics-infused and force-free variants [2025–2026]. The field's center of gravity has migrated from these families toward [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models), but the 2026 entries here (trajcast in Nature Machine Intelligence, Reinforced MD in PNAS Nexus) confirm active research continues.

Sources: [README.md](README.md#L3134-L3312)

## Recommended Reading Progression

For a systematic pass through this page, read in this order: the LSTM founding entry (Tsai et al. 2020) → protein-VAE and ProGAE for latent-space fundamentals → LAST to see latent spaces driving adaptive sampling → idpGAN for adversarial generation → trajcast for the current state of autoregressive trajectory generation. From here, continue the Deep Dive track with [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) for the architectural successors of the LSTM line, then [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models) for the families that now dominate conformational generation. If your application targets IDPs, pair this page with [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics); for pathway-centric work, cross-reference [Free Energy Perturbation Methods](14-free-energy-perturbation-methods).
