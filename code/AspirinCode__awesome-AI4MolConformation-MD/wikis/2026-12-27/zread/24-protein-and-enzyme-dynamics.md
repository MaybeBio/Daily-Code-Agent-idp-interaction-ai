

This page curates the repository's resources for modeling **protein and enzyme conformational dynamics** with generative AI and deep learning. Within the catalog, it covers two sibling sections of the awesome-list's "Molecular conformational dynamics by methods" chapter: protein-wide conformational ensembles and the enzyme-specific subdomain where learned reactive potentials meet catalysis. For intermediate developers, the practical value here is a map of *which method families exist, what problem each solves, and which entries ship usable code*.

The list itself defines its scope broadly — "molecules (small molecules, RNA, peptide, protein, enzymes, antibody, and PPIs) conformations and molecular dynamics (force fields) using generative artificial intelligence and deep learning" — and this page owns the protein and enzymes slice of that mission.

Sources: [README.md](/README.md#L3-L7), [README.md](/README.md#L34-L38)

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

## Position in the Catalog: Scope Boundaries

The protein section is the largest single method-domain section in the repository, spanning roughly 600 lines of curated entries — from 2020 energy-based protein conformer models through 2026 Nature-track generative emulators. Enzyme dynamics is deliberately kept as a *separate, compact* section, because enzyme entries share a distinct technical axis: learned **reactive potentials** for bond-breaking chemistry, not just conformational sampling.

To use this page well, know what belongs *elsewhere*: AlphaFold architecture internals live in [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling); diffusion/score model mechanics in [Diffusion & Score-Based Models](19-diffusion-and-score-based-models); flow matching theory in [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models); general NNP training in [Neural Network Potentials](12-neural-network-potentials). This page instead covers **application-side entries**: what happens when those backbones are pointed at real proteins and enzymes. Peptide-only systems (e.g., PepFlow, CREMP) stay in [Small Molecule & Peptide Conformations](23-small-molecule-and-peptide-conformations), antibody CDR flexibility in [Antibody Conformational Dynamics](26-antibody-conformational-dynamics), and protein–ligand/protein–protein interfaces in [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions).

Sources: [README.md](/README.md#L3975-L4616), [README.md](/README.md#L3921-L3975)

## Architectural Map of the Protein Collection

The ~90 protein entries cluster into five recognizable method families, each addressing a different failure mode of static AlphaFold-style prediction. Understanding this taxonomy is the fastest way to navigate the section — entries are listed roughly newest-first, so families are interleaved chronologically rather than grouped.

```mermaid
flowchart TD
    P[Protein Conformational Dynamics] --> G[Generative Ensemble Emulators]
    P --> A[AlphaFold-Perturbation Methods]
    P --> I[IDP-Specialized Generators]
    P --> S[ML-Enhanced Sampling]
    P --> N[Protein-Scale ML Potentials]

    G --> G1[BioEmu, Mac-Diff, trFlow<br/>EPO, PTraj-Diff, Gen-COMPAS]
    A --> A1[AF_Cluster, AFsample2<br/>AlphaFlow, AF2-RAVE / af2rave]
    I --> I1[idpgan, IDPSam, STARLING<br/>Zephyr, Phanto-IDP]
    S --> S1[MaxEntVAMPNet, DBMD<br/>LAST, Weighted-Ensemble DL]
    N --> N1[AMARO, MACE-Proteins]
```

The families are complementary rather than competing: emulators learn the equilibrium distribution end-to-end, perturbation methods exploit a pretrained structure predictor, IDP generators handle disordered regimes where folding-based models fail, enhanced-sampling methods accelerate physical simulation, and ML potentials replace the force field itself.

Sources: [README.md](/README.md#L3975-L4570), [README.md](/README.md#L3983-L4125)

## Generative Ensemble Emulators

This is the dominant family. **BioEmu** — "Scalable emulation of protein equilibrium ensembles with generative deep learning" (published in *Science*, with Microsoft's `bioemu` codebase) — is the reference point: a diffusion-based emulator that produces equilibrium ensembles orders of magnitude faster than physical MD. The 2026 additions extend this pattern along several axes: **Mac-Diff** adds locality-aware modal alignment for diverse ensembles, **trFlow** targets ultrafast all-atom generation via conditional flow matching, **EPO** injects energy preference optimization to keep generated ensembles physically realistic, and **PTraj-Diff** parameterizes dynamics itself with SE(3)-equivariant diffusion.

Two entries deserve special attention for correctness-minded developers. **"Breaking timescales with generative sampling of conformational transitions"** (Gen-COMPAS, *Nature* 2026) targets the harder problem — transition *pathways*, not just endpoint distributions — while **"Learning millisecond protein dynamics from what is missing in NMR spectra"** (Dyna-1) grounds generative output in experimental relaxation data, a recurring validation theme across the section (see also SPINDLE and Spectral Diffusion/DynaMode in the same cluster).

> [!TIP]
> Several entries appear in multiple sections of the README (BioEmu, for instance, is listed both here and under PPI dynamics), and some entries are duplicated within a section. If you're parsing this list programmatically, deduplicate on DOI/arXiv ID rather than title string.

Sources: [README.md](/README.md#L4067-L4073), [README.md](/README.md#L4115-L4133), [README.md](/README.md#L4199-L4253), [README.md](/README.md#L4275-L4305)

## AlphaFold-Perturbation Methods

The second family treats pretrained AlphaFold as a *sampling engine* rather than a predictor. The canonical demonstration is **AF_Cluster** ("Predicting multiple conformations via sequence clustering and AlphaFold2", *Nature* 2024): subsampling or clustering the MSA shifts which alternative conformation AF2 recovers. The section tracks the full lineage — **AFsample2** generalizes the sampling, **AlphaFlow** replaces MSA hacks with flow matching on the AF2 backbone, and a dedicated resource paper benchmarks AF-Cluster against other AF2 sampling methods so you don't have to.

For developers who need thermodynamic weighting rather than raw samples, the **AlphaFold2-RAVE** line (Vani/Aranganathan/Tiwary) converts AF2 outputs into Boltzmann-ranked ensembles, with the newer **af2rave** package (Digital Discovery 2025) productizing the workflow. Caveats are well documented in-section too: entries on fold-switched conformations show AF2 predictions can be driven by training-set memorization, and NMR-comparison work ("Gradations in protein dynamics captured by experimental NMR...") quantifies where AF2 ensembles diverge from experiment. Read the sampling methods together with their critiques — the list deliberately includes both.

> [!TIP]
> The AF2-perturbation entries carry some of the highest code-availability ratios in the section (AF_Cluster, AFsample2, alphaflow, af2_conformations, AF2-RAVE all ship repositories). If your goal is a working multi-state predictor this week rather than a new architecture, start in this cluster, not with the 2026 generative emulators.

Sources: [README.md](/README.md#L4423-L4461), [README.md](/README.md#L4403-L4413), [README.md](/README.md#L4287-L4289), [README.md](/README.md#L4435-L4457), [README.md](/README.md#L4355-L4377)

## Intrinsically Disordered Proteins: The Specialized Track

A substantial sub-collection addresses IDPs, where single-structure prediction fundamentally fails. The lineage runs from **idpgan** (Janson/Feig, direct generative ensemble generation, *Nat Commun* 2023) through **IDPSam** (transferable generative modeling), **Phanto-IDP**, **MANTA**, and **Zephyr** (diffusion-based disordered-ensemble generation, 2026), up to **STARLING** (*Nature* 2026), which predicts disordered ensembles directly from sequence with an accompanying Zenodo release. The section also carries the ecosystem-level work: PED (*Protein Ensemble Database*) integration papers and the *Nature Methods* unified-framework consensus for determining disordered ensembles.

This track is methodologically distinct enough that its entries cross-reference the experimental-integration theme repeatedly — AlphaFold-IDP (*Nat Commun* 2025), hydrogen-exchange integration, SAXS-guided seeding (Carbonara), and electron-density-guided generative modeling all fuse a generator with an observable. If your protein of interest is disordered or multi-state with large fluctuations, start here before reaching for the folding-centric tools above.

Sources: [README.md](/README.md#L4523-L4541), [README.md](/README.md#L4039-L4057), [README.md](/README.md#L4195-L4205), [README.md](/README.md#L4019-L4021), [README.md](/README.md#L4335-L4337)

## Dynamics-Aware Enhanced Sampling and Protein-Scale Potentials

Where generative emulators bypass physics, a complementary cluster *keeps* physics and adds ML. **MaxEntVAMPNet** couples active learning with maximum-entropy VAMPnets for conformational-ensemble estimation; **DBMD** accelerates simulations with Bayesian-network-generated boost potentials; **LAST** performs latent-space adaptive sampling of trajectories; and a weighted-ensemble entry learns progress coordinates on-the-fly during NTL9 folding simulations. On the representation side, **DPLM** (dynamics-aware protein language model) and **DynamicsPLM** bake trajectory information into sequence-level pretraining, while **ProtWorld** frames protein motion as an action-conditioned world model — a notable 2026 convergence of RL-style sequential modeling with molecular dynamics.

Finally, the potentials row of the taxonomy covers force-field replacement at protein scale: **AMARO** (all-heavy-atom transferable NNPs of protein thermodynamics, `compsciencelab/amaro`) and MACE-based protein force fields at DFT accuracy. These entries are the bridge from this page into the general ML-potential literature cataloged in [Neural Network Potentials](12-neural-network-potentials) — the difference is that here every entry is validated specifically on proteins.

Sources: [README.md](/README.md#L4519-L4557), [README.md](/README.md#L4471-L4473), [README.md](/README.md#L4383-L4385), [README.md](/README.md#L4175-L4193), [README.md](/README.md#L3987-L3989), [README.md](/README.md#L4339-L4341)

## Enzyme Dynamics: Where Conformation Meets Catalysis

The Enzymes section (line 4572 onward) is compact — seven entries — but each represents a distinct engineering solution to the same underlying problem: enzyme function requires **reactive chemistry** (electron transfer, bond rearrangement) that classical fixed-charge force fields cannot represent. The section's method spread:

| Entry | Technical Approach | What You Get |
|---|---|---|
| **Enerzyme** | Reactive neural network potential training framework (methyltransferase case) | Efficient training pipeline for enzyme-scale reactive NNPs |
| **MAPLE** | ML force-field-native platform | Automated reaction modeling + enzyme design loop |
| **pdb2reaction** | MLIP-driven reaction-path elucidation | End-to-end pipeline from PDB structure to reaction path |
| **FairChem enzyme catalysis** | Large-scale learned potential (Meta) | Quantum-accurate atomistic modeling of catalysis |
| **CYP450-like activity** | QM/MM-style electric-field analysis | Mechanistic study of engineered enzymatic activity |
| **P-type ATPases** | Diffusion model | Multi-state conformation generation for membrane enzymes |
| **L2 β-Lactamases** | Deep learning on coevolutionary dynamics | Resistance-mechanism insight with released dataset |

Notice the split within the section: the first five entries are *reactive-potential* applications, while the last two (ATPases, β-lactamases) are *conformational-dynamics* applications of generative models to enzyme systems. The boundary with [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) is method-centric (that page covers the potentials themselves; this page covers their enzyme deployment), so if you're building an enzyme simulation pipeline, read the two pages as a pair.

Sources: [README.md](/README.md#L4572-L4607), [README.md](/README.md#L4593-L4599)

## Practical Selection Guide

For an intermediate developer choosing an entry point, the decision tree is roughly: **ordered or folded protein with known states** → AlphaFold-perturbation cluster; **equilibrium ensemble needed fast** → generative emulators (BioEmu lineage); **disordered regions dominate** → IDP track; **kinetics and transition paths** → enhanced-sampling cluster or Gen-COMPAS; **bond-breaking chemistry** → enzyme/reactive cluster. Most entries in both sections include code or data links in the README itself — the enzyme entries in particular all ship repositories except the CYP450 analysis paper.

A pragmatic reading order within this page: start with the two 2025/2026 survey-style entries embedded in the protein section — "Learning Structure, Energy, and Dynamics: A Survey of Artificial Intelligence for Protein Dynamics" and "Generation of protein dynamics by machine learning" (Janson & Feig) — to get the field's own taxonomy, then descend into the family clusters matching your use case.

| Your Goal | Start With | Follow Up In |
|---|---|---|
| Quick multi-state prediction | AF_Cluster / AFsample2 | [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) |
| Fast equilibrium ensembles | BioEmu / trFlow | [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) |
| IDP ensembles | idpgan / STARLING | [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) |
| Transition kinetics | af2rave / MaxEntVAMPNet | [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning) |
| Enzyme catalysis modeling | Enerzyme / pdb2reaction | [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) |
| Protein-scale simulation runs | AMARO | [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks) |

Sources: [README.md](/README.md#L4179-L4181), [README.md](/README.md#L4279-L4281), [README.md](/README.md#L3975-L4607)

## Where to Go Next

Once you've extracted what this page offers, the natural progression within the catalog continues through the molecule-type domains: [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics) mirrors this page's structure for nucleic acids, and [Biomolecular Complexes & Interactions](27-biomolecular-complexes-and-interactions) extends protein dynamics into ligand-, protein-, and nucleic-acid-bound states — several entries in that neighboring section (e.g., BioEmu, the memory-kernel collective-variable networks) originated here. If you arrived at this page from the foundations track, [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) supplies the simulation theory that the enhanced-sampling entries in this section presuppose, and [Reviews & Survey Literature](4-reviews-and-survey-literature) holds the field-level surveys (including the "Beyond AlphaFold" and allosteric-revolution reviews) that contextualize everything curated here.
