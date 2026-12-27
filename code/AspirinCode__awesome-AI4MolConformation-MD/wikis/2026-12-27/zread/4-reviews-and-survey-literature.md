

This page documents the **Reviews** section of the [awesome-AI4MolConformation-MD](https://github.com/AspirinCode/awesome-AI4MolConformation-MD) repository — a hand-curated collection of 30 unique survey papers (32 listed entries, two of which are exact duplicates) covering the intersection of **generative AI, deep learning, and molecular dynamics** for small molecules, RNA, peptides, proteins, enzymes, antibodies, and protein–protein interactions. For a beginner, this section is the "map before the territory": each survey compresses years of primary literature into a readable narrative, letting you understand the field's vocabulary and landscape before touching any specific tool or dataset. The repository itself signals this intent by listing *Reviews* as the very first item in its menu grid.

Sources: [README.md](README.md#L1-L10), [README.md](README.md#L47-L183), [README.md](README.md#L13-L28)

![Protein Space and Conformations](https://github.com/AspirinCode/awesome-AI4MolConformation-MD/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](README.md#L7)

## Why Start Here: The Beginner's Case for Surveys

The repository organizes knowledge method-first (methods menu) and molecule-type-second (dynamics menu), with `Reviews` anchoring the first cell of the primary menu table. Reading surveys first gives you three concrete advantages: you learn the **standard terminology** (conformational ensembles, force fields, enhanced sampling) without implementation noise; you see which methods are **mature versus emerging** through publication-year clustering (2023 → 2026); and you acquire the citation trail needed to evaluate the specialized tools listed deeper in the catalog. Note that the section header is deliberately kept lean — a bare `## Reviews` heading with no preamble — meaning all curation signal lives in the entries themselves.

Sources: [README.md](README.md#L13-L28), [README.md](README.md#L47-L55)

## Anatomy of a Catalog Entry

Every entry follows a strict four-line Markdown pattern, which makes the list machine-parseable and easy to scan. Understanding this anatomy lets you triage papers quickly: the **year tag** tells you recency, the **author line** helps you spot research groups to follow, and the **venue link** is a resolvable DOI or arXiv identifier — there are no dead or placeholder links in this section.

| Field | Example from the repository | What it tells you |
| :--- | :--- | :--- |
| Title (bold, bulleted) | `* **Good Practices for Molecular Dynamics Simulations in the Era of FAIR Data** [2026]` | Topic + publication year target |
| Author line | `A. Hospital, M. Wieczór, S. Aci-Sèche, et al.` | Research groups worth following |
| Venue + DOI link | `[Wiley Interdiscip. Rev. Comput. Mol. Sci.(2026)](https://doi.org/10.1002/wcms.70100)` | Where the peer-reviewed record lives |
| Preprint variant | `[arXiv:2509.04291 (2025)](https://doi.org/10.48550/arXiv.2509.04291)` | Not yet journal-published; cite the arXiv ID |

Sources: [README.md](README.md#L55-L57), [README.md](README.md#L99-L101)

> [!TIP]
> Two entries appear twice verbatim: "Simulations of Protein Structure and Dynamics Beyond AlphaFold" (lines 59–65) and "Generation of protein dynamics by machine learning" (lines 107–117). If you are scripting over this list, deduplicate on the DOI string before processing — the plain-text titles match exactly, so a line-diff alone will not catch them.

## Thematic Map of the Collection

The Reviews section is stored as a **flat bullet list** — the repository imposes no sub-groupings. The diagram below is an analytical overlay (not repository structure) that clusters all 30 unique works into eight themes by their titles and venues. Each theme connects directly to a deeper catalog page, which is why this section functions as the on-ramp for the entire Deep Dive branch.

Sources: [README.md](README.md#L47-L183)

```mermaid
graph TD
    R["Reviews section<br/>30 unique surveys · 2023–2026"] --> A["Post-AlphaFold<br/>protein dynamics"]
    R --> B["ML potentials &<br/>quantum chemistry"]
    R --> C["Enhanced sampling &<br/>generative frameworks"]
    R --> D["FAIR data &<br/>simulation practice"]
    R --> E["Graph & network<br/>methods"]
    R --> F["Drug discovery,<br/>interactions & allostery"]
    R --> G["Intrinsically disordered<br/>proteins"]
    R --> H["Coarse-grained<br/>modeling"]
```

Sources: [README.md](README.md#L47-L183)

### Theme A — Post-AlphaFold: From Static Structure to Dynamics

This is the **largest and most beginner-relevant cluster**. Its shared narrative: AlphaFold-class models solved single-structure prediction, so the frontier has moved to sampling *ensembles* — the many conformations a protein actually adopts. Seven surveys trace this shift chronologically from 2023 to 2026, making it the ideal first reading track.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [Machine Learning Generation of Dynamic Protein Conformational Ensembles](https://doi.org/10.3390/molecules28104047) | 2023 | Molecules | Earliest framing of the ensemble-generation problem |
| [From sequence to protein structure and conformational dynamics with AI/ML](https://doi.org/10.1063/4.0000765) | 2025 | Struct. Dyn. | Sequence → structure → dynamics pipeline overview |
| [Beyond static structures: protein dynamics in the post-AlphaFold era](https://doi.org/10.1093/bib/bbaf340) | 2025 | Brief. Bioinform. | Explicit "post-AlphaFold" narrative arc |
| [Generation of protein dynamics by machine learning](https://doi.org/10.1016/j.sbi.2025.103115) | 2025 | Curr. Opin. Struct. Biol. | Feig-group perspective on ML-driven dynamics |
| [Generative AI for conformational diversity and evolutionary adaptation](https://doi.org/10.1016/j.sbi.2025.103135) | 2025 | Curr. Opin. Struct. Biol. | Links conformational sampling to evolution |
| [From static structures to conformational ensembles: AI for protein sampling](https://doi.org/10.1016/j.sbi.2026.103438) | 2026 | Curr. Opin. Struct. Biol. | Clementi-group state of the art |
| [Simulations of Protein Structure and Dynamics Beyond AlphaFold](https://doi.org/10.1002/wcms.70091) | 2026 | WIREs Comput. Mol. Sci. | Structure-to-function synthesis (Sugita, Perez groups) |

Sources: [README.md](README.md#L59-L61), [README.md](README.md#L67-L69), [README.md](README.md#L103-L109), [README.md](README.md#L119-L125), [README.md](README.md#L179-L181)

### Theme B — Machine-Learned Potentials & Quantum Chemistry

These surveys cover the **physics engine** side of AI4MD: neural network potentials (NNPs) that replace expensive quantum-chemistry calculations. The venues span materials science, catalysis, and quantum chemistry journals, signaling that this technique is cross-disciplinary. The headline 2026 survey even asks directly whether the replacement is a "revolution or evolution" — a good critical-thinking entry point.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [An overview about neural networks potentials in MD simulation](https://doi.org/10.1002/qua.27389) | 2024 | Int. J. Quantum Chem. | Gentlest NNP introduction in the list |
| [Application of ML interatomic potentials in heterogeneous catalysis](https://doi.org/10.1016/j.jcat.2025.116202) | 2025 | J. Catal. | Domain application of MLIPs |
| [The evolution of ML potentials for molecules, reactions and materials](https://doi.org/10.1039/D5CS00104H) | 2025 | Chem. Soc. Rev. | Historical arc across three application domains |
| [A critical review of ML interatomic potentials and Hamiltonian](https://doi.org/10.20517/jmi.2025.17) | 2025 | J. Mater. Inf. | Hamiltonian-based variants, critical stance |
| [GPU-accelerated quantum simulation for biology and drug discovery](https://doi.org/10.1093/bib/bbag629) | 2026 | Brief. Bioinform. | Hardware/algorithms/platform landscape |
| [Replacing Quantum Chemistry With MLIPs: Revolution or Evolution?](https://doi.org/10.1021/acscentsci.6c00615) | 2026 | ACS Cent. Sci. | Debate-style framing of the field |

Sources: [README.md](README.md#L71-L73), [README.md](README.md#L87-L89), [README.md](README.md#L111-L113), [README.md](README.md#L127-L133), [README.md](README.md#L171-L173)

### Theme C — Enhanced Sampling & Generative Frameworks

Where Theme B covers *what forces move atoms*, this cluster covers *how to explore conformational space efficiently* — combining classical enhanced-sampling algorithms with modern generative models (VAE, diffusion, flow). The comparison-style surveys here are especially valuable because they evaluate multiple frameworks against shared criteria rather than advocating one method.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [Artificial Intelligence Enhanced Molecular Simulations](https://doi.org/10.1021/acs.jctc.3c00214) | 2023 | J. Chem. Theory Comput. | Broad AI+MD landmark survey |
| [Recent advances in protein conformation sampling: ML + molecular simulation](https://iopscience.iop.org/article/10.1088/1674-1056/ad1a92) | 2024 | Chin. Phys. B | Hybrid ML/physics sampling methods |
| [A comparison of probabilistic generative frameworks for molecular simulations](https://doi.org/10.1063/5.0249683) | 2025 | J. Chem. Phys. | Head-to-head framework comparison |
| [Enhanced Sampling in the Age of Machine Learning: Algorithms and Applications](https://doi.org/10.48550/arXiv.2509.04291) | 2025 | arXiv (preprint) | Most complete enhanced-sampling/ML map |

Sources: [README.md](README.md#L99-L101), [README.md](README.md#L139-L141), [README.md](README.md#L159-L161), [README.md](README.md#L175-L177)

### Theme D — Simulation Practice, Software & FAIR Data

A pragmatic cluster about **how simulations should be run, shared, and reproduced**. Two entries form a FAIR-data pair (a 2024 position preprint and a 2026 best-practices review), while the software survey provides infrastructure context. Beginners should read one of these before running their first production simulation — reproducibility conventions are cheaper to adopt early than retrofit.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [The need to implement FAIR principles in biomolecular simulations](https://arxiv.org/abs/2407.16584) | 2024 | arXiv (position paper) | Why data sharing standards matter |
| [Recent Advances in Simulation Software and Force Fields](https://doi.org/10.1021/acs.jpcb.4c06231) | 2024 | J. Phys. Chem. B | Tooling landscape in theoretical chemistry |
| [Merging Physical Models, Experiments, and AI for Multiscale Complexity](https://doi.org/10.1021/acs.jpclett.5c00652) | 2025 | J. Phys. Chem. Lett. | Combining simulation with experiment |
| [Good Practices for Molecular Dynamics Simulations in the Era of FAIR Data](https://doi.org/10.1002/wcms.70100) | 2026 | WIREs Comput. Mol. Sci. | Concrete best-practices checklist |

Sources: [README.md](README.md#L55-L57), [README.md](README.md#L135-L137), [README.md](README.md#L147-L149), [README.md](README.md#L167-L169)

### Theme E — Graph & Network Methods

A compact two-paper pair tracing the same research thread (the Palermo group) across two years: first **graph theory** as an analysis lens for trajectories, then **graph neural networks** as the simulation method itself. Reading them in publication order shows how an analysis technique matures into a modeling technique.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [Graph theory approaches for molecular dynamics simulations](https://doi.org/10.1017/S0033583524000143) | 2024 | Q. Rev. Biophys. | Networks as trajectory-analysis lens |
| [Graph neural networks for molecular dynamics simulations](https://doi.org/10.1016/j.sbi.2026.103238) | 2026 | Curr. Opin. Struct. Biol. | GNNs as learned MD backbones |

Sources: [README.md](README.md#L95-L97), [README.md](README.md#L151-L153)

### Theme F — Drug Discovery, Interactions & Allostery

This cluster orients AI4MD toward **application**: predicting how biomolecules interact, how binding free energies drive drug design, and how allostery turns static structures into therapeutic targets. The T4 lysozyme benchmark entry stands out — it is a primary research paper sitting in a survey list, useful precisely because it benchmarks generative AI *against* physics-based simulation on one well-studied protein.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [Alchemical Transformations and Beyond: Free Energy Calculations in Drug Discovery](https://doi.org/10.1021/acs.jcim.4c01024) | 2024 | J. Chem. Inf. Model. | Free-energy methods in real pipelines |
| [Benchmarking Generative AI vs Physics-Based Simulation (T4 Lysozyme)](https://doi.org/10.1021/acs.jcim.6c02044) | 2026 | J. Chem. Inf. Model. | Direct AI-vs-physics comparison on one target |
| [The Allosteric Revolution: static structures → ensembles → therapeutics](https://doi.org/10.1016/j.jmb.2026.169985) | 2026 | J. Mol. Biol. | Ensemble thinking applied to drug targets |
| [Predicting Biomolecular Interactions in the Next Decade: physics meets AI](https://doi.org/10.1021/acs.jpclett.6c01412) | 2026 | J. Phys. Chem. Lett. | Forward-looking methods roadmap |

Sources: [README.md](README.md#L75-L77), [README.md](README.md#L79-L85), [README.md](README.md#L163-L165)

### Theme G — Intrinsically Disordered Proteins (IDPs)

IDPs lack a single stable structure, making them the hardest and most philosophically interesting target for conformational sampling. The two surveys bracket the problem: a 2024 deep-learning perspective and a 2026 *Nature Methods* roadmap toward a unified ensemble-determination framework.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [Deep learning for intrinsically disordered proteins](https://doi.org/10.1016/j.sbi.2024.102950) | 2024 | Curr. Opin. Struct. Biol. | DL predictions → conformational ensembles |
| [Toward a unified framework for conformational ensembles of disordered proteins](https://doi.org/10.1038/s41592-026-03003-2) | 2026 | Nat. Methods | Community-standardization roadmap |

Sources: [README.md](README.md#L91-L93), [README.md](README.md#L155-L157)

### Theme H — Coarse-Grained Modeling

A single 2025 preprint survey covering machine-learning-augmented coarse-grained potentials — the technique for trading atomic detail for simulation speed. It is the thematic bridge from this Reviews page into the catalog's coarse-grained resources.

| Survey | Year | Venue | Beginner takeaway |
| :--- | :--- | :--- | :--- |
| [Recent Advances in ML and Coarse-Grained Potentials for Biomolecular Simulations](https://doi.org/10.26434/chemrxiv-2025-vxjlk) | 2025 | ChemRxiv (preprint) | ML × coarse-graining survey |

Sources: [README.md](README.md#L143-L145)

> [!TIP]
> Link formats are not uniform in this section: journal-published entries use `doi.org/10.…` URLs, preprints use either `doi.org/10.48550/arXiv…` (line 99–101) or bare `arxiv.org/abs…` URLs (line 167–169). When verifying links programmatically, normalize both patterns before checking for dead links.

## A Suggested Beginner Reading Path

Thirty surveys is too many to read linearly, so here is a three-stage funnel that spends your attention where it compounds. **Stage 1** builds a vocabulary foundation with the broadest 2023 survey; **Stage 2** adds the post-AlphaFold narrative plus a framework comparison; **Stage 3** exits into the specialized catalog pages where individual methods get full treatment.

```mermaid
flowchart LR
    S["Stage 1<br/>AI Enhanced Molecular Simulations<br/>JCTC 2023"] --> O["Stage 2a<br/>Beyond AlphaFold<br/>WIREs 2026"]
    O --> G["Stage 2b<br/>Comparison of probabilistic<br/>generative frameworks · JCP 2025"]
    G --> P{"Stage 3<br/>Pick a track"}
    P -->|"force fields"| NNP["Neural Network Potentials<br/>(page 12)"]
    P -->|"generative models"| DIF["Diffusion & Score-Based Models<br/>(page 19)"]
    P -->|"practice & data"| DBP["Datasets & Benchmark Packages<br/>(page 5)"]
```

Sources: [README.md](README.md#L175-L177), [README.md](README.md#L59-L61), [README.md](README.md#L139-L141)

The exit targets above map exactly to the repository's downstream sections. Theme A readers should continue to [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling); Theme B readers to [Neural Network Potentials](12-neural-network-potentials) and [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio); Theme C readers to [Diffusion & Score-Based Models](19-diffusion-and-score-based-models) and [Flow-Based & Flow Matching Models](20-flow-based-and-flow-matching-models); Theme D readers to [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) and [MD Engines & Frameworks](8-md-engines-and-frameworks); Theme G readers to [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics) and [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics).

Sources: [README.md](README.md#L13-L28)

## Data Hygiene Notes for Careful Readers

Three verifiable properties of this section matter if you plan to automate over it or cite it precisely. **First**, the section contains exactly two duplicated entries, both copy-paste artifacts of the same paper with identical titles, authors, and DOIs ([README.md](README.md#L59-L65) and [README.md](README.md#L107-L117)). **Second**, the year tags run from 2023 through 2026 — the 2026 entries already carry journal-of-record DOIs, so year labels reflect the publication year the venue assigns, not a placeholder. **Third**, the repository is marked "Updating ..." at the top, and the Reviews section currently holds no entries beyond the bullet list itself — there are no sub-headers, annotations, or code links inside it, unlike the Datasets section which follows immediately after with inline `| data |` repository links.

Sources: [README.md](README.md#L59-L65), [README.md](README.md#L107-L117), [README.md](README.md#L10), [README.md](README.md#L187-L198)

## Where This Page Fits in the Catalog

The Reviews section is the only part of the repository that surveys the *whole* field rather than one method family, which is why it anchors the **Foundations & Background** subgroup of the Deep Dive branch. After working through the surveys here, the canonical progression is to ground the vocabulary in concrete artifacts: datasets first, then physics, then software, then methods.

| Catalog page | Relationship to Reviews |
| :--- | :--- |
| [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) | Surveys name the benchmarks; this page gives you the actual repositories |
| [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) | Turns survey vocabulary into physical first principles |
| [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields) | The pre-ML baseline that Theme B surveys position against |
| [Neural Network Potentials](12-neural-network-potentials) | The primary-research layer beneath Theme B surveys |
| [AlphaFold-Based Conformation Sampling](16-alphafold-based-conformation-sampling) | The primary-research layer beneath Theme A surveys |
