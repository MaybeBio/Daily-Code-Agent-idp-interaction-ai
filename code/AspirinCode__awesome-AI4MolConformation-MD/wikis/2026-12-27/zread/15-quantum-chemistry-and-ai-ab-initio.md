

This page documents the **Quantum Chemistry & AI-Ab Initio** catalog entry — the fourth and final stop in the *Machine-Learned Potentials* deep-dive track. It curates the README's four quantum-chemistry subsections: `Theoretical Chemistry` (L2367), `QuantumChem` (L2396), `Ab Initio` (L2479), and `AI-QuantumChem` (L2668), together comprising roughly **107 entries** spanning foundational theory, production electronic-structure software, first-principles methodology, and the machine-learning surrogates that replace or accelerate them. Unlike the preceding pages, which target learned potential-energy surfaces and their simulation mechanics, this page curates the **electronic structure layer itself** — wavefunctions, electron densities, Hamiltonians, exchange-correlation functionals — and the AI systems trained to reproduce them at quantum-chemical fidelity.

Sources: [README.md](/README.md#L2367-L2396), [README.md](/README.md#L2479-L2479), [README.md](/README.md#L2668-L2668)

## Architectural Position in the Catalog

The page terminates the *Machine-Learned Potentials* track, and its placement is deliberate: it provides the **quantum-mechanical ground truth** that the three preceding pages consume. [Neural Network Potentials](12-neural-network-potentials) (Page 12) learns PES surrogates from electronic-structure labels; [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) (Page 13) extends them to bond breaking; [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) (Page 14) deploys them in alchemical workflows. This page is where those labels originate — and where the frontier is pushing ML to **replace the DFT/QMC engines themselves** rather than merely imitate their outputs. The catalog boundary is clean: page 15's scope begins at `### Theoretical Chemistry` (L2367); the adjacent `### Solvent Potential` section (L2336) belongs to Page 14's domain.

```mermaid
flowchart TD
    subgraph Track["Machine-Learned Potentials track"]
        P12["Page 12: Neural Network Potentials"]
        P13["Page 13: Reactive Potentials and Force Fields"]
        P14["Page 14: Free Energy Perturbation Methods"]
        P15["Page 15: Quantum Chemistry and AI-Ab Initio"]
    end
    P12 -->|"consumes QC labels from"| P15
    P13 -->|"consumes QC labels from"| P15
    P14 -->|"deploys learned potentials"| P15
    P15 --> P16["Pages 16-22: Generative Conformation Modeling"]
    P15 --> P23["Pages 23-28: Molecule-Type Application Domains"]
```

Sources: [README.md](/README.md#L21-L23), [README.md](/README.md#L2336-L2367)

## The Four-Section Taxonomy

The README partitions this domain along a **conceptual pipeline**: theory → software → first-principles method → ML surrogate. Each section has a distinct entry archetype, and the ordering is meaningful for readers constructing a mental model of the field. `Theoretical Chemistry` holds three conceptual reframings; `QuantumChem` is the only section that curates **runnable software** rather than papers; `Ab Initio` blends pure electronic-structure methodology with ML-accelerated ab initio dynamics; `AI-QuantumChem` is the densest cluster, cataloging ML surrogates target-by-target.

| README section | Anchor | Lines | Verified entries | Content archetype |
|---|---|---|---|---|
| Theoretical Chemistry | `#theoretical-chemistry` | L2367–L2395 | 3 | Conceptual reframings; agentic computational-chemistry frameworks |
| QuantumChem | `#quantumchem` | L2396–L2477 | 19 (5 tools + 14 papers) | Production QC packages, GPU acceleration, DFT functionals, QC datasets |
| Ab Initio | `#ab-initio` | L2479–L2667 | ~42 | Wavefunction/DFT methodology; ML-accelerated ab initio MD |
| AI-QuantumChem | `#ai-quantumchem` | L2668–L2850 | ~43 | ML surrogates: densities, Hamiltonians, XC functionals, charges, agents |

> [!TIP]
> Read the four sections in catalog order, not in the order you browse. The pipeline is directional: `QuantumChem` software generates the ground-truth labels that `Ab Initio` methodology validates, which `AI-QuantumChem` surrogates then amortize. Reading the surrogate papers first inverts the dependency chain and obscures why each ML target (density vs. Hamiltonian vs. XC) was chosen.

Sources: [README.md](/README.md#L2367-L2395), [README.md](/README.md#L2396-L2477), [README.md](/README.md#L2479-L2667), [README.md](/README.md#L2668-L2850)

## Theoretical Chemistry: Foundational Reframings

The smallest section (three entries, all tagged 2026) anchors the page conceptually. **How Atoms Interact Within Molecules** (Kabylda, Esders, Tkatchenko et al., arXiv:2605.28960) addresses the atomic-interaction primitives underlying ML potentials; **A New Paradigm for Computational Chemistry** (Husistein & Reiher, arXiv:2604.01360) argues for restructuring the discipline's methodology; and **ChemGraph as an agentic framework for computational chemistry workflows** (Pham, Tanikanti & Keçeli, *Commun. Chem.* 2026) supplies an executable counterpart — an Argonne-maintained agentic orchestration layer ([argonne-lcf/ChemGraph](https://github.com/argonne-lcf/ChemGraph)) that foreshadows the agent-driven systems catalogued on [LLM & Agent-Driven Molecular Dynamics](22-llm-and-agent-driven-molecular-dynamics).

Sources: [README.md](/README.md#L2367-L2386)

## QuantumChem: The Electronic-Structure Toolchain

This is the page's **infrastructure section**. It opens with a five-tool inventory of canonical open-source quantum-chemistry packages, then catalogs 2025–2026 research on accelerating them. The acceleration theme is pronounced and hardware-driven: GPU-analytic Hartree–Fock gradients, GenerativeQC as a generative GPU-accelerated QC program, xTBloom's GPU batching for high-throughput GFN-xTB, the JIT-compiled Gaussian-basis PyFock for CPU/GPU, and ARES, a plane-wave DFT code written in Rust.

| Tool | Curated description | Reference |
|---|---|---|
| PSI4 | Open-source quantum chemistry — an electronic structure package in C++ driven by Python | L2403 |
| PySCF | Python module for quantum chemistry | L2404 |
| gpu4pyscf | Plugin to use Nvidia GPU in the PySCF package | L2405 |
| PyFock | Efficient, fully parallelized pure-Python DFT code with GPU acceleration | L2406 |
| Auto-QChem | Automated workflow for generation and storage of DFT calculations for organic molecules | L2407 |

Beyond tooling, the section covers **functional and dataset work** with direct downstream relevance for biomolecular modelers: the PpF density functional fine-tuned for noncovalent interactions of protein and peptide residues, the BOS-TMC dataset of DFT properties for 159k transition-metal complexes, PrimaDORAC's web interface for rapid GAFF2 parameter assignment with ABCG2 charge models (a QC→force-field bridge), and a quantum-mechanical framework targeting million-atom-scale biological systems.

Sources: [README.md](/README.md#L2403-L2407), [README.md](/README.md#L2415-L2469)

## Ab Initio: First-Principles Methods Meet Accelerated Dynamics

The `Ab Initio` section (L2479–L2667) splits into two interleaved clusters. The **pure methodology** cluster tracks wavefunction-level innovation: transferable deep quantum Monte Carlo for excited-state potential energy surfaces ([deepqmc](https://github.com/deepqmc/deepqmc)), the OneQMC **wavefunction foundation model** describing chemical bond breaking ([microsoft/oneqmc](https://github.com/microsoft/oneqmc)), tensor-hypercontraction acceleration of HF/DFT, the g-xTB tight-binding method covering all elements H–Lr ([grimme-lab/g-xtb](https://github.com/grimme-lab/g-xtb)), neural-network solutions to large-scale electronic structure, and ML-accelerated transition-state optimization via analytical ab initio Hessians.

The **ML-accelerated dynamics** cluster is what connects this page to the rest of the catalog: ViSNet-PIMA for ab initio biomolecular calculation at scale (published in *Nat. Mach. Intell.*, code on the AI2BMD tree), GMFCC-UMA's fragment-based framework for ab initio-quality protein energies, ab initio machine-learning simulation of calcium carbonate from solution to solid state, ab initio melting properties of water and ice, and a unified ML framework for ab initio multiscale modeling of liquids. This is where quantum-chemical accuracy is transported into condensed-phase and biomolecular regimes.

```mermaid
flowchart LR
    SW["QuantumChem software: PSI4, PySCF, gpu4pyscf"] -->|"ground-truth energies, forces, densities"| AB["Ab Initio section: QMC, DFT, g-xTB, OneQMC"]
    AB -->|"training labels"| UP["Universal and fragment ML potentials: ViSNet-PIMA, GMFCC-UMA"]
    UP -->|"simulations"| BIO["Biomolecular and materials dynamics: Page 23-28 domains"]
```

Sources: [README.md](/README.md#L2486-L2560), [README.md](/README.md#L2560-L2656)

## AI-QuantumChem: ML Surrogates for the Electronic Ground State

The densest section (L2668–L2850) catalogs machine learning applied **directly to electronic-structure quantities** rather than to energies and forces. Its entries organize cleanly by prediction target, a taxonomy worth internalizing before choosing what to read or build:

| ML target | Representative entries | Notable code artifacts |
|---|---|---|
| Electron density | mala for plane-wave SCF (2026); SALTED symmetry-adapted densities (2026); EdenGNN universal charge density (2026); general-purpose electron density model (2026) | mala-project/mala; rubenlee11/EdenGNN |
| Hamiltonian prediction | DL Hamiltonians generalized to plane-wave DFT (2026); Hamster.jl physics-informed optoelectronics (2026); equivariant flow matching for DFT Hamiltonians (2025) | TheoFEM-TUM/Hamster.jl |
| XC functional | skala scalable XC with deep learning (2026); scientific knowledge in NN density functionals (2026); differentiable DFT review (2026) | microsoft/skala |
| Charges & electrostatics | QUICK GPU ESP/RESP (2026); nagl-mbis GNN charge model (2025); MACE-POLAR-1 polarizable foundation model (2026) | merzlab/QUICK; cole-group/nagl-mbis |
| Semiempirical NN surrogates | NN-xTB — DFT accuracy at semiempirical speed (2026); EquiDTB equivariant DFTB (2026) | Yufan121/NN-xTB; lmedranos/EquiDTB |
| Agents & LLM | LLM-guided test-time discovery of QC approximation algorithms (2026); QCBench LLM evaluation (2026); autosella LLM-discovered relaxation optimizers (2026) | vdeshchenya/autosella; jiaqingxie/QCBench |
| Datasets | qcMol — 1.2M molecules with DFT annotations (2026); Open-Shell Organic Systems CCSD(T)/CBS database (2026) | GHUSER-haoyu/qcMol |

Two structural observations for advanced readers. First, the recurring engineering motif is **bypassing self-consistency**: density models trained to skip SCF (mala, Transformer-inspired density architectures), Hamiltonian predictors that skip diagonalization, and amortized DFT with self-refining training. Second, the agent/LLM cluster is not decorative — it includes benchmark infrastructure (QCBench) and algorithm-discovery systems (LLM-guided test-time search, autosella), giving it concrete overlap with [LLM & Agent-Driven Molecular Dynamics](22-llm-and-agent-driven-molecular-dynamics).

```mermaid
flowchart TD
    GEOM["3D molecular geometry"] --> DENS["Electron density"]
    GEOM --> HAM["Hamiltonian matrix"]
    GEOM --> CHG["Partial charges"]
    DENS --> A["SCF-free electronic structure"]
    HAM --> B["Diagonalization-free property prediction"]
    CHG --> C["Electrostatics for classical force fields"]
    XC["XC functional learning"] --> D["Higher-accuracy DFT"]
    QMC["Neural QMC wavefunctions"] --> E["Accurate bond breaking"]
```

> [!TIP]
> Several entries in this section are explicitly **bridge papers** to the adjacent pages: ViSNet-PIMA and NN-xTB transport quantum-chemical fidelity into dynamics-scale simulation, and byteff2 bridges quantum mechanics to liquid properties via a universal organic force field. If your goal is AI-driven MD rather than electronic structure per se, start from these bridges and work backward into the density/Hamiltonian literature only as needed.

Sources: [README.md](/README.md#L2674-L2780), [README.md](/README.md#L2782-L2844)

## Cross-Listing and Duplicates: A Navigation Hazard

Because the `Ab Initio`/`AI-QuantumChem` boundary is conceptual rather than mechanical, the README exhibits a **systematic cross-listing pattern** — and some intra-section duplication. For citation work, treat the occurrences below as the same work; for structure analysis, treat cross-listed entries as signals of bridge relevance.

| Entry | Occurrences | Pattern |
|---|---|---|
| ViSNet-PIMA | Ab Initio L2486, L2538; AI-QuantumChem L2678 | Cross-listed bridge (journal + bioRxiv) |
| An ab initio foundation model of wavefunctions (OneQMC) | Ab Initio L2506, L2598 | Preprint/journal pair, undeduplicated |
| Accurate and scalable exchange-correlation (skala) | Ab Initio L2618 (2025); AI-QuantumChem L2798 (2026) | arXiv version drift across sections |
| ChemRefine | Ab Initio L2562; AI-QuantumChem L2842 | Cross-listing |
| Highly accurate first-principles models | Ab Initio L2490; AI-QuantumChem L2690 | Cross-listing |
| DREAMS (agentic materials simulation) | Ab Initio L2574, L2582 | Intra-section duplicate |
| Transformer-inspired electron densities | AI-QuantumChem L2698, L2706 | Intra-section duplicate |
| EquiDTB | Ab Initio L2642 (2025); AI-QuantumChem L2734 (2026) | ChemRxiv/journal version pair |

Entry schema is consistent throughout: a bolded title with a bracketed year, an author line, a DOI/publisher link, and optional `| code | data | web | Zenodo` suffixes — the pattern illustrated by the PyFock entry at L2455–L2457. Expect [2026] stamps to dominate this page's four sections, consistent with the list's rolling-update posture ("Updating ...", L10).

Sources: [README.md](/README.md#L2455-L2457), [README.md](/README.md#L2486-L2506), [README.md](/README.md#L2562-L2618), [README.md](/README.md#L2690-L2842)

## Recommended Reading Path

For a developer entering through this page, the highest-yield sequence is: orient with [Navigating the Curated List](2-navigating-the-curated-list), ground the evaluation landscape in [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages), then work the Machine-Learned Potentials track in order — [Neural Network Potentials](12-neural-network-potentials) → [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) → [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) → this page — before crossing into the generative track via [GNN & Transformer Backbones](18-gnn-and-transformer-backbones) and closing with [LLM & Agent-Driven Molecular Dynamics](22-llm-and-agent-driven-molecular-dynamics), where the ChemGraph/DREAMS agentic systems reappear in their full context.
