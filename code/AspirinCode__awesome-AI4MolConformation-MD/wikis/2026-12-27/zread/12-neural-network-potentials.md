

This page is the deep-dive index into the **Machine-Learned Potentials** cluster of the `awesome-AI4MolConformation-MD` catalog. It maps a single, densely curated section of the repository's README — `### Neural Network Potentials`, spanning lines 1186–2058 — into a navigable knowledge structure for advanced developers building simulation infrastructure. The section is literature-first: each entry is a citation block containing title, year tag, venue DOI/arXiv link, and frequently an associated code or data link. Unlike the adjacent "Neural Molecular Force Fields" section (hybrid/ML-augmented classical force fields) or "Neural Reactive Potential" (bond-breaking chemistry), this section concentrates on **standalone neural network potentials (NNPs) and machine-learned interatomic potentials (MLIPs)** for near-equilibrium atomistic simulation — the models you would plug into an MD engine to replace or accelerate a quantum-mechanical potential energy surface.

Sources: [README.md](README.md#L1186-L2058), [README.md](README.md#L21)

## Section Boundaries and Positioning

The section is one of 28 menu entries in the catalog's first table, positioned deliberately between two closely related sections. Its upper boundary abuts "Neural Molecular Force Fields" (which ends around line 626, just before `### MD Engines-Frameworks` at line 630), and its lower boundary is `### Neural Reactive Potential` at line 2059. This three-way split encodes a physical distinction: NNPs for stable potential energy surfaces, reactive NNPs for reactions and open-shell chemistry, and force-field-enhanced/hybrid models that retain classical MM terms. Entries are ordered newest-first (2026 entries at the top, foundational 2018–2021 work at the bottom), so scanning downward traverses the field's history in reverse.

Sources: [README.md](README.md#L1186-L2058), [README.md](README.md#L2059-L2084), [README.md](README.md#L630-L646)

```mermaid
flowchart LR
    subgraph Catalog["Catalog: Machine-Learned Potentials cluster"]
        FF["Neural Molecular<br/>Force Fields<br/>(hybrid MM + ML)"]
        NNP["**Neural Network Potentials**<br/>L1186-L2058<br/>(YOU ARE HERE)"]
        RP["Neural Reactive Potential<br/>(bond breaking, open-shell)"]
    end
    FF ---|classical terms retained| NNP
    NNP ---|reaction coordinates,<br/>electron transfer| RP
    NNP -->|deployed via| ENG["MD Engines: GROMACS, OpenMM,<br/>DeePMD-kit, SevenNet"]
    NNP -->|evaluated by| BM["Benchmarks & UQ:<br/>mlipbenchmarks, PROBE, MLIP Detective"]
    RP -->|shares training data| BM
```

The diagram above shows the section's dual role: it is both a **curated reading list** and an implicit **dependency map** — nearly every downstream capability in the catalog (free energy methods, generative sampling, application domains) consumes a potential trained or surveyed here.

Sources: [README.md](README.md#L1186-L2058), [README.md](README.md#L2162-L2230)

## Thematic Taxonomy of the Curated Literature

Reading the ~150 entries as a corpus rather than a flat list, six recurring engineering themes emerge. First, **architecture innovation**: equivariant message-passing designs such as NequIP's E(3)-equivariant GNNs (L2034–2036), tensor-product-free equivariant potentials (L1222–1224), Cartesian atomic moment potentials (L1938–1940), and node-equivariant message passing (L1578–1580), alongside the foundational "Four Generations of High-Dimensional Neural Network Potentials" review by Behler that anchors the lineage (L2042–2044). Second, **universal/foundation models**: AIMNet2 for neutral, charged, and elemental-organic chemistry (L1818–1820), Meta's UMA family of universal atom models (L1726–1728), Orb-v3 for simulation at scale (L1858–1864), PET-MAD (L1850–1852), So3LR pretrained potentials with universal pairwise force fields (L1990–1992), Egret-1 for bioorganic simulation (L1814–1816), GRACE-OFF for organic liquids (L1330–1332), AceFF for small molecules (L1550–1552), and PENNe targeting quantum-mechanical accuracy at biomolecular scale (L1218–1220).

Sources: [README.md](README.md#L2034-L2044), [README.md](README.md#L1814-L1864), [README.md](README.md#L1218-L1236)

The third theme is **physical fidelity extensions** beyond bare energy/force fitting: charge-aware modeling via CHGNet (L2026–2028) and electron attach/detach learning (L2038–2040), spin and charge consistency limits (L1210–1212), long-range electrostatic design spaces (L1530–1532), dielectric response of short- vs. long-range models (L1310–1312), and inferred electrical response (L1870–1872). The fourth is **training methodology**: active-learning-driven generation like DP-GEN (L2046–2048) and nanosecond-scale NNP generators (L1854–1856), multi-fidelity learning combining low-level forces with high-level energies (L1810–1812), transfer learning across elements (L1714–1716), continual learning for enzymatic reactions (L1906–1908), Hessian-inclusive training data questions (L1890–1892), and dataset quality work such as UPET high-information datasets (L1262–1264). The fifth is **trust and robustness**: uncertainty quantification for foundation models (L1802–1804), evidential deep learning (L1594–1596), uncertainty-biased MD for uniform accuracy (L1958–1960), online test-time adaptation (L1954–1956), extrapolation-grade estimation in GRACE runtimes (L1282–1284), failure-mode discovery via MLIP Detective (L1342–1344), and "knowing when to trust" MLIPs (L1482–1484). The sixth is **scale and deployment**: distributed inference via DistMLIP (L1750–1752), SevenNet's scalable parallel GNN algorithm (L1966–1968), architecture-preserving fast inference (L1306–1308), and tensor-decomposition acceleration (L1706–1708).

Sources: [README.md](README.md#L2026-L2048), [README.md](README.md#L1906-L1960), [README.md](README.md#L1594-L1720), [README.md](README.md#L1282-L1348)

### Model Family Comparison

| Family | Representative entries in section | Design center | When to reach for it |
|---|---|---|---|
| Equivariant message-passing GNNs | NequIP (L2034), tensor-product-free equivariant (L1222), Cartesian atomic moments (L1938) | E(3)/SE(3) symmetry, local atomic environments | Maximum data efficiency per training configuration |
| Universal / foundation potentials | AIMNet2 (L2018), UMA (L1726), Orb-v3 (L1858), PET-MAD (L1850), So3LR (L1990) | Cross-element transferability, pretrained weights | Zero-shot screening before bespoke training |
| Charge/spin-informed potentials | CHGNet (L2026), AIMNet2-NSE lineage (L2038), electron attach/detach (L2038) | Charge distribution & magmatics as targets | Charged defects, electrochemistry, redox states |
| Domain-transferable organic/bio potentials | GRACE-OFF (L1330), AceFF (L1550), Egret-1 (L1814), AMARO (L1994) | Organic/drug-like chemical space | Biomolecular MD with QM-grade energetics |
| Specialized observable models | MACE4IR (L1234), OMNI-P2x/P3x (L1794, L1230), MLIP for electrical response (L1870) | Spectra, excited states, response properties | Property prediction beyond energy/force |

Sources: [README.md](README.md#L2034-L2044), [README.md](README.md#L2018-L2032), [README.md](README.md#L1330-L1552)

> [!TIP]
> Several entries are deliberately cross-listed across sections — for example, QuantumBind-RBFE appears in both this section (L1874–1876) and Free Energy Perturbation (L2276–2278), and "Accuracy and Efficiency Benchmarks of Pretrained Machine Learning Potentials" appears twice within this section itself (L1290–1292, L1422–1424). When conducting an exhaustive survey, grep across section boundaries rather than trusting a single section to be disjoint.

## Interaction with MD Engines and Simulation Frameworks

A distinct sub-collection of entries addresses the **binding layer between trained potentials and production MD engines** — the concern most relevant to infrastructure developers. GROMACS gains native biomolecular NNP support in "Enabling Biomolecular Simulations with Neural Network Potentials in GROMACS" with the accompanying `gmx-nnpot-tools` repository (L1302–1304). The OpenMM ecosystem is covered by NNPOP's NNP/MM acceleration plugin (L2022–2024) and the hybrid QM/MM-style electrostatic embedding approaches (L1534–1536, L1526–1528). The DeePMD ecosystem appears through DeePMD-kit v3's multiple-backend framework (L1806–1808) and the DeePMD-GNN plugin for external GNN potentials (L1878–1878). Note that the tooling proper — DeePMD-kit, TorchMD-NET, OpenMM-Torch, AI²BMD, TorchSim — is cataloged separately under the "AI4MD Engines-Frameworks" menu entry (L667–L679); this section covers the *papers and models*, that section covers the *software*.

Sources: [README.md](README.md#L1302-L1336), [README.md](README.md#L1806-L1928), [README.md](README.md#L667-L679)

| Integration path | Paper entry in this section | Code artifact | Deployment pattern |
|---|---|---|---|
| GROMACS | Enabling biomolecular NNP sims (L1302) | `gmx-nnpot-tools` | Native engine integration |
| OpenMM | NNP/MM acceleration (L2022) | `openmm/nnpops` | Plugin-defined NN forces |
| DeePMD-kit | v3 multi-backend (L1806); DeePMD-GNN (L1878) | `deepmd-kit`, `deepmd-gnn` | Backend-pluggable training + inference |
| Distributed inference | DistMLIP (L1750); SevenNet (L1966) | research repos per entry | Multi-GPU/multi-node MD |
| Kernel-level speed | Architecture-preserving inference (L1306); tensor decomposition (L1706) | `symmetrix-xl` | Drop-in accelerated forward pass |

Sources: [README.md](README.md#L1302-L1336), [README.md](README.md#L1706-L1968)

## Trust, Uncertainty, and Validation Infrastructure

The section's most operationally significant cluster for production users is its treatment of **reliability engineering for MLIPs**. The literature here converges on three complementary mechanisms: intrinsic uncertainty estimation (evidential deep learning at L1594–1596, foundation-model UQ at L1802–1804, adaptive UQ with active learning in AdaptNTK at L1346–1348), extrapolation detection at inference time (latent-space extrapolation grades built into GRACE at L1282–1284, online test-time adaptation at L1954–1956, uncertainty-biased dynamics that steer sampling toward poorly-learned regions at L1958–1960), and post-hoc failure auditing (MLIP Detective's active failure-mode discovery beyond benchmark scores at L1342–1344, PROBE's trust framework at L1482–1484). This is complemented by a strong benchmarking presence: standardized benchmarks for pretrained MLIPs (`mlipbenchmarks`, L1290–L1292), universal-potential evaluation on elemental systems (L1586–1588), phonon readiness (L1946–1948), molecular crystal databases (MolCryst-MLIPs, L1510–1512), MOF-focused uMOF (L1286–1288), and infrared-spectroscopy benchmarks (L1442–1444).

Sources: [README.md](README.md#L1342-L1484), [README.md](README.md#L1594-L1960), [README.md](README.md#L1262-L1512)

```mermaid
flowchart TD
    A["Trained NNP/MLIP"] --> B{"Trust layer?"}
    B -->|intrinsic| C["Evidential DL<br/>L1594-L1596<br/>Foundation UQ L1802"]
    B -->|inference-time| D["Extrapolation grade<br/>L1282-L1284<br/>Test-time adapt L1954"]
    B -->|dynamics-coupled| E["Uncertainty-biased MD<br/>L1958-L1960<br/>Active learning L1854"]
    C --> F["Benchmark & audit"]
    D --> F
    E --> F
    F --> G["mlipbenchmarks L1290<br/>MLIP Detective L1342<br/>PROBE L1482"]
    G -->|pass| H["Production MD deployment"]
    G -->|fail| I["Fine-tune / add data<br/>L1538-L1540, L1462-L1464"]
    I --> A
```

The fine-tuning feedback loop in the diagram reflects a heavily represented pattern: bias analysis in universal MLIPs and its effect on fine-tuning (L1538–1540), MACE fine-tuning protocols for catalysis (L1462–1464), fine-tuning for adsorption isotherms (L1214–1216), and distillation of foundation models into specialized fast potentials (L1718–1720).

Sources: [README.md](README.md#L1214-L1540), [README.md](README.md#L1718-L1720)

## Application Coverage Within the Section — and What Belongs Elsewhere

The section does include representative *applications* that demonstrate NNP maturity: carbonic anhydrase II simulated with a universal neural network potential (L1866–1868), protein–ligand binding affinity enhancement via NNPs (L2002–2004), enzyme catalysis at quantum accuracy with FAIRChem models (L1338–1340), reaction free energies in solution via multiresolution NNPs (L1914–1916), lithium/solid-electrolyte interfaces (L2006–2008), transition-state search automation (L1734–1736, L1834–1836), and end-to-end reaction-path elucidation from PDB structures (L1334–1336). However, these are best read as *existence proofs*, not the primary index for a domain: catalog-wide, per-molecule-class deep dives live in the application pages, reaction-specific potentials live in the reactive sections, and purely generative conformation samplers live in the Generative Conformation Modeling cluster.

Sources: [README.md](README.md#L1334-L1916), [README.md](README.md#L2002-L2008)

| If your goal is... | Read in this section | Then continue to |
|---|---|---|
| Bond-breaking / enzyme reaction potentials | Reaction free energies (L1914), pdb2reaction (L1334) | [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) |
| NNP-accelerated binding free energies | ATM with NNPs (L2002), QuantumBind-RBFE (L1874) | [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) |
| Simulation software to run these models | DeePMD-kit v3 (L1806), GROMACS tools (L1302) | [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks) |
| Training datasets & benchmark suites | UPET (L1262), HH130 (L1974) | [Datasets & Benchmark Packages](5-datasets-and-benchmark-packages) |
| Historical grounding of the field | Behler's Four Generations (L2042), NequIP (L2034) | [Reviews & Survey Literature](4-reviews-and-survey-literature) |

Sources: [README.md](README.md#L1262-L2044)

## How to Consume This Section Effectively

Each entry follows a consistent four-part format: bold title with a bracketed year tag, author line, and a link line whose tokens are typed inline — `| [code](...)`, `| [data](...)`, `| [Zenodo](...)`, `| [arXiv](...)` — making the list mechanically parseable for automated tooling (a regex over `\| \[(code|data|Zenodo|Code)\]` recovers a full artifact index). The reverse-chronological ordering means the bottom of the section (L2030–L2048) is the highest-density zone for foundational reading: the 45-element universal potential work (L2030–2032), NequIP (L2034–2036), electron attach/detach (L2038–2040), Behler's generational review (L2042–2044), and DP-GEN concurrent learning (L2046–2048) form a coherent onboarding sequence.

Sources: [README.md](README.md#L1186-L2058), [README.md](README.md#L2030-L2048)

> [!TIP]
> The catalog is explicitly marked "**Updating ...**" (L10) and exhibits observable curation drift: some 2026 entries appear twice within the same section, and the same paper can surface under different sections with different code links (e.g., AIMNet2-rxn at L1738–1740 here versus its reactive counterpart at L2110–2112). Treat line numbers as unstable anchors for long-lived tooling and prefer paper titles/DOIs as join keys when building downstream indexes.

## Suggested Reading Progression

For an advanced developer entering the field through this page, the catalog supports three progression arcs. **Architecture-first**: start with the foundational entries at the bottom of the section (Behler L2042, NequIP L2034, CHGNet L2026), move up through universal models (AIMNet2 L2018, UMA L1726, Orb-v3 L1858), then study trust mechanisms (L1342–L1484) before selecting an integration target. **Deployment-first**: jump directly to the engine-binding entries (GROMACS L1302, NNP/MM L2022, DeePMD-GNN L1878), then consult [MD Engines & Frameworks](8-md-engines-and-frameworks) for classical-engine context and [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks) for the full NNP-native engines. **Domain-first**: identify your molecule class here via the existence-proof entries, then pivot to the application pages — [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics), [Materials & Polymer Ensembles](28-materials-and-polymer-ensembles), or [Small Molecule & Peptide Conformations](23-small-molecule-and-peptide-conformations). Whichever arc you choose, the horizontal neighbors [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) and [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) complete the machine-learned potentials triad.
