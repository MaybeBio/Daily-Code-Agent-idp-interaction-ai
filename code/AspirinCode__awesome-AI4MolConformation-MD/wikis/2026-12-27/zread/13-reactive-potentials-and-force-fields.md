

This page is a deep-dive companion to the `Neural Reactive Potential` and `Reactive Force Fields` sections of the [awesome-AI4MolConformation-MD](https://github.com/AspirinCode/awesome-AI4MolConformation-MD) curated catalog. The repository is a single-file, continuously updated literature index (README.md, 5,078 lines) cataloging papers on molecular conformational dynamics and force fields powered by generative AI and deep learning. Within that index, this page isolates the reactive-simulation tier: methods where the potential energy surface must remain valid across **bond breaking, bond forming, and charge redistribution** — the regime where conventional fixed-topology classical force fields fail. The material below documents the catalog's taxonomy, the verified landscape of reactive-potential research it indexes, and the mechanics an advanced reader needs to mine it efficiently.

Sources: [README.md](README.md#L3-L4), [README.md](README.md#L7-L10)

## Position in the Catalog and Canonical Anchors

The README defines its scope in a single sentence — a list of molecule conformations (small molecules, RNA, peptide, protein, enzymes, antibody, PPIs) and molecular dynamics force fields using generative AI and deep learning — and then organizes ~50 subsections under a two-tier menu. The reactive domain is deliberately split across **two adjacent anchors**: `Neural Reactive Potential` (`#neural-reactive-potential`) and `Reactive Force Fields` (`#reactive-force-fields`), both declared on the same menu row. This two-tier split is the catalog's core architectural decision for the reactive domain: learned reactive potentials and hybrid reactive force-field schemes are treated as distinct but neighboring categories, mirroring how the community separates *end-to-end learned reactive PES models* from *embedding/hybridization strategies* that graft learned or quantum components onto classical MD engines.

The anchor row also fixes this page's neighborhood in the catalog taxonomy. It sits between `Neural Network Potentials` (row 3 of the menu) and `Free Energy Perturbation` / `Solvent Potential` (row 4), with the quantum-tier anchors (`Theoretical Chemistry`, `QuantumChem`, `Ab Initio`, `AI-QuantumChem`) directly following. In the documentation catalog this maps to [Neural Network Potentials](12-neural-network-potentials) upstream and [Free Energy Perturbation Methods](14-free-energy-perturbation-methods) downstream, with [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio) as the data-generation counterpart.

Sources: [README.md](README.md#L21-L23)

```mermaid
flowchart LR
    QC["Quantum chemistry<br/>ground-truth E / F / gradients"] -->|training data| TIER1
    subgraph TIER1["Neural Reactive Potential tier<br/>end-to-end learned reactive PES"]
        A1["Universal reactive MLIPs<br/>ANI-1xBB · AIMNet2-rxn · SO3LR"]
        A2["Reaction-pathway analytics<br/>cyclization selectivity · Strecker profiles"]
        A3["Transition-state tooling<br/>DeePEST-OS · Pynta-ML"]
    end
    TIER1 -->|"learned E/F/σ queries<br/>inside a simulation"| TIER2
    subgraph TIER2["Reactive Force Field tier<br/>hybrid / embedded schemes"]
        B1["Electrostatic embedding<br/>EMLE enzyme catalysis"]
        B2["NNP + classical MM hybrids<br/>PFP/MM · multiresolution AMP"]
        B3["Δ-machine learning<br/>diabatic PE matrices"]
    end
    TIER2 -->|reactive MD sampling| OUT["Reaction free-energy profiles<br/>and mechanism hypotheses"]
    OUT -->|cross-validation| FEP["Free Energy Perturbation<br/>tier of the catalog"]
```

## The Two-Tier Taxonomy: What the Split Encodes

The menu's separation of the two anchors encodes a methodological boundary that advanced developers should internalize before selecting tooling. **Neural reactive potentials** are standalone learned functions: a neural architecture consumes atomic environments and emits energies and forces valid across reactive regions of configuration space, replacing quantum chemistry as the MD engine's potential. The catalog's entries in this spirit — ANI-1xBB, explicitly subtitled "an ANI based reactive potential," and AIMNet2-rxn, "a Machine Learned Potential for Generalized Reaction Modeling on a Millions-of-Pathways Scale" — share a defining property: the reactive behavior lives inside the network weights, and the integration contract is the standard MLIP interface (coordinates in, energy/forces out).

**Reactive force fields**, by contrast, are composition strategies: the reactive region is handled by combining a learned or quantum component with a classical environment, via electrostatic embedding, multiscale resolution switching, or Δ-machine learning corrections to a lower-level reference. The distinguishing question shifts from "can the network represent the reactive PES?" to "where do we draw the QM/learned/MM boundary, and how do we keep forces continuous across it?" This tier is where the catalog's enzyme-catalysis entries concentrate, because enzymes present exactly the localization challenge — a small reactive center inside a large classical environment — that hybrid schemes are built to solve.

Sources: [README.md](README.md#L22)

| Dimension | Neural Reactive Potential tier | Reactive Force Field tier |
|---|---|---|
| Core question | Representing the reactive PES globally | Localizing reactivity inside a classical environment |
| Substrate | Standalone MLIP replacing QC in MD | Learned/quantum component embedded in classical FF |
| Bond topology | Implicitly learned; no bond constraints | Explicit boundary definition (embedding region, Δ-correction) |
| Scaling strategy | Universal element coverage, pretrained weights | Classical engine handles bulk; reactive core handled selectively |
| Representative curated items | ANI-1xBB, AIMNet2-rxn, SO3LR Tauri | EMLE enzyme catalysis, PFP/MM, multiresolution AMP, diabatic Δ-ML |
| Primary consumers | Reaction discovery, catalysis screening | Enzyme mechanism, condensed-phase reactive events |

Sources: [README.md](README.md#L1902-L1904), [README.md](README.md#L1738-L1740), [README.md](README.md#L330-L332), [README.md](README.md#L1534-L1536), [README.md](README.md#L1526-L1528), [README.md](README.md#L1914-L1916), [README.md](README.md#L1542-L1544)

> [!TIP]
> The tier boundary is also an **integration boundary**: tier-1 models are consumed through MLIP runners (LAMMPS, ASE, OpenMM-plugin style), while tier-2 schemes require modifying the MD engine's force decomposition. When porting a reactive workflow, decide the tier first — it determines whether you need a faster kernel or an engine-level hook.

## The Verified Curated Landscape

Scanning the catalog reveals five thematic clusters that the reactive anchors collectively index. The table below lists **verified entries with their exact README line locations**, so each claim is auditable against the source. Note that several of these entries are cross-posted in adjacent sections — a catalog mechanic analyzed in the next section — so line citations indicate where an entry is verifiably present, not an assertion about which single section owns it.

| Cluster | Representative entries (verified in README) | Code / data artifacts | README location |
|---|---|---|---|
| Universal reactive models | ANI-1xBB: an ANI based reactive potential (Zhang, Zubatyuk, Yang, Roitberg, Isayev, 2025) | ChemRxiv preprint | [L1902-L1904](README.md#L1902-L1904) |
| | AIMNet2-rxn: generalized reaction modeling at millions-of-pathways scale (Anstine et al., 2025) | `isayevlab/aimnetcentral` | [L1738-L1740](README.md#L1738-L1740) |
| | SO3LR Tauri: force fields for reactive (bio)molecular simulations covering the periodic table (Kabylda et al., 2026) | `general-molecular-simulations/so3lr` | [L330-L332](README.md#L330-L332) |
| Reaction-pathway analytics | Anticipating the Selectivity of Cyclization Reaction Pathways with NNPs — REVAMP (Casetti, Anstine, Isayev, Coley, 2025) | `ncasetti7/REVAMP` | [L1642-L1644](README.md#L1642-L1644) |
| | Free energy profiles for chemical reactions in solution from high-dimensional NNPs: the Strecker synthesis (Tokita, Devergne, Saitta, Behler, 2025) | arXiv | [L1894-L1896](README.md#L1894-L1896) |
| Enzyme catalysis & embedding | Simulating enzyme catalysis with electrostatically embedded ML potentials (Gradisteanu et al., 2026) | `chemle/emle-enzymes-paper` | [L1534-L1536](README.md#L1534-L1536) |
| | NNPs for chemical and enzymatic reactions by continual learning (Lei, Yagi, Sugita, 2025) | J. Chem. Theory Comput. | [L1906-L1908](README.md#L1906-L1908) |
| | Multiresolution NNPs for reaction free energies in solution (Pultar et al., 2025) | `rinikerlab/amp_qmmm` | [L1914-L1916](README.md#L1914-L1916) |
| | MAPLE: ML force-field-native platform for automated reaction modeling and enzyme design (Wang et al., 2026) | `ClickFF/MAPLE` | [L463-L465](README.md#L463-L465) |
| Transition-state tooling | DeePEST-OS: ML potential for accelerating transition-state search in organic synthesis (2025) | ChemRxiv | [L1734-L1736](README.md#L1734-L1736) |
| | Automated Pynta-Based Curriculum for ML-accelerated transition-state calculation (2025) | `tdprice-858/Pynta-ML` | [L1834-L1836](README.md#L1834-L1836) |
| Hybridization formalism | PFP/MM: universal NNP + classical FF for large-scale reactive simulations (Miyazaki et al., 2026) | arXiv | [L1526-L1528](README.md#L1526-L1528) |
| | Constructing Diabatic Potential Energy Matrices via NN-based Δ-machine learning (Hou, Zhang, Xie, 2026) | J. Chem. Theory Comput. | [L1542-L1544](README.md#L1542-L1544) |
| Domain reviews | The evolution of machine learning potentials for molecules, reactions and materials (Xia, Zhang, Jiang, Chem. Soc. Rev., 2025) | DOI | [L131-L133](README.md#L131-L133) |
| | Replacing Quantum Chemistry With MLIPs: Revolution or Evolution? (Medford, Sholl, 2026) | DOI | [L87-L89](README.md#L87-L89) |

Sources: [README.md](README.md#L87-L89), [README.md](README.md#L131-L133), [README.md](README.md#L330-L332), [README.md](README.md#L463-L465), [README.md](README.md#L1526-L1544), [README.md](README.md#L1734-L1740), [README.md](README.md#L1834-L1916)

Two structural observations emerge from this landscape. First, the catalog's reactive coverage is strongly **Isayev-lab-centric** on the tier-1 side: ANI-1xBB, AIMNet2-rxn, and REVAMP form a lineage where a single pretrained architecture family (ANI/AIMNet) is progressively extended from neutral organics to charged, reactive, and pathway-scale problems. Second, the tier-2 cluster converges on a common architectural pattern — a learned reactive core evaluated on a small region, embedded electrostatically or via multiresolution switching inside a classical simulation — with EMLE, PFP/MM, and the multiresolution AMP work as independent instantiations. The Chem. Soc. Rev. survey on the evolution of machine learning potentials for molecules, reactions, and materials is the highest-leverage single entry for orienting within this space before committing to any implementation.

Sources: [README.md](README.md#L1902-L1904), [README.md](README.md#L1642-L1644), [README.md](README.md#L1534-L1536), [README.md](README.md#L131-L133)

## Catalog Mechanics: Entry Anatomy and Cross-Listing

Every catalog entry follows a rigid three-line anatomy, which makes programmatic consumption (bibliography extraction, link checking) straightforward:

```
* **<Title>** [<year>]
<Author list>
[<Journal> (<year>)](<DOI or arXiv URL>) | [code|data|Zenodo](<artifact URL>)
```

Title, year, authors, publication link, and — where available — code/data/Zenodo artifacts are all present on consistent lines. For a reactive-potential builder, the artifact links are the highest-value field: AIMNet2-rxn, REVAMP, MAPLE, Pynta-ML, EMLE, and the multiresolution AMP work all ship runnable repositories, and the SO3LR line ships both code and a pretrained periodic-table model.

Sources: [README.md](README.md#L1902-L1904), [README.md](README.md#L330-L332), [README.md](README.md#L463-L465)

The catalog's most important mechanic for advanced readers is **cross-listing**: entries are duplicated across thematic sections rather than assigned a single home, and reactive-themed content is no exception. Verified duplicate pairs include the Strecker-synthesis HDNNP entry (L1894-L1896 and L2280-L2282, the latter inside free-energy territory), the continual-learning enzymatic-reaction NNP (L1906-L1908 and L1978-L1980), QuantumBind-RBFE (L1874-L1876 and L2276-L2278), and MLIP-based anchor free-energy simulations (L1486-L1488 and L2228-L2230). The practical consequence: a section-bounded scan of `#neural-reactive-potential` alone will systematically miss material. The reliable discovery procedure is a keyword sweep across the full README (reaction, reactive, catalysis, transition state, pathway, diabatic) followed by deduplication on DOI.

Sources: [README.md](README.md#L1894-L1896), [README.md](README.md#L2280-L2282), [README.md](README.md#L1906-L1908), [README.md](README.md#L1978-L1980), [README.md](README.md#L1874-L1876), [README.md](README.md#L2276-L2278), [README.md](README.md#L1486-L1488), [README.md](README.md#L2228-L2230)

> [!TIP]
> Reactive content also leaks into the **quantum-tier anchors** (`Theoretical Chemistry`, `QuantumChem`, `Ab Initio`, `AI-QuantumChem`, menu row 4) because reactive PES training data is quantum-chemical by construction. When mining this page's bibliography, treat rows 3–4 of the menu as one search domain, not four.

## Catalog Hygiene Caveats

The list is human-maintained and exhibits verifiable maintenance artifacts that affect citation reliability. Verified instances include exact-duplicate adjacent entries (Orb-v3 at L1858-L1860 and L1862-L1864; "Generation of protein dynamics by machine learning" at L107-L109 and L115-L117), a placeholder title line where the authors were pasted into the title field (L2268-L2270), and reviewer-facing review entries appearing in the general Reviews section despite being MLIP-catalysis surveys (L127-L129). For an automated bibliography pipeline, deduplication keys should be DOIs/arXiv IDs, never title strings — title fields contain typographic variants (e.g., "Zubaiuk" for Zubatyuk in the AIMNet2 entry at L1818-L1820) that will defeat string matching.

Sources: [README.md](README.md#L1858-L1864), [README.md](README.md#L107-L117), [README.md](README.md#L2268-L2270), [README.md](README.md#L1818-L1820), [README.md](README.md#L127-L129)

## Recommended Reading Path

For a developer entering reactive simulation from this page, the catalog supports a deliberate progression. Start with the survey tier to frame the field: the Chem. Soc. Rev. evolution-of-MLPs review and the ACS Cent. Sci. "Replacing Quantum Chemistry" position paper establish the accuracy/cost trade-space. Move to the universal-model tier (SO3LR → AIMNet2-rxn → ANI-1xBB) if your goal is out-of-the-box reactive MD across diverse chemistries; move to the embedding tier (EMLE, PFP/MM, multiresolution AMP) if your system is an enzyme or a solvated reactive center that demands classical treatment of the bulk. Close with the pathway-analytics tier (REVAMP, Strecker profiles) to convert sampling into mechanism claims.

The natural catalog continuations are: upstream architectural foundations in [Neural Network Potentials](12-neural-network-potentials); quantum training-data infrastructure in [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio); free-energy validation machinery for reaction profiles in [Free Energy Perturbation Methods](14-free-energy-perturbation-methods); the classical baselines being augmented in [Classical & Molecular Force Fields](7-classical-and-molecular-force-fields); engine-level integration concerns in [MD Engines & Frameworks](8-md-engines-and-frameworks); and the enzyme-specific application domain in [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics). For catalysis-directed readers, the materials-side applications extend into [Materials & Polymer Ensembles](28-materials-and-polymer-ensembles).
