
This page documents the **Free Energy Perturbation** section of the curated list — the catalog's dedicated index for alchemical free-energy methodology. It spans `README.md#L2162-L2322` and compiles **39 curated entries**: one production engine plus 38 research papers published between 2023 and 2026, covering relative/absolute binding free energy (RBFE/ABFE), hydration and solvation free energies, reaction free-energy profiles, and the rapidly growing intersection where **machine-learned potentials (MLIPs) are substituted into classical alchemical pipelines**. The section sits inside the *Machine-Learned Potentials* cluster of the Deep Dive, which frames its editorial intent: FEP here is treated not as a classical simulation niche, but as the **application layer where learned potentials meet rigorous thermodynamics**.

Sources: [README.md](/README.md#L2162-L2322), [README.md](/README.md#L17-L27)

## Catalog Position and Architectural Role
The section is registered in the top navigation menu as `[Free Energy Perturbation](#free-energy-perturbation)` (row 3, column 3 of the menu table), and its content is sandwiched between two tightly related indexes: `### Reactive Force Fields` (ending at L2141) and `### Solvent Potential` (beginning at L2336). This placement is architecturally meaningful. Within the documentation catalog, this page is flanked by [Neural Network Potentials](12-neural-network-potentials) and [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) upstream — the *potential suppliers* — and [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio) downstream — the *accuracy reference tier*. Reading the section in this cluster context explains its composition: entries here rarely describe how to build a potential; they describe how to **extract free energies from one**.

```mermaid
flowchart LR
    subgraph MLP["Machine-Learned Potentials cluster"]
        NNP["12 · Neural Network Potentials"]
        RFF["13 · Reactive Potentials & Force Fields"]
        FEP["14 · Free Energy Perturbation Methods"]
        QM["15 · Quantum Chemistry & AI-Ab Initio"]
    end
    NNP -->|"learned potentials as ΔG engine substrate"| FEP
    RFF -->|"reaction free-energy profiles"| FEP
    FEP -->|"QM-level ΔG as validation targets"| QM
```

Sources: [README.md](/README.md#L22), [README.md](/README.md#L2141-L2162), [README.md](/README.md#L2336)

## Section Anatomy and Coverage Statistics
The section follows the repository's standard entry grammar: a bolded title with a bracketed year, an author line, and pipe-separated links to the publication DOI plus optional `code`/`data`/`Zenodo` artifacts. Deviating from every other section in this cluster, the FEP section opens with **exactly one software tool** — `RustFEP`, described as "an ultra-fast Rust alchemical free-energy (FEP) engine, diagnostic suite, and closed-loop adaptive controller for GROMACS, OpenMM, and AMBER" — before transitioning into its paper corpus. The temporal distribution is heavily front-loaded toward the newest work: **19 entries from 2026, 12 from 2025, 6 from 2024, and 1 from 2023**, with the lone 2023 entry (Ross et al. on the maximal achievable accuracy of rigorous protein–ligand binding free energy calculations) serving as the section's accuracy-ceiling reference point. Of the 39 entries, **24 (~62%) link to a code repository, data archive, or Zenodo deposit**, making this one of the most reproducibility-dense sections in the entire list.

| Year | Entries | Dominant editorial theme |
|------|---------|--------------------------|
| 2026 | 19 | MLIP-in-the-loop RBFE/ABFE; generative ML × FEP |
| 2025 | 12 | Enhanced-sampling estimators; ML-force-field hydration free energies |
| 2024 | 6 | Automated ABFE workflows; accuracy benchmarks |
| 2023 | 1 | Rigorous accuracy ceiling for binding FEP |
| Tool | 1 | Multi-engine alchemical runtime (RustFEP) |

Sources: [README.md](/README.md#L2162-L2246), [README.md](/README.md#L2248-L2322)

## Method Family Taxonomy
Clustering the 39 entries by methodological function reveals six distinct families, each representing a different answer to the same question — *how to obtain rigorous ΔG at tractable cost*. The taxonomy below is derived strictly from entry titles and linked artifacts, not inferred content.

```mermaid
flowchart TD
    SEC["README § Free Energy Perturbation<br/>L2162–L2322 · 39 entries"]
    SEC --> TOOL["Engine Tooling<br/>RustFEP → GROMACS · OpenMM · AMBER"]
    SEC --> MLFEP["ML-Potential-Augmented Alchemy<br/>QuantumBind-RBFE · MLIP/MM electrostatic embedding<br/>anchor-4D · AIQM-PBSA · mlmm-gbsa"]
    SEC --> EST["Enhanced-Sampling Estimators<br/>Lambda-ABF-OPES · Dual-LAO<br/>ABFE-L-ABF-OPES · AFEP-REST"]
    SEC --> SURR["End-Point Surrogates<br/>AQFEP · MLFF_HFE · ml_for_charges<br/>LumiNet · MLFF scoring"]
    SEC --> GEN["Generative Hybridization<br/>FEP × Generative ML · CV-SVGD"]
    SEC --> BENCH["Benchmarks & Reviews<br/>OpenFE collaborative assessment<br/>Ross 2023 ceiling · IDP / ATPase benchmarks"]
    NNP["Neural Network Potentials (p.12)"] -.->|potentials| MLFEP
    GEN -.->|probabilistic machinery| ENB["Energy-Based, Bayesian & Active Learning (p.21)"]
```

| Method family | Representative curated entries | Core technique signal | Artifacts |
|---------------|-------------------------------|----------------------|-----------|
| Engine tooling | RustFEP | Rust FEP engine + adaptive controller for 3 MD engines | GitHub repo |
| ML-augmented alchemy | QuantumBind-RBFE; Evaluating Electrostatic Embedding MLIP/MM; Anchor-Based RBFE using MLIPs; AIQM-PBSA; ML/MM–MMGBSA | MLIPs replacing classical/QM levels inside RBFE/ABFE or end-point pipelines | code |
| Enhanced-sampling estimators | Lambda-ABF-OPES; Dual-LAO; ABFE-L-ABF-OPES; AFEP-REST; CV-SVGD | Adaptive-bias and replica methods accelerating λ-space convergence | code (partial) |
| End-point surrogates | AQFEP; MLFF_HFE hydration; ml_for_charges; LumiNet; MLFF scoring rivals FEP | Fast scoring models positioned explicitly against FEP | code/data |
| Generative hybridization | Free Energy Calculations Meet Generative Machine Learning | Flow/generative models reweighting thermodynamic ensembles | paper |
| Benchmarks & reviews | OpenFE large-scale assessment; Ross et al. 2023; IDP ABFE comparison; ATPase nucleotide RBFE | Collaborative validation and domain-specific stress tests | code/data |

Sources: [README.md](/README.md#L2164-L2198), [README.md](/README.md#L2220-L2294), [README.md](/README.md#L2296-L2322)

## The ML-Potential × Alchemical Convergence
The defining editorial pattern of this section is the **systematic injection of machine-learned potentials into every stage of the alchemical workflow**. Three integration depths are visible in the curated titles. At the *full-substitution* depth, QuantumBind-RBFE performs relative binding free energy calculations using neural network potentials end-to-end (with its Acellera code release), and anchor-based RBFE simulations run directly on MLIPs per Picha & Boresch. At the *hybrid embedding* depth, entries pair an MLIP region with an MM environment — electrostatic-embedding MLIP/MM evaluation for RBFE (Farr & De Fabritiis) and the hybrid ML/MM multiscale framework from the Brooks group. At the *end-point surrogate* depth, ML potentials power cheaper alternatives that the curator explicitly benchmarks *against* FEP: AIQM-PBSA and the OpenMM ML/MM–MMGBSA workflow for binding-energy ranking, and the strikingly titled "Machine-learning force-field scoring rivals free-energy perturbation for congeneric ligand ranking across public benchmarks."

> [!TIP]
> When auditing this section, note the artifact pattern: every full-substitution MLIP-FEP entry ships usable code (QuantumBind-RBFE, anchor-4D, MLIP/MM via HuggingFace Acellera), whereas purely conceptual entries (generative hybridization) do not. Artifact presence is a reliable maturity signal here.

| Integration depth | Curated exemplar | What the ML model replaces | Cost/accuracy trade documented |
|-------------------|------------------|---------------------------|-------------------------------|
| Full substitution | QuantumBind-RBFE | Classical force field across both λ endpoints | NN potential accuracy vs FEP rigor |
| Hybrid embedding | MLIP/MM electrostatic embedding; hybrid ML/MM multiscale | QM region of QM/MM | QM-level ΔG at MLIP cost |
| End-point surrogate | AQFEP; MLFF scoring; AIQM-PBSA | Whole alchemical sampling stage | throughput vs statistical rigor |
| Reweighting layer | Reweighting free energy profiles between universal MLIPs | Recalculation across potentials | consensus via reweighting |

Sources: [README.md](/README.md#L2192-L2230), [README.md](/README.md#L2260-L2286), [README.md](/README.md#L2216-L2218)

## Enhanced-Sampling Estimators and Convergence Engineering
A second, more classical thread runs through the section: **accelerating the convergence of the free-energy estimate itself, independent of the potential in use**. The most coherent cluster is the OPES-family line from the Hénin/Piquemal/Lagardère collaboration — Lambda-ABF-OPES ("Faster Convergence with High Accuracy in Alchemical Free Energy Calculations"), its journal-published absolute-binding variant ABFE-L-ABF-OPES (code released), and Dual-LAO extending the approach to "fast and robust relative binding free energies of simple and complex transformations" in Communications Chemistry. Parallel to this, AFEP-REST applies absolute FEP molecular dynamics to diffusively binding ligands using REST2-style accelerated solvation-layer dynamics, while the Collective-Variable Stein Variational Gradient Descent entry imports **non-parametric variational inference** into free-energy surface exploration. The curator also preserves rigorous-baseline entries — host–guest standard binding free energies with kinetic parameters from replica exchange MD, and the alchemical receptor-response study with accelerated solvation layer dynamics — that anchor the estimators against gold-standard references.

> [!TIP]
> The Ansari et al. cluster (L2268, L2292, L2224) is effectively a three-stage method lineage — ABFE → Lambda-ABF-OPES → Dual-LAO — recorded across two sections' worth of links. Reading entries L2268–L2270 before L2292–L2294 reconstructs the method's evolution; note L2268's title is an author-list formatting anomaly, but the code link `ABFE-L-ABF-OPES` disambiguates it.

Sources: [README.md](/README.md#L2184-L2186), [README.md](/README.md#L2224-L2230), [README.md](/README.md#L2268-L2294), [README.md](/README.md#L2212-L2214)

## Production Tooling and Reproducibility Layer
The section's software layer is thin but strategically placed. **RustFEP** is the only engine-level entry, and its description encodes an entire architecture: an alchemical FEP core written in Rust, a diagnostic suite, and a *closed-loop adaptive controller* — with declared interoperability across the three dominant MD engines, GROMACS, OpenMM, and AMBER. The remaining tooling arrives as paper-backed open-source workflows: `FEP-SPell-ABFE` (an open-source automated alchemical ABFE workflow for drug discovery from the freeenergylab), `a3fe` (automated *adaptive* absolute binding free energy calculations from the Michellab group), and the OpenFE collaborative large-scale assessment that functions as the de facto community validation harness for the RBFE toolchain.

| Tool | Scope | Engine/stack integration | Automation posture | Source |
|------|-------|--------------------------|--------------------|--------|
| RustFEP | Alchemical FEP engine + diagnostics + adaptive controller | GROMACS, OpenMM, AMBER | Closed-loop adaptive control | [README.md](/README.md#L2164) |
| FEP-SPell-ABFE | Automated ABFE workflow for drug discovery | Workflow layer | Open-source, automated | [README.md](/README.md#L2300-L2302) |
| a3fe | Adaptive absolute binding free energy calculations | Paper + code (michellab) | Automated adaptive sampling | [README.md](/README.md#L2312-L2314) |
| OpenFE study | Community-scale RBFE assessment | Collaborative benchmark harness | Collaborative validation | [README.md](/README.md#L2248-L2250) |

Sources: [README.md](/README.md#L2164), [README.md](/README.md#L2300-L2314), [README.md](/README.md#L2248-L2250)

## Curation Signals: Cross-Listings and Anomalies
Careful readers of the raw section will detect deliberate **cross-listing**, which is diagnostic of the section's boundary function rather than curation noise. "Machine-Learned Electrostatic Potentials for Accurate Hydration Free Energy Calculations" (Hilfiker et al.) appears both under Neural Network Potentials (L1502–L1504) and here (L2232–L2234) — the potential *is* the NN artifact, the application *is* a free energy. "Alchemical Transformations and Beyond" (Qian et al.) is dual-listed in Reviews (L163–L165) and here (L2308–L2310), and "Hybrid Ab Initio and Empirical Machine Learning Models for the Potential Energy Surface" bridges this section (L2180–L2182) with Ab Initio (L2498–L2500). Within the section itself, the AQFEP entry appears twice — a 2025 instance with a Zenodo data link (L2260–L2262) and a 2024 instance with a Zenodo code link (L2316–L2318) — an intra-section duplication worth knowing before citing. One entry at L2268–L2270 carries an author list in place of a title; its code link (`ABFE-L-ABF-OPES`) ties it to the OPES estimator lineage described above.

Sources: [README.md](/README.md#L1502-L1504), [README.md](/README.md#L163-L165), [README.md](/README.md#L2498-L2500), [README.md](/README.md#L2260-L2318), [README.md](/README.md#L2268-L2270)

## Recommended Navigation Paths
For an advanced reader, this section rewards a targeted traversal rather than a linear one. If your goal is to **run** alchemical calculations with learned potentials, read the full-substitution entries first (QuantumBind-RBFE, anchor-4D at L2228–L2230, L2276–L2278), then the automation layer (RustFEP, a3fe, FEP-SPell-ABFE), then validate against the benchmark entries (Ross 2023 ceiling at L2320–L2322, OpenFE assessment). If you are building the potentials themselves, pair this page with [Neural Network Potentials](12-neural-network-potentials) and the accuracy-ceiling discussion in [Reviews & Survey Literature](4-reviews-and-survey-literature); the engine substrate these workflows assume is cataloged in [MD Engines & Frameworks](8-md-engines-and-frameworks), while end-to-end learned simulation stacks live in [AI4MD Simulation Frameworks](9-ai4md-simulation-frameworks). For the variational-inference machinery entering via CV-SVGD and generative hybridization, continue to [Energy-Based, Bayesian & Active Learning](21-energy-based-bayesian-and-active-learning). Application-oriented readers should branch into the domain pages where these ΔG methods are deployed: [Small Molecule & Peptide Conformations](23-small-molecule-and-peptide-conformations), [RNA & Nucleic Acid Dynamics](25-rna-and-nucleic-acid-dynamics) (note the RNA-ligand polarizable-field FEP entry at L2176–L2178), and [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics). To proceed linearly through the Machine-Learned Potentials cluster, continue to [Quantum Chemistry & AI-Ab Initio](15-quantum-chemistry-and-ai-ab-initio), and revisit the upstream sibling [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) for reaction free-energy profiles.
