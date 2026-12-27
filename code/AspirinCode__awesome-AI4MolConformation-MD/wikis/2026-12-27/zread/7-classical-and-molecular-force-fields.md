

This page documents the **Molecular Force Fields** section of the `awesome-AI4MolConformation-MD` curated bibliography — the repository's coverage of *classical, physics-based molecular force fields*: new parameterizations, polarizable and charge-scaling models, automated parameterization tooling, cross-engine portability, and the emerging boundary where classical mechanics meets machine-learned potentials. The section is deliberately distinct from its neighbor "Neural Molecular Force Fields" — that separation defines this page's scope.

Sources: [README.md](/README.md#L3-L4), [README.md](/README.md#L315-L378)

## Position in the Repository Architecture

The repository is a **single-file bibliography**: all curated content lives in a 5078-line `README.md`, organized as an anchored menu table followed by hierarchical sections. The "Molecular Force Fields" section is a third-level heading (`###`) nested under the second-level `## Molecular dynamics` container, positioned immediately after the general MD methods entries and immediately before "Neural Molecular Force Fields". This placement is a curation decision with semantic weight: it isolates *parameter-level* work (what defines the energy function) from *engine-level* work (what integrates the equations of motion), which surfaces later as the separate "MD Engines-Frameworks" subsection.

![Protein Space and Conformations](<https://github.com/AspirinCode/awesome-AI4MolConformation-MD>/blob/main/figure/afpro.png?raw=true)

Sources: [README.md](/README.md#L19), [README.md](/README.md#L270), [README.md](/README.md#L315), [README.md](/README.md#L392), [README.md](/README.md#L630)

```mermaid
graph TD
    ROOT["README.md — 5078-line single-file bibliography"] --> H2["## Molecular dynamics container (L270–L797)"]
    H2 --> S1["### Molecular Force Fields (L315–L378)"]
    H2 --> S2["### Neural Molecular Force Fields (L392+)"]
    H2 --> S3["### MD Engines-Frameworks (L630–L663)"]
    H2 --> S4["### MD Trajectory Processing-Analysis (L692+)"]
    S1 -. "boundary: classical vs learned" .-> S2
    S1 -. "force fields are consumed by" .-> S3
```

The diagram above maps the document structure so you can navigate the raw README without linear scanning. Note the key architectural fact: **seven `###` subsections share one `##` container**, and the classical/learned split is encoded purely by heading position — there is no separate file or tagging system.

Sources: [README.md](/README.md#L270), [README.md](/README.md#L315-L378), [README.md](/README.md#L630)

## The Curated Corpus: 14 Entries

The section contains exactly **14 entries**, all published 2025–2026. Each entry follows a strict three-line pattern: bold title with year bracket, author list, and one or more links (DOI, code repository, web tool, or preprint). This uniformity is what makes the list machine-parseable and worth studying as a corpus rather than as isolated papers.

Sources: [README.md](/README.md#L315-L378)

| # | Entry | Year | Primary Focus | Artifact |
|---|-------|------|---------------|----------|
| 1 | [SURFF: A Simple, Universal and Robust Force Field](https://doi.org/10.26434/chemrxiv.15013545/v1) | 2026 | Universal force field | [code](https://github.com/faccts/surff-examples) |
| 2 | [SMartini: automated small molecule parametrization for Martini 3](https://doi.org/10.64898/2026.09.29.755481) | 2026 | CG parameterization automation | [code](https://github.com/DanYev/SMartini) |
| 3 | [SO3LR Tauri: Generally Applicable Force Fields for Reactive (Bio)Molecular Simulations](https://doi.org/10.48550/arXiv.2611.06237) | 2026 | Periodic-table-wide reactive FF | [code](https://github.com/general-molecular-simulations/so3lr) |
| 4 | [Force Fields and Simulation Engines: Porting Amber ff14SB and ff19SB to GROMACS](https://doi.org/10.1021/acs.jctc.6c01592) | 2026 | Cross-engine portability | [code](https://gitlab.mpcdf.mpg.de/barnsteen/workflow) |
| 5 | [Leveraging ML Interatomic Potentials into Fitting AMBER-Compatible Precise Force Field](https://doi.org/10.26434/chemrxiv.15008812/v1) | 2026 | ML-assisted classical fitting | [code](https://github.com/ClickFF/MAPLE) |
| 6 | [Quantum Field Approaches to Chemical Systems](https://doi.org/10.1021/jacs.6c02077) | 2026 | Theory foundation | paper only |
| 7 | [Stapline: Force Field Library for Stapled Peptide Residues](https://doi.org/10.26434/chemrxiv-2025-xfcnm/v2) | 2026 | Non-canonical residue library | [code](https://github.com/michellab/Stapline) |
| 8 | [Force Field and Membrane Patch Size Effects on Atomistic Models of Aquaporin-7](https://doi.org/10.1021/acs.jcim.6c00007) | 2026 | FF validation methodology | paper only |
| 9 | [Automated Force Field Developer and Optimizer Platform: Torsion Reparameterization](https://doi.org/10.1021/acs.jcim.6c00528) | 2026 | Parameter optimization automation | [web](https://www.attmosdiscovery.com/tools) |
| 10 | [LignAmb25: A Comprehensive AMBER Force Field for Lignin](https://doi.org/10.64898/2026.01.03.697499) | 2026 | Biomass/materials parameterization | paper only |
| 11 | [Charge Scaling Force Field for Biologically Relevant Ions](https://doi.org/10.1021/acs.jctc.5c00873) | 2025 | Ion modeling via global optimization | paper only |
| 12 | [ABEEM Polarizable Force Field for PC Lipids](https://doi.org/10.1021/acs.jctc.4c01704) | 2025 | Polarizable lipid model | paper only |
| 13 | [The PHAST 2.0 Force Field for General Small Molecule and Materials Simulations](https://doi.org/10.1021/acs.jctc.5c00134) | 2025 | General-purpose FF | paper only |
| 14 | [Martini3-IDP: improved Martini 3 force field for disordered proteins](https://doi.org/10.1038/s41467-025-58199-2) | 2025 | CG intrinsically disordered proteins | [code](https://github.com/Martini-Force-Field-Initiative/Martini3-IDP-parameters) |

Sources: [README.md](/README.md#L322-L324), [README.md](/README.md#L326-L328), [README.md](/README.md#L330-L332), [README.md](/README.md#L334-L336), [README.md](/README.md#L338-L340), [README.md](/README.md#L342-L344), [README.md](/README.md#L346-L348), [README.md](/README.md#L350-L352), [README.md](/README.md#L354-L356), [README.md](/README.md#L358-L360), [README.md](/README.md#L362-L364), [README.md](/README.md#L366-L368), [README.md](/README.md#L370-L372), [README.md](/README.md#L374-L376)

The artifact distribution is a meaningful signal for developers: **7 of 14 entries ship executable code repositories**, 1 ships a web platform, and 6 are paper-only. If you want to touch a force field rather than read about one, the code-bearing entries (SURFF, SMartini, SO3LR, the Amber porting workflow, MAPLE, Stapline, Martini3-IDP) are the actionable subset.

Sources: [README.md](/README.md#L322-L378)

## Thematic Clusters in the Corpus

The 14 entries decompose into four coherent research movements. This decomposition is not marked in the README itself — it emerges from analyzing what each entry actually changes: the *functional form*, the *parameter set*, the *fitting procedure*, or the *deployment target*.

Sources: [README.md](/README.md#L315-L378)

| Cluster | Entries | What It Advances |
|---------|---------|------------------|
| **New parameter sets** | SURFF, PHAST 2.0, LignAmb25, Martini3-IDP, ABEEM lipids, Charge-scaling ions | Extends coverage: lignin chemistry, disordered proteins, polarizable lipids, accurate ions, universal applicability |
| **Parameterization & automation tooling** | SMartini, AFFDO Torsion Reparameterization, Stapline | Removes manual bottleneck: automated small-molecule CG parameters, torsion re-fitting platforms, residue libraries for non-canonical chemistry |
| **Classical ↔ ML boundary** | SO3LR Tauri, MLI-fitted AMBER-compatible FF | Hybridizes: ML potentials fitted into AMBER-compatible form; reactive coverage across the periodic table |
| **Portability, validation & theory** | Amber→GROMACS porting, Aquaporin-7 FF comparison, Quantum Field Approaches | Hardens the stack: engine-agnostic parameters, systematic FF sensitivity analysis, theoretical foundations |

Sources: [README.md](/README.md#L322-L376)

### The Parameterization Automation Movement

Three entries attack the same bottleneck from different angles. **SMartini** automates small-molecule parameterization for the Martini 3 coarse-grained force field, eliminating the manual mapping step that historically gated CG simulations of drug-like compounds. The **Automated Force Field Developer and Optimizer Platform** industrializes torsion reparameterization — historically the most labor-intensive classical FF fitting task — behind a web interface. **Stapline** fills a coverage gap by building a residue-parameter library for stapled peptides, chemistry that stock force fields simply lack.

Sources: [README.md](/README.md#L326-L328), [README.md](/README.md#L354-L356), [README.md](/README.md#L346-L348)

> [!TIP]
> The two Martini 3 entries in this section — SMartini (small molecules) and Martini3-IDP (disordered proteins) — are complementary halves of one coarse-grained ecosystem. If you build CG simulation pipelines, both repositories belong in the same dependency tree: one parameterizes your ligands, the other your flexible targets.

### The Classical ↔ ML Boundary Entries

Two entries are curated here precisely because they refuse to sit cleanly on either side of the classical/learned divide. **SO3LR Tauri** targets generally applicable, reactive (bio)molecular simulations across the periodic table — a scope that reads like a neural network potential but is positioned as a force field. The **MLI-fitted AMBER-compatible force field** inverts the usual flow: instead of replacing classical FFs with ML potentials, it uses machine-learned interatomic potentials as high-accuracy *reference data* to fit faster classical parameters that remain AMBER-compatible and thus drop into existing biomolecular pipelines unchanged.

Sources: [README.md](/README.md#L330-L332), [README.md](/README.md#L338-L340)

> [!TIP]
> The classical→learned boundary in this repository is a *spectrum*, not a wall: the "Molecular Force Fields" section already contains ML-informed entries, while the adjacent "Neural Molecular Force Fields" section (L392+) contains entries that still use classical functional forms. Categorize by *what runs in production*, not by what the title says.

### Portability as a First-Class Concern

The Amber ff14SB/ff19SB → GROMACS porting study addresses a problem every simulation developer eventually hits: force fields and engines are nominally decoupled, but real parameter files encode engine-specific conventions. The paper documents lessons from moving canonical AMBER protein parameters into GROMACS and ships the workflow code — making it the closest thing this section offers to an engineering playbook for FF migration.

Sources: [README.md](/README.md#L334-L336)

On the validation side, the Aquaporin-7 study systematically varies both force field *and* membrane patch size for the same protein, providing a sensitivity analysis template. Together with the charge-scaling ion work (fitted via global optimization) and the ABEEM polarizable lipid model, these entries show the corpus treating "which FF should I trust for my system?" as an empirical question with measurable answers.

Sources: [README.md](/README.md#L350-L352), [README.md](/README.md#L362-L364), [README.md](/README.md#L366-L368)

## Concept Map: Force Field Families and Their Entries

The diagram below organizes the corpus by *family lineage* rather than by list order — the mental model that matters when selecting a force field for a project. Prerequisite: each cluster represents entries that share a parameter ecosystem, meaning results (and parameters) are transferable within a cluster but not across clusters.

```mermaid
graph TD
    CORE["Classical / physics-based force fields (L315–L378)"]
    CORE --> FAM1["AMBER-compatible family"]
    CORE --> FAM2["Martini 3 coarse-grained family"]
    CORE --> FAM3["Polarizable / charge-scaling"]
    CORE --> FAM4["Universal / general-purpose"]
    FAM1 --> A1["LignAmb25 [2026]"]
    FAM1 --> A2["ff14SB/ff19SB → GROMACS port [2026]"]
    FAM1 --> A3["MLI-fitted AMBER FF [2026]"]
    FAM2 --> B1["SMartini [2026]"]
    FAM2 --> B2["Martini3-IDP [2025]"]
    FAM3 --> C1["ABEEM PC lipids [2025]"]
    FAM3 --> C2["Charge-scaling ions [2025]"]
    FAM4 --> D1["SURFF [2026]"]
    FAM4 --> D2["PHAST 2.0 [2025]"]
    FAM4 --> D3["SO3LR Tauri [2026]"]
    TOOL["Parameterization tooling (family-agnostic)"] --> T1["AFFDO torsion platform [2026]"]
    TOOL --> T2["Stapline residue library [2026]"]
```

Sources: [README.md](/README.md#L322-L376)

## Venue and Recency Profile

The publication-venue distribution reveals the intended audience of this corpus. Four entries appear in *J. Chem. Theory Comput.* (the porting study, charge-scaling ions, ABEEM lipids, PHAST 2.0) and two in *J. Chem. Inf. Model.* (Aquaporin-7, the AFFDO platform) — methodological journals, not application journals. Three entries are preprints (two ChemRxiv, one bioRxiv, one arXiv for SO3LR), and one reached *Nat. Commun.* (Martini3-IDP), the highest-visibility venue in the section.

Sources: [README.md](/README.md#L322-L376)

The temporal skew is equally telling: **10 of 14 entries are tagged [2026]** against 4 tagged [2025]. Combined with the repository's "**Updating ...**" banner, this identifies the section as an actively-maintained frontier tracker rather than a settled historical archive — re-check this page periodically for new entries appended above or below the existing corpus.

Sources: [README.md](/README.md#L10), [README.md](/README.md#L322-L376)

## Boundary Discipline: What This Page Covers vs. What It Does Not

This section's edges are enforced by neighboring headings, and knowing them prevents both scope creep and missed content. Three boundaries matter:

Sources: [README.md](/README.md#L270), [README.md](/README.md#L315-L378), [README.md](/README.md#L392)

| Boundary | README Location | Belongs To |
|----------|-----------------|------------|
| General MD methodology (metadynamics, integration timesteps, ab initio MD) | L270–L313 | [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) |
| Learned force fields (Grappa, MACE-OFF, universal MLFFs) | L392 onward | [Neural Network Potentials](12-neural-network-potentials), [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields) |
| Simulation engines that *consume* these force fields (Amber, GROMACS, OpenMM, NAMD) | L630–L647 | [MD Engines & Frameworks](8-md-engines-and-frameworks) |

Sources: [README.md](/README.md#L270-L313), [README.md](/README.md#L392), [README.md](/README.md#L630-L647)

Note the practical consequence: when you select a force field from this page, the engine you run it in is documented one heading down in the same h2 container — but on the catalog level, that content is covered by [MD Engines & Frameworks](8-md-engines-and-frameworks), so parameter-selection decisions stay here and integration decisions move there.

Sources: [README.md](/README.md#L315-L378), [README.md](/README.md#L630-L663)

## Suggested Reading Path

Within the catalog's Deep Dive track, this page sits at the transition from *foundations* to *tooling*. A coherent progression: read [Molecular Dynamics Fundamentals](6-molecular-dynamics-fundamentals) first to understand what force fields parameterize and why integration matters; study this page to select your energy function; then move to [MD Engines & Frameworks](8-md-engines-and-frameworks) to pick the software that evaluates it.

Sources: [README.md](/README.md#L315-L378)

For deeper follow-ups from this page's content: the Martini-family and CG-relevant entries (SMartini, Martini3-IDP) connect directly to [Coarse-Grained MD Resources](11-coarse-grained-md-resources); the ML-hybridization entries point forward to [Neural Network Potentials](12-neural-network-potentials) and [Reactive Potentials & Force Fields](13-reactive-potentials-and-force-fields); and applying these parameter sets to real systems begins at [Protein & Enzyme Dynamics](24-protein-and-enzyme-dynamics).
