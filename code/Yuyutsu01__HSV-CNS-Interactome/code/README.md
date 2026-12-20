# HSV-CNS-Interactome

**SLiM-Mediated Host Manipulation by HSV-1 Neurovirulence Proteins: A Computational Interactome Analysis**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-green.svg)](https://www.python.org/)
[![DOI](https://img.shields.io/badge/DOI-pending-lightgrey.svg)]()

---

## Table of Contents

- [Overview](#overview)
- [Key Findings](#key-findings)
- [Repository Structure](#repository-structure)
- [Installation](#installation)
- [Usage](#usage)
- [Pipeline Phases](#pipeline-phases)
- [Data](#data)
- [Results Summary](#results-summary)
- [Figures](#figures)
- [Computational Environment](#computational-environment)
- [Citation](#citation)
- [Contributing](#contributing)
- [License](#license)

---

## Overview

This repository contains the complete computational pipeline and data for analyzing **intrinsically disordered regions (IDRs)** and **short linear motifs (SLiMs)** in HSV-1 neurovirulence proteins. The study compares three established neurovirulence determinants (ICP34.5, US3, pUL37) against eight control HSV-1 proteins to test whether neurovirulence specificity arises from quantitative or qualitative differences in SLiM-mediated host manipulation.

### Research Question

> Do HSV-1 neurovirulence proteins exploit quantitatively more disorder, SLiMs, or CNS pathways than other viral proteins — or do they use qualitatively distinct molecular mimicry mechanisms targeting specific host nodes?

### Hypotheses Tested

| ID | Hypothesis | Test | Result |
|----|-----------|------|--------|
| H1 | Neurovirulence proteins have higher CNS-targeting composite scores | Mann–Whitney *U* | *p* = 0.861 (inconclusive; power = 11.6%) |
| H2 | Neurovirulence proteins have higher switch densities | Mann–Whitney *U* | *p* = 0.908 (inconclusive; power = 23%) |
| H3 | Target switches preferentially involve CNS pathways | Fisher's exact | *p* = 0.054 (borderline; OR = 1.23) |

**Conclusion:** Neurovirulence specificity appears to arise from qualitative molecular mechanisms (Beclin-1 sequestration, PKA mimicry, TRAF6 hijacking) rather than quantitative differences — though all tests were severely underpowered (*n* = 3 vs. *n* = 8).

---

## Key Findings

1. **IDR content does not predict neurovirulence** — control proteins ICP22 (56.2%) and ICP27 (49.2%) have more disorder than US3 (26.6%) and pUL37 (12.9%)
2. **Pipeline recovers all 3 known mimicry mechanisms** from sequence data alone (ICP34.5–Beclin-1, US3–PKA, pUL37–TRAF6)
3. **3,695 competitive-binding switch candidates** identified across 11 proteins
4. **Bipartite interactome**: 190 nodes, 614 edges with scale-free degree distribution
5. **Borderline CNS enrichment** in target protein switches (*p* = 0.054) warrants further study

---

## Repository Structure

```
HSV-CNS-Interactome/
│
├── README.md                           # This file
├── LICENSE                             # MIT License
├── CITATION.cff                        # Machine-readable citation
├── CONTRIBUTING.md                     # Contribution guidelines
├── requirements.txt                    # Python dependencies
├── run_all.py                          # Pipeline runner (entry point)
├── .gitignore                          # Git ignore rules
│
├── manuscript/                         # Publication manuscript
│   ├── research_paper.md               # ★ Structured research paper (primary)
│   ├── manuscript_draft.md             # Earlier working draft
│   └── figures/                        # Figures embedded in manuscript
│       ├── Figure1_IDR_SLiM_landscape.png
│       ├── Figure2_Interactome_Hypotheses.png
│       └── FigureS1–S5_*.png
│
├── figures/                            # ★ Publication figures (reviewer access)
│   ├── main/
│   │   ├── Figure1_IDR_SLiM_landscape.png    # IDR/SLiM landscape (4 panels)
│   │   └── Figure2_Interactome_Hypotheses.png # Network & hypothesis tests (4 panels)
│   └── supplementary/
│       ├── FigureS1_SLiM_exposure.png         # Per-protein SLiM exposure
│       ├── FigureS2_network_robustness.png    # Targeted vs. random removal
│       ├── FigureS3_community_detection.png   # Network modules
│       ├── FigureS4_heat_diffusion.png        # Heat diffusion perturbation
│       └── FigureS5_pathway_diversity.png     # Pathway enrichment heatmap
│
├── data/                               # ★ Input data (sequences & external)
│   ├── sequences/
│   │   ├── targets/                    # 3 neurovirulence protein FASTA files
│   │   ├── controls/                   # 8 control protein FASTA files
│   │   └── orthologs/                  # Alphaherpesvirus orthologs for conservation
│   └── iupred3/                        # IUPred3 disorder predictions (raw)
│
├── scripts/                            # ★ All analysis scripts (clean copies)
│   ├── phase1_disorder_prediction.py   # IDR prediction & charge patterning
│   ├── phase1_disorder_core.py         # Core disorder prediction functions
│   ├── phase1_fetch_sequences.py       # UniProt sequence retrieval
│   ├── phase1_integrate_iupred3.py     # IUPred3 data integration
│   ├── phase2_slim_scanning.py         # SLiM scanning & composite scoring
│   ├── phase2_elm_database.py          # ELM motif database (81 classes)
│   ├── phase2_elm_expanded.py          # ELM expanded database (115 classes)
│   ├── phase2_conservation.py          # Cross-species conservation analysis
│   ├── phase2_slim_discovery.py        # SLiM discovery core logic
│   ├── phase2_slim_refined.py          # SLiM filtering & refinement
│   ├── phase3_structural_accessibility.py  # Structural context & interactome
│   ├── phase3_interactome_builder.py   # Bipartite network construction
│   ├── phase4_network_analysis.py      # Network analysis & perturbation
│   ├── phase5_competitive_switches.py  # Competitive-binding switch identification
│   ├── phase6_integration.py           # Cross-phase integration & hypothesis testing
│   └── utils_power_analysis.py         # Statistical power simulation utilities
│
├── results/                            # ★ Key results organized by phase
│   ├── phase1_disorder/                # Disorder predictions, charge patterning
│   ├── phase2_slim_scanning/           # SLiM hits, conservation, pathway enrichment
│   ├── phase3_structural/              # Accessibility, interactome (GraphML), network metrics
│   ├── phase4_interactome/             # Community detection, robustness, heat diffusion
│   ├── phase5_switches/                # Switch candidates, H2/H3 test results
│   └── phase6_integration/             # Final summary, hypothesis results, Table 1 data
│
├── phase1/ – phase6/                   # Original pipeline directories (run_all.py entry points)
│   ├── *.py                            # Phase-specific scripts (executed by run_all.py)
│   ├── results/                        # Phase outputs (generated during pipeline run)
│   └── plots/                          # Phase-specific visualizations
│
├── utils/                              # Shared utilities
│   ├── __init__.py
│   └── power_analysis.py               # Power simulation for Mann-Whitney U
│
└── docs/                               # Working documents & protocols
    ├── methods-protocol.md             # Detailed methods protocol
    ├── research-proposal.md            # Original research proposal
    └── execution-checklist.md          # Phase execution tracking
```

### Quick Navigation for Reviewers

| I want to... | Go to |
|--------------|-------|
| Read the paper | [`manuscript/research_paper.md`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/manuscript/research_paper.md) |
| View main figures | [`figures/main/`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/main) |
| View supplementary figures | [`figures/supplementary/`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/supplementary) |
| See input sequences | [`data/sequences/`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/data/sequences) |
| Browse key results | [`results/`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/results) |
| Read analysis scripts | [`scripts/`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/scripts) |
| Reproduce the pipeline | `python run_all.py` (see [Usage](#usage)) |
| Check final statistics | [`results/phase6_integration/hypothesis_summary.json`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/results/phase6_integration/hypothesis_summary.json) |
| View protein summary table | [`results/phase6_integration/table1_protein_summary.csv`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/results/phase6_integration/table1_protein_summary.csv) |
| View network (GraphML) | [`results/phase3_structural/interactome.graphml`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/results/phase3_structural/interactome.graphml) |

---

## Installation

### Prerequisites

- Python 3.11 or higher
- pip package manager
- Internet connection (for IUPred3 API access during Phase 1)

### Setup

```powershell
git clone https://github.com/Yuyutsu01/HSV-CNS-Interactome.git
```

```powershell
cd HSV-CNS-Interactome
```

```powershell
pip install -r requirements.txt
```

### Dependencies

| Package | Version | Purpose |
|---------|---------|---------|
| numpy | ≥ 2.0.0 | Numerical computation |
| scipy | ≥ 1.12.0 | Statistical tests (Mann–Whitney *U*, Fisher's exact) |
| networkx | ≥ 3.2 | Graph construction, community detection, heat diffusion |
| matplotlib | ≥ 3.8.0 | Figure generation (300 DPI publication quality) |
| localcider | ≥ 0.1.21 | IDR charge patterning (FCR, NCPR, κ, Das–Pappu) |
| requests | ≥ 2.31.0 | IUPred3 API access |
| biopython | ≥ 1.83 | Sequence alignment (Needleman–Wunsch) |

---

## Usage

### Run the Full Pipeline

```powershell
python run_all.py
```

### Run from a Specific Phase

```powershell
python run_all.py --phase 3
```

### Verify All Outputs Exist (Without Running)

```powershell
python run_all.py --check
```

### Expected Output

```
HSV-CNS-Interactome Analysis Pipeline

Running phases 1–6 (6 phases)

Pipeline Summary
  Phase 1: IDR Prediction & Charge Patterning ... PASS
  Phase 2: SLiM Scanning & Conservation ... PASS
  Phase 3: Structural Context & Interactome ... PASS
  Phase 4: Network Analysis & Perturbation ... PASS
  Phase 5: Competitive Binding & Switches ... PASS
  Phase 6: Cross-Phase Integration ... PASS

Total time: ~15 min
```

---

## Pipeline Phases

### Phase 1: IDR Prediction & Charge Patterning

| Item | Detail |
|------|--------|
| **Script** | `phase1/phase1_complete.py` |
| **Input** | Protein sequences (UniProt HSV-1 strain 17) |
| **Methods** | IUPred3 + composition-based + entropy-based disorder; localCIDER charge patterning |
| **Consensus** | ≥ 2/3 methods agree, contiguous ≥ 20 residues |
| **Output** | `phase1/results/disorder_summary_v3.json`, `cider_charge_patterning.json` |

### Phase 2: SLiM Scanning & Composite Scoring

| Item | Detail |
|------|--------|
| **Script** | `phase2/phase2_complete.py` |
| **Input** | Disorder predictions + 196 ELM regex classes |
| **Methods** | Regex scanning → 5-component composite scoring → confidence classification |
| **Scoring** | *S* = 0.30·disorder + 0.20·accessibility + 0.20·conservation + 0.15·flexibility + 0.15·CNS |
| **Output** | `phase2/results/slim_hits_high_confidence.csv`, `conservation_analysis.json` |

### Phase 3: Structural Accessibility & Interactome

| Item | Detail |
|------|--------|
| **Script** | `phase3/phase3_structural.py` |
| **Input** | Scored SLiM hits + GTEx brain TPM data |
| **Methods** | Emini + IUPred3 + GOR IV accessibility; bipartite network construction |
| **Output** | `phase3/results/interactome.graphml`, `interactome_edges.csv`, `hypothesis_test_h1.json` |

### Phase 4: Network Analysis & Perturbation

| Item | Detail |
|------|--------|
| **Script** | `phase4/phase4_complete.py` |
| **Input** | Bipartite interactome from Phase 3 |
| **Methods** | Community detection (greedy modularity, label propagation); robustness analysis; heat diffusion (α = 0.3) |
| **Output** | `phase4/results/community_detection.json`, `heat_diffusion_perturbation.json` |

### Phase 5: Competitive-Binding Switches

| Item | Detail |
|------|--------|
| **Script** | `phase5/phase5_switches.py` |
| **Input** | SLiM hits + accessibility data |
| **Methods** | Pairwise competition scoring → multi-criteria filtering → functional classification |
| **Criteria** | *C* > 0.35, different classes/pathways, distance ≤ 10 residues, ≥ 3/8 supporting criteria |
| **Output** | `phase5/results/switch_candidates.csv`, `hypothesis_h2_switches.json`, `hypothesis_h3_cns_switches.json` |

### Phase 6: Cross-Phase Integration

| Item | Detail |
|------|--------|
| **Script** | `phase6/phase6_integration.py` |
| **Input** | All prior phase outputs |
| **Methods** | H1–H3 hypothesis testing (Mann–Whitney *U*, Fisher's exact); post-hoc power simulation (10,000 iterations) |
| **Output** | `phase6/results/hypothesis_summary.json`, `table1_protein_summary.csv` |

---

## Data

### Target Proteins (Neurovirulence Determinants)

| Protein | Gene | UniProt | Length | Function |
|---------|------|---------|--------|----------|
| ICP34.5 | RL1 | [P36313](https://www.uniprot.org/uniprot/P36313) | 248 aa | Beclin-1 binding (autophagy inhibition) + PP1α recruitment (translation restoration) |
| US3 | US3 | [P04413](https://www.uniprot.org/uniprot/P04413) | 481 aa | PKA-mimetic kinase (BAD phosphorylation, anti-apoptosis) |
| pUL37 | UL37 | [P10218](https://www.uniprot.org/uniprot/P10218) | 1,123 aa | Deamidase (TRAF6/TRAF3 inactivation, innate immune evasion) |

### Control Proteins

| Protein | Gene | UniProt | Length | Category |
|---------|------|---------|--------|----------|
| ICP22 | US1 | [P04291](https://www.uniprot.org/uniprot/P04291) | 420 aa | Immediate-early |
| ICP27 | UL54 | [P10238](https://www.uniprot.org/uniprot/P10238) | 512 aa | Immediate-early |
| UL42 | UL42 | [P10226](https://www.uniprot.org/uniprot/P10226) | 334 aa | DNA replication |
| VP11/12 | UL46 | [O09800](https://www.uniprot.org/uniprot/O09800) | 511 aa | Tegument |
| VP16 | UL48 | [P06492](https://www.uniprot.org/uniprot/P06492) | 490 aa | Tegument |
| VP22 | UL49 | [P10216](https://www.uniprot.org/uniprot/P10216) | 596 aa | Tegument |
| gD | US6 | [Q05059](https://www.uniprot.org/uniprot/Q05059) | 394 aa | Glycoprotein |
| ICP8 | UL29 | [P04296](https://www.uniprot.org/uniprot/P04296) | 1,196 aa | DNA replication |

---

## Results Summary

### Protein Characteristics

| Protein | IDR % | HC SLiMs | Switches | H1 Score | CNS-WD | Pathways |
|---------|-------|----------|----------|----------|--------|----------|
| **ICP34.5** | **64.9** | **64** | **177** | **0.757** | **11.75** | **23** |
| **US3** | **26.6** | **59** | **267** | **0.554** | **5.28** | **24** |
| **pUL37** | **12.9** | **41** | **147** | **0.419** | **2.73** | **17** |
| ICP22 | 56.2 | 160 | 1,275 | 0.862 | 16.77 | 38 |
| ICP27 | 49.2 | 89 | 351 | 0.777 | 13.74 | 32 |
| UL42 | 29.9 | 69 | 803 | 0.959 | 14.40 | 25 |
| VP11/12 | 20.9 | 63 | 340 | 0.844 | 11.67 | 23 |
| VP16 | 18.2 | 42 | 169 | 0.778 | 9.00 | 26 |
| VP22 | 4.5 | 2 | 0 | 0.152 | 1.10 | 2 |
| gD | 8.1 | 22 | 133 | 0.623 | 3.58 | 13 |
| ICP8 | 3.5 | 15 | 33 | 0.385 | 1.85 | 11 |

**Bold** = neurovirulence target proteins. HC = high confidence. CNS-WD = CNS-weighted degree.

### Statistical Power

| Parameter | Value |
|-----------|-------|
| Sample sizes | *n*_target = 3, *n*_control = 8 |
| Minimum detectable effect (80% power) | Cohen's *d* = 2.25 |
| H1 achieved power | 11.6% |
| H2 achieved power | 23% |
| Random seed | 42 |
| Permutations | 10,000 |

---

## Figures

### Main Figures

| Figure | Description | File |
|--------|-------------|------|
| Figure 1 | IDR–SLiM landscape: disorder fractions, SLiM confidence, charge patterning, scoring weights | [`figures/main/Figure1_IDR_SLiM_landscape.png`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/main/Figure1_IDR_SLiM_landscape.png) |
| Figure 2 | CNS-weighted interactome: network degree, H1 scores, H3 CNS fractions, power curves | [`figures/main/Figure2_Interactome_Hypotheses.png`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/main/Figure2_Interactome_Hypotheses.png) |

### Supplementary Figures

| Figure | Description | File |
|--------|-------------|------|
| S1 | Per-protein SLiM exposure classification | [`figures/supplementary/FigureS1_SLiM_exposure.png`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/supplementary/FigureS1_SLiM_exposure.png) |
| S2 | Network robustness (targeted vs. random node removal) | [`figures/supplementary/FigureS2_network_robustness.png`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/supplementary/FigureS2_network_robustness.png) |
| S3 | Community detection and module composition | [`figures/supplementary/FigureS3_community_detection.png`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/supplementary/FigureS3_community_detection.png) |
| S4 | Heat diffusion perturbation analysis | [`figures/supplementary/FigureS4_heat_diffusion.png`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/supplementary/FigureS4_heat_diffusion.png) |
| S5 | Pathway enrichment across all 11 proteins | [`figures/supplementary/FigureS5_pathway_diversity.png`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/figures/supplementary/FigureS5_pathway_diversity.png) |

All figures generated at **300 DPI** using matplotlib.

---

## Computational Environment

| Component | Version |
|-----------|---------|
| Python | 3.11.8 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
| NetworkX | 3.6.1 |
| localCIDER | 0.1.21 |
| matplotlib | 3.8+ |
| OS | Windows 11 |
| Hardware | AMD Ryzen 7 7840HS, 16 GB RAM |
| Random seed | 42 (all stochastic procedures) |
| Pipeline runtime | ~15 minutes |

---

## Citation

If you use this work, please cite:

```bibtex
@software{raikwar2026hsv_cns_interactome,
  author    = {Raikwar, Shiva},
  title     = {{SLiM-Mediated Host Manipulation by HSV-1 Neurovirulence
                Proteins: A Computational Interactome Analysis}},
  year      = {2026},
  url       = {https://github.com/Yuyutsu01/HSV-CNS-Interactome},
  version   = {1.0.0}
}
```

See also [`CITATION.cff`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/CITATION.cff) for machine-readable citation metadata.

---

## Contributing

See [`CONTRIBUTING.md`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/CONTRIBUTING.md) for guidelines on:
- Fork/branch/PR workflow
- Development setup
- Code standards (Python 3.11+, seed = 42)
- Adding new analysis phases

---

## License

This project is licensed under the MIT License — see [`LICENSE`](https://github.com/Yuyutsu01/HSV-CNS-Interactome/blob/HEAD/LICENSE) for details.
