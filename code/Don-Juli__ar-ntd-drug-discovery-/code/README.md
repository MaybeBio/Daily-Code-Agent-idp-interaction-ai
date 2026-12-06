
## ar-ntd-drug-discovery-
An ensemble-aware, volatility-filtered computational drug discovery pipeline targeting the intrinsically disordered N-Terminal Domain of the Human Androgen Receptor (AR-NTD, UniProt: P10275), featuring MoRF pocket detection, ADME-T/QED profiling, PAINS/BRENK/NIH screening, and MMFF94-refined 3D conformer ensembles.


![Target](https://shields.io)

An ensemble-aware, volatility-filtered computational drug discovery pipeline targeting the **Human Androgen Receptor N-Terminal Domain (AR-NTD)** (UniProt: `P10275`).

---

## Overview & Scientific Rationale

The **Androgen Receptor (AR)** is a primary oncogenic driver in prostate cancer, including castration-resistant prostate cancer (CRPC). While existing therapies target the structured C-terminal Ligand-Binding Domain (LBD), resistance frequently emerges via splice variants (such as **AR-V7**) that lack the LBD entirely while retaining the active **N-Terminal Domain (NTD)**.

Because the AR-NTD is an **intrinsically disordered region (IDR)** lacking a stable tertiary crystal structure, traditional static structure-based drug design fails. This pipeline addresses that challenge through a five-phase workflow that locates transiently structured hydrophobic pockets (**Molecular Recognition Features / MoRFs**), filters candidate ligands for drug-likeness and safety, and models conformational flexibility across multi-state 3D ensembles.

---

## Pipeline Architecture

### Phase 1: Genomic Mining & Dual Disorder / MoRF Profiling
* **Dynamic Target Retrieval**: Queries the UniProt REST API (`P10275.json`) for the canonical Human Androgen Receptor sequence (`920 aa`), with offline local JSON and hardcoded canonical sequence fallbacks.
* **Tau-1 Isolation**: Extracts the **Tau-1 transactivation sub-domain** (residues `101–370`).
* **Sliding-Window Analysis**: Evaluates a 9-residue sliding window combining the **Kyte-Doolittle hydrophobicity scale** (threshold `> 0.35`) with a specialized **IDR disorder propensity scale** to identify hydrophobic MoRF binding pockets embedded inside flexible regions (`58` MoRF residues flagged).

### Phase 2: Scaffold Physicochemical Filtering, QED & BBB Permeability
* **Descriptor Profiling**: Converts candidate SMILES into RDKit 2D molecular graphs to compute Molecular Weight (MW), LogP, Hydrogen Bond Donors/Acceptors (HBD/HBA), and Topological Polar Surface Area (TPSA).
* **ADME & CNS Risk Assessment**:
  * Estimates aqueous solubility (\(\log S\)) via empirical **ESOL** modeling (Delaney, 2004).
  * Evaluates **Blood-Brain Barrier (BBB)** penetrance thresholds (`TPSA < 90 Å²`, `MW < 450`, `1.0 ≤ LogP ≤ 4.5`, `HBD ≤ 3`) to flag central nervous system (CNS) side-effect risks.
  * Scores drug-likeness via **Lipinski’s Rule of 5** and **QED** (Quantitative Estimate of Drug-likeness).

### Phases 3 & 4: Virtual Library Screening & Toxicophore Filtering
* **Morgan Fingerprinting**: Generates 2048-bit circular Morgan fingerprints (`radius=2`) to rank virtual analogs by **Tanimoto similarity** against the engineered lead (`threshold ≥ 0.35`).
* **Multi-Gate Structural Alerts**: Screens candidates against RDKit `FilterCatalog` rulesets:
  * **PAINS** (Pan-Assay Interference Compounds)
  * **BRENK** (Unstable or chemically reactive moieties)
  * **NIH** (Toxicological fragments)
* Only candidates passing all three toxicity catalogs (**zero alerts**) and the similarity threshold advance.

### Phase 5: Bi-Directional Ensemble Generation, MMFF94 Refinement & Volume Estimation
* **3D Backbone Modeling**: Queries AlphaFold DB (`AF-P10275-F1`) for experimental/predicted \(C_\alpha\) coordinates, falling back to a sterically constrained **self-avoiding random walk** (\(3.8\text{ \AA}\) virtual \(C_\alpha\) bond spacing) when disordered regions lack static coordinates.
* **Conformer Perturbation & Force-Field Minimization**: Generates **5 distinct conformational states** via correlated elastic-network perturbations, maps \(C_\alpha\) traces onto full-atom peptide backbones, and refines geometry using the **MMFF94 force field**.
* **Pocket Volume Estimation**: Computes principal moments of inertia (PCA covariance) to estimate the bounding ellipsoid pocket volume (\(\text{\AA}^3\)) for each conformer state (`~1425–1532 Å³`).

---

## Repository Structure

```text
ar-ntd-drug-discovery/
├── data/
│   └── P10275.json                  # Cached UniProtKB/Swiss-Prot entry for Human AR
├── src/
│   ├── __init__.py
│   ├── phase1_genomics.py           # UniProt mining, Tau-1 isolation, MoRF & disorder profiling
│   ├── phase2_physicochem.py        # RDKit descriptors, ESOL LogS, QED, BBB permeability
│   ├── phase3_4_screening.py        # Morgan fingerprints, Tanimoto, PAINS/BRENK/NIH filters
│   ├── phase5_ensemble.py           # SARW/AlphaFold conformers, MMFF94 minimization & volume
│   └── visualization.py             # Matplotlib/Seaborn dashboards & CSV/XYZ asset exporters
├── output/                          # Generated CSV tables, XYZ coordinates, and PNG plots
├── main.py                          # Master execution & asset validation script
├── requirements.txt                 # Python package dependencies
└── README.md                        # Project documentation
```

---




