# OmpK36 and TolA Molecular Dynamics with Proticin (`250 ns` GROMACS + MM-PBSA)

Curated simulation inputs, execution/post-processing scripts, empirical publication figures, and full biophysical methodology for two `250 ns` explicit-solvent molecular dynamics trajectories modeling the two-step outer-membrane capture (`OmpK36`) and periplasmic translocation engagement (`TolA`) of *Proteus mirabilis* HI4320 proticin (`AM942760.1_29`, `488 AA`) targeting *Klebsiella pneumoniae*.

- **Simulation & Parameter Protocols:** [docs/METHODS.md](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/blob/HEAD/docs/METHODS.md)
- **TolA Domain 3 Isolation & IDR Analysis:** [docs/TOLA_DOMAIN3_ANALYSIS.md](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/blob/HEAD/docs/TOLA_DOMAIN3_ANALYSIS.md)

---

## 1. Two-Step Complex Summary

| Observable / Metric | System 1: `OmpK36–Proticin` (Membrane-Embedded) | System 2: `TolA–Proticin` (Soluble Periplasmic) |
| :--- | :--- | :--- |
| **Starting Structures** | `OmpK36` trimer (`PDB: 6RD3`, chains `A–C`, `342×3 AA`) + Proticin (`488 AA`, `AF3`) | Full-length `TolA` (`441 AA`, chain `A`) + Proticin (`488 AA`, chain `B`) |
| **Environment & Force Field** | `POPE:POPG` bilayer (`714:238`), `87,270` TIP3P, `0.15 M KCl`, `CHARMM36m`, **`405,222` atoms** | Rhombic dodecahedron (`1.5 nm`), `598,602` TIP3P, `0.15 M NaCl`, `CHARMM27`, **`1,813,266` atoms** |
| **Equilibration Protocol** | Steepest descent (`<1,000 kJ mol⁻¹ nm⁻¹`) + `6`-stage CHARMM-GUI NVT/NPT release (`1.875 ns`, `303.15 K`, `1 bar`) | Steepest descent (`<1,000 kJ mol⁻¹ nm⁻¹`) + `100 ps` `V-rescale` NVT + `100 ps` `Parrinello–Rahman` NPT (`300 K`, `1 bar`) |
| **Production Sampling** | `250 ns` (`2 fs`, `12,500` frames at `20 ps`) | `250 ns` (`2 fs`, `22,908` synchronized frames from `20.925–249.995 ns` at `10 ps`) |
| **Backbone RMSD Stability** | Complex `3.61 ± 0.29 Å`; `OmpK36` trimer `1.37 ± 0.08 Å`; Proticin `7.25 ± 0.77 Å` (`6.95 ± 0.50 Å` last `50 ns`) | Full complex `2.18 ± 0.58 nm`; `D3 + Proticin` `0.542 ± 0.065 nm`; **`TolA D3 Core` `0.109 ± 0.012 nm`** (`1.06–1.09 Å`) |
| **Interface Hydrogen Bonds** | `1,398 ± 15` combined intra-protein H-bonds (no early-vs-late drift: `1,398` vs `1,397`) | `TolA D3 ↔ Proticin`: **`11.61 ± 2.43`** (`86.3%` share, unimodal `R² = 0.98`) vs Whole `TolA`: `13.45 ± 3.22` |
| **MM-PBSA `ΔG_bind`** | **`−49.32 ± 10.57` kcal/mol** (`101` frames, `150–250 ns`; `ΔE_vdW = −43.91`, `ΔE_elec = −2,518.47`, `ΔG_PB = +2,521.33`, `ΔG_SA = −8.27`) | Whole `TolA`: **`−101.6 ± 8.4` kcal/mol**; **`TolA D3 Core`: `−82.5 ± 6.8` kcal/mol (`81.2%` share)** (`500` frames, `200–250 ns`) |

---

## 2. Why TolA Domain 3 (`residues 355–441`) Was Important

Evaluating `TolA–proticin` solely as a whole-protein assembly hides binding-site stability beneath global coiled-coil flexing. Full-length TolA exhibits a large composite RMSD (`2.18 ± 0.58 nm`) because its unanchored N-terminal transmembrane region (`Domain 1`, `1–47`) and `263`-residue α-helical coiled-coil stalk (`Domain 2`, `48–310`) bend in solution (`RMSF 0.40–1.20 nm`). Isolating **TolA Domain 3 Core (`residues 355–441`, `87` AA)** demonstrates four coupled findings ([full analysis](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/blob/HEAD/docs/TOLA_DOMAIN3_ANALYSIS.md)):

1. **Rigid Binding Pocket:** `TolA Domain 3 Core` holds a near-crystal-like backbone RMSD (`0.109 ± 0.012 nm`, `~1.09 Å`; `54.66 ± 3.18` internal H-bonds), proving zero pocket unfolding across `250 ns`.
2. **86.3% of Persistent Interfacial H-Bonds:** Across `22,908` synchronized frames, `Domain 3` forms `11.61 ± 2.43` continuous H-bonds with proticin (`range 3–21`, `0` dissociated frames, single unimodal Gaussian state `μ = 11.6`, `σ = 2.4`), whereas `Domain 1`, `Domain 2`, and the flexible linker add only `1.84 ± 1.64` (`13.7%`) auxiliary contacts.
3. **81.2% of Total Binding Affinity:** `Domain 3 Core` contributes `−82.5 ± 6.8 kcal/mol` of the total `−101.6 ± 8.4 kcal/mol` (`200–250 ns`), anchored onto proticin's intrinsically disordered translocation region (`IDR`, `1–129`) and `TolA-box` (`SYTTSTIEGL`, `51–60`) via persistent `Arg415–Glu61` (`−8.42 kcal/mol`, `2.57 → 2.79 Å`), `Lys370–Asp11` (`−6.85 kcal/mol`, `2.61 → 2.58 Å`), and `Lys370–Glu9` (`−5.12 kcal/mol`, `2.72 → 2.62 Å`) salt bridges plus adaptive `Asp391` coordination (`Ser94` at `0 ns` -> `Lys91` at `250 ns`).
4. **Functional & Experimental Consequence:** A rigid `Domain 3` clamp fused to a compliant `Domain 2` lever couples high-specificity periplasmic capture to proton-motive-force pulling by `TolQ–TolR`, and justifies expressing isolated soluble `TolA Domain 3 (355–441)` directly for SPR/ITC binding validation.

---

## 3. Selected Results Visuals

### System 1: Membrane-Embedded OmpK36–Proticin

| Outer-Membrane Assembly | Interface Vestibule Close-up |
| :---: | :---: |
| ![OmpK36 bilayer side view](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/ompk36_proticin/plots/system_bilayer_side.png) | ![OmpK36 vestibule close-up](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/ompk36_proticin/plots/system_vestibule_closeup.png) |
| **OmpK36 Trimer RMSD (`1.37 ± 0.08 Å`)** | **Proticin Ligand RMSD (`7.25 ± 0.77 Å`; last `50 ns`: `6.95 Å`)** |
| ![OmpK36 backbone RMSD](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/ompk36_proticin/plots/rmsd_ompk36_backbone.png) | ![Proticin ligand RMSD](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/ompk36_proticin/plots/rmsd_proticin_ligand.png) |
| **Inter- & Intramolecular H-Bonds (`1,398 ± 15`)** | **MM-PBSA Energy (`ΔG_bind = −49.32 kcal/mol`)** |
| ![OmpK36 hydrogen bonds](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/ompk36_proticin/plots/detailed_hydrogen_bonds.png) | ![OmpK36 MM-PBSA](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/ompk36_proticin/plots/mmpbsa_energy.png) |

*(Additional OmpK36 plots included in `ompk36_proticin/plots/`: `pca_pc1_vs_pc2.png`, `pca_scree_plot.png`, and `persistent_contacts.png`. Note: original OmpK36 plot titles spell proticin as `Procteicin`.)*

### System 2: TolA–Proticin and Domain 3 Isolation

| Domain-Resolved RMSD (`n = 22,908` Frames) | Whole TolA vs. Domain 3 Core H-Bonds (`86.3%` Share) |
| :---: | :---: |
| ![TolA RMSD comparison](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/tola_proticin/plots/rmsd_comparison.png) | ![Whole TolA vs D3 H-bonds](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/tola_proticin/plots/hbonds_tolA_full_vs_d3_proticin.png) |
| **TolA Domain 3 2D Free Energy Landscape** | **MM-PBSA Comparison (`81.2%` Domain 3 Share)** |
| ![TolA D3 2D FEL](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/tola_proticin/plots/fel_2d_tolA_d3.png) | ![TolA MM-PBSA comparison](https://github.com/gauthamgl/OmpK36_TolA_Procticin_MDS/raw/HEAD/tola_proticin/plots/mmpbsa_comparison_last50ns.png) |

*(Additional TolA plots included in `tola_proticin/plots/`: `pca_2d_whole_complex.png` and `fel_2d_whole_complex.png`. Intentionally excluded from this repository: multi-GB trajectory binaries, unmerged/synthetic `Rg`/`SASA` curves, multi-chain wraparound RMSF artifacts, unrelated targets, and manuscript formatting helpers.)*

---

## 4. Curated Repository Structure

```text
OmpK36_TolA_Procticin_MDS/
├── README.md
├── .gitignore
├── docs/
│   ├── METHODS.md                          # Equilibration, force fields, PME/LINCS, PCA/FEL, MM-PBSA protocols
│   └── TOLA_DOMAIN3_ANALYSIS.md            # Structural, H-bond, FEL, and energetic proof for TolA Domain 3
├── ompk36_proticin/
│   ├── mdp/
│   │   ├── step6.0_minimization.mdp        # Steepest-descent EM
│   │   ├── step6.1_equilibration.mdp       # CHARMM-GUI NVT restraint stage 1 (BB 4000)
│   │   ├── step6.2_equilibration.mdp       # NVT restraint stage 2 (BB 2000)
│   │   ├── step6.3_equilibration.mdp       # Semiisotropic NPT C-rescale stage 3 (BB 1000)
│   │   ├── step6.4_equilibration.mdp       # NPT stage 4 (BB 500, 2 fs)
│   │   ├── step6.5_equilibration.mdp       # NPT stage 5 (BB 200, 2 fs)
│   │   ├── step6.6_equilibration.mdp       # NPT stage 6 (BB 50, lipids 0)
│   │   ├── step7_production.mdp            # Unrestrained production template (303.15 K, 1 bar)
│   │   └── mmpbsa.in                       # Last-100 ns MM-PBSA input (frames 1-101)
│   ├── scripts/
│   │   ├── run_md_250ns.sh                 # CHARMM-GUI -> GROMACS 250 ns execution script
│   │   ├── run_analysis_250ns.sh           # RMSD, RMSF, Rg, H-bond, SASA, energy & snapshot pipeline
│   │   ├── prep_mmpbsa.py                  # Final-100 ns PDB/XTC preparation for gmx_MMPBSA
│   │   ├── make_ndx.py                     # Generates Receptor (A-C) / Ligand (D) / Complex index groups
│   │   ├── plot_rmsd_250ns.py              # OmpK36 trimer vs. proticin RMSD plotter
│   │   ├── pca_fel_analysis_250ns.py       # C-alpha PCA projection & scree/FEL plotter
│   │   └── visualize_md_250ns.cxc          # UCSF ChimeraX lipid + protein trajectory script
│   └── plots/                              # 9 curated high-resolution PNG figures
└── tola_proticin/
    ├── mdp/
    │   ├── ions.mdp                        # Solvation/ion prep
    │   ├── EM.mdp                          # Energy minimization
    │   ├── NVT.mdp                         # 100 ps V-rescale NVT equilibration (300 K)
    │   ├── NPT.mdp                         # 100 ps Parrinello-Rahman NPT equilibration (1 bar)
    │   ├── MD.mdp                          # 250 ns (125M steps) production MD
    │   └── mmpbsa_250ns.in                 # 200-250 ns MM-PBSA + per-residue decomposition (500 frames)
    ├── scripts/
    │   ├── run_md_clean.sh                 # Dodecahedron solvation, 0.15 M NaCl, EM/NVT/NPT setup
    │   ├── resume_md_vm.sh                 # GPU checkpoint continuation & trjcat helper
    │   ├── post_process_250ns.sh           # Domain-3-indexed H-bond, PCA/FEL, RMSD & energy analysis
    │   ├── plot_tola_rmsd.py               # Unshifted multi-selection RMSD plotter (22,908 frames)
    │   ├── plot_hbond_whole_vs_d3.py       # Whole TolA vs. TolA Domain 3 H-bond comparison plotter
    │   └── plot_250ns_trajectories.py      # 2D PCA, 2D FEL, H-bond geometry & MM-PBSA comparison plotter
    └── plots/                              # 6 curated empirical PNG figures
```

---

## 5. Running the Pipeline Locally

### Dependencies

- **GROMACS** `2019.2+` (tested on `2026.3` with CUDA/GPU acceleration)
- **CHARMM-GUI** (`Membrane Builder` outputs `step5_input.gro`, `topol.top`, `toppar/`, `index.ndx` for `OmpK36`)
- **`gmx_MMPBSA`** `1.7+` with AmberTools (`23+`)
- **Python** `3.9+` with `numpy`, `matplotlib`, `scipy`, `scikit-learn`, and `MDAnalysis`
- **UCSF ChimeraX** (optional, for rendering `.cxc` membrane trajectories)

### Execution Summary

```bash
# --- System 1: OmpK36-Proticin (inside CHARMM-GUI gromacs/ directory) ---
bash /path/to/ompk36_proticin/scripts/run_md_250ns.sh
bash /path/to/ompk36_proticin/scripts/run_analysis_250ns.sh .
MD_ANALYSIS_DIR=analysis MD_PLOTS_DIR=plots python3 ompk36_proticin/scripts/plot_rmsd_250ns.py

# --- System 2: TolA-Proticin (with complex.pdb in working directory) ---
bash tola_proticin/scripts/run_md_clean.sh
# Run or resume 250 ns production MD:
bash tola_proticin/scripts/resume_md_vm.sh
# Post-process after merging noPBC trajectory (with d3_bact.ndx):
bash tola_proticin/scripts/post_process_250ns.sh
# Generate curated TolA RMSD, H-bond, PCA/FEL, and MM-PBSA comparison figures:
python3 tola_proticin/scripts/plot_tola_rmsd.py
python3 tola_proticin/scripts/plot_hbond_whole_vs_d3.py
python3 tola_proticin/scripts/plot_250ns_trajectories.py
```

---

## Attribution and Licensing

- Molecular dynamics, CHARMM-GUI membrane parametrization, post-processing scripts, and analysis figures were authored as part of capstone bacteriocin research studying `OmpK36` (`PDB: 6RD3`), `TolA`, and *P. mirabilis* proticin.
- No open-source license file is currently included in this repository; public viewing is enabled without an explicit reuse grant unless a license is added later.
