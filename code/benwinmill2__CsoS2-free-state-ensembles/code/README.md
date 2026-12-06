# Do Predicted Free-State Ensembles of CsoS2 Sample the Bound Conformation of the [IV]TG Motifs?

A quantitative structural biology benchmark evaluating whether computational free-state ensembles of the intrinsically disordered carboxysome scaffold **CsoS2** pre-organize the bound backbone conformations of its conserved C-terminal `[IV]TG` hooks observed in cryo-EM structure **8B12**.

## Background & Research Question
CsoS2 (`UniProt: O05041`, `DisProt: DP02995`) is an intrinsically disordered protein essential for α-carboxysome assembly and size regulation. In cryo-EM structure `8B12` (Chain X), C-terminal segments of CsoS2 bind CsoS1A shell hexamers via conserved `ITG` motifs (`I713`, `I724`, `I795`, `I806`, and `I848`), forming hydrogen bonds with shell residues `Ala78`, `His79`, and `Ile80`.

**Research Question:** Do predicted free-state conformational ensembles from the Protein Ensemble Database pre-form the bound-like local geometry of these `ITG` hooks (**conformational selection**), or is the bound turn virtually absent until CsoS2 contacts the shell (**shell-templated induced fit**)? Secondarily, how do local motif sampling and global chain dimensions vary between physics-based coarse-grained models and ML ensemble generators?

## Methods
1. **Experimental Reference (`8B12`):** Extracted bound C-terminal CsoS2 fragments (Chain X) and defined motif windows (`motif ± 3` residues, clipped to resolved fragment boundaries: **7 residues** for `I713`; **9 residues** for `I724`, `I795`, and `I806`).
2. **Free-State PED Ensembles (`604–839` construct, 100 models each = 600 models):**
   - **ML Generators:** `IDPForge` (`PED25955`), `AFX-IDPCG` (`PED13467`), `AFFLECTO-FRESA` (`PED14263`), `COCOEMU` (`PED26154`)
   - **Physics-Based Coarse-Grained (Physics-CG):** `HyRes` (`PED07660`), `bAIes` (`PED10105`)
3. **Structural Observables:**
   - **Window Backbone Kabsch RMSD (`N, CA, C, O`):** Vectorized SVD Kabsch alignment comparing true motif windows against non-overlapping arbitrary same-length windows within each ensemble as an internal length-matched control.
   - **Joint Backbone Dihedrals (`φ, ψ`):** Simultaneous 3-residue `I-T-G` Ramachandran agreement within `±35°` (circular angular distance) of the bound `8B12` geometry.
   - **Global Chain Compaction (`Cα` Radius of Gyration, `Rg`):** Per-conformer `Cα` `Rg` across all 236 residues to compare polymer-scale dimensions across modeling paradigms and verify whether local motif sampling depends on global collapse.

## Findings
- **Minimal Local Pre-Organization Across All Methods:** Across all 600 models, 9-residue motif windows (`I724`, `I795`, `I806`) yield median backbone RMSDs of **2.79–3.41 Å**, matching arbitrary length-matched control windows (**3.08–3.43 Å**). Only **0–7%** of models achieve a 9-residue backbone RMSD below `2.0 Å`.
- **Method-Specific Local Shifts:** `AFX-IDPCG` samples lower RMSDs at the shorter 7-residue `I713` window (`median 2.37 Å` vs. `2.90 Å` control; `29% < 2.0 Å`) and shifts downward at `I795` (`2.79 Å` vs. `3.33 Å`), while `HyRes` shows modest downward median shifts across `I713`, `I724`, and `I795` (`2.58–3.01 Å` vs. `2.78–3.16 Å`).
- **Ramachandran Bottleneck at Glycine (0–7% Joint Dihedral Pre-Organization):** While `Ile` and `Thr` occupy standard extended β-strand basins in `8B12`, the conserved `Gly` adopts a strained positive-$\phi$ turn (`φ = +89° to +134°`) rarely sampled in free-state ensembles. Simultaneous 3-residue (`I-T-G`) dihedral matching within `35°` occurs in only **0–7%** of models across every motif and method, supporting a **shell-templated induced-fit** mechanism.
- **Global Dimensions Diverge Sharply Between Paradigms (`p = 2.84 × 10⁻¹¹`):** Physics-CG and ML ensembles exhibit markedly different global chain dimensions (two-sided Mann–Whitney `U = 58341.0`, `p = 2.84 × 10⁻¹¹`, Wasserstein distance `= 8.95 Å`). ML generators cluster in a narrow intermediate `Rg` regime (`40.70–46.21 Å`), whereas the two Physics-CG force fields span opposite extremes of compaction and expansion—demonstrating that this local `ITG` dihedral bottleneck is robust across major differences in global polymer compaction.

| Method | Paradigm | PED Entry | Median `Rg` (Å) | IQR (Å) | Mean `Rg` (Å) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| **`HyRes`** | Physics-CG | `PED07660e001` | 39.86 | 12.91 | 41.58 |
| **`IDPForge`** | ML-Gen | `PED25955e001` | 40.70 | 9.05 | 41.83 |
| **`COCOEMU`** | ML-Gen | `PED26154e001` | 41.13 | 14.36 | 43.30 |
| **`AFFLECTO-FRESA`** | ML-Gen | `PED14263e001` | 44.67 | 12.19 | 45.21 |
| **`AFX-IDPCG`** | ML-Gen | `PED13467e001` | 46.21 | 13.87 | 45.49 |
| **`bAIes`** | Physics-CG | `PED10105e001` | 62.29 | 16.11 | 62.35 |

![Backbone Kabsch RMSD Distributions](https://github.com/benwinmill2/CsoS2-free-state-ensembles/raw/HEAD/results/rmsd_distributions.png)

![Ramachandran Sampling of ITG Motifs](https://github.com/benwinmill2/CsoS2-free-state-ensembles/raw/HEAD/results/itg_ramachandran.png)

![Global Ensemble Compaction Comparison](https://github.com/benwinmill2/CsoS2-free-state-ensembles/raw/HEAD/results/rg_comparison.png)

## Repository Structure
- `CsoS2-free-state-ensembles.ipynb` — End-to-end structural parsing, symmetry contact verification, vectorized Kabsch RMSD, dihedral analysis, `Rg` comparison, and figure generation.
- `data/8B12.cif` — Reference cryo-EM structure.
- `data/ped/manifest.csv` — Metadata manifest for the six `604–839` PED ensembles (raw `.pdb` files excluded via `.gitignore`).
- `results/` — Summary tables (`ped_methods_summary.csv`, `motif_itg_triad_dihedral_match.csv`, `ensemble_rg_distributions.csv`) and figures (`rmsd_distributions.png`, `itg_ramachandran.png`, `rg_comparison.png`).
- `notes.md` — Project log, verified shell contacts, and methodological notes.

## Scope & Limitations
- **Secondary Computational Benchmark:** All six ensembles are computational predictions without paired experimental free-state restraints (e.g., SAXS, NMR chemical shifts, or smFRET) for the isolated `604–839` construct; results characterize inter-method consensus and divergence rather than physical accuracy.
- **Unbound Context & Finite Sampling:** Ensembles represent isolated chains without explicit CsoS1A shell interactions (`100` conformers per entry, bounding resolution of rare `<1%` states).
- **Construct Coverage:** The `604–839` PED construct covers four of the five `8B12`-resolved `ITG` motifs (`I713`, `I724`, `I795`, `I806`) and excludes C-terminal `I848`.
