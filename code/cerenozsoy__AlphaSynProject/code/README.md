# Alpha-Synuclein Conformational Dynamics

**Computational Research Project | In Progress**

A computational investigation of human wild-type alpha-synuclein using the CALVADOS2 coarse-grained molecular dynamics model.

## 1. Project Overview

Alpha-synuclein (α-synuclein) is an intrinsically disordered protein associated with Parkinson's disease and other synucleinopathies.

This project aims to investigate the conformational dynamics of human wild-type alpha-synuclein and explore how its initial conformational state influences its structural behavior.

Long-term objectives include:
- Characterizing alpha-synuclein conformational ensembles.
- Investigating intermolecular interactions and oligomer formation.
- Identifying potential aggregation-related regions.
- Exploring computational protein binder and inhibitor design.

## 2. Protein System

| Property | Description |
|---|---|
| Protein | Human alpha-synuclein |
| UniProt accession | P37840 |
| Organism | Homo sapiens |
| Sequence length | 140 amino acids |
| Variant | Wild type (WT) |
| Coarse-grained representation | One bead per residue |
| Number of beads | 140 |
| Number of molecules | 1 |

The amino acid sequence was obtained from UniProt P37840.

Both terminal charges are enabled. N-terminal acetylation and other post-translational modifications are not included in the current model.

## 3. Computational Methods

The project uses:

- **CALVADOS2:** Coarse-grained implicit-solvent protein modeling.
- **OpenMM:** Molecular dynamics and energy minimization.
- **MDTraj:** Trajectory analysis and structural measurements.
- **Python:** Simulation preparation and data processing.
- **NumPy and Pandas:** Numerical analysis.
- **Matplotlib:** Scientific visualization.

### Software versions

| Software | Version |
|---|---|
| Python | 3.11 |
| CALVADOS | 0.9.1 |
| OpenMM | 8.2.0 |
| MDTraj | 1.11 |
| MDAnalysis | 2.9 |

CALVADOS source commit:

`df7d12a3428a0151a9c4683e1300e086d67d8fa5`

## 4. Initial Conformation Models

Two initial configurations were prepared using the same alpha-synuclein WT sequence.

**Compact configuration**

The protein was initially placed on a compact three-dimensional serpentine grid using the CALVADOS default protein initialization method.

**Linear configuration**

A custom Python subclass of the CALVADOS Protein component was used to generate an extended linear initial chain.

Both models contain 140 coarse-grained beads and use identical physical simulation parameters.

## 5. Simulation Parameters

| Parameter | Value |
|---|---:|
| Temperature | 310 K |
| pH | 7.4 |
| Ionic strength parameter | 0.049 |
| Simulation box | 109.64 × 109.64 × 109.64 nm |
| Time step | 0.01 ps |
| Friction coefficient | 0.01 ps⁻¹ |
| LJ cutoff | 2.0 nm |
| Electrostatic cutoff | 4.0 nm |
| Simulation steps | 70,000 |
| Simulation duration | 700 ps (0.7 ns) |
| Trajectory saving interval | 7,000 steps |
| Saved frames | 10 |
| Platform | CPU |

Both systems underwent OpenMM energy minimization using a tolerance of 0.1 kJ mol⁻¹ nm⁻¹ before the pilot simulations.

## 6. Preliminary Results

Two pilot simulations were completed:

- Compact initial configuration: 0.7 ns.
- Linear initial configuration: 0.7 ns.

### Radius of Gyration (Rg)

| Measurement | Compact | Linear |
|---|---:|---:|
| Minimized initial Rg (nm) | 1.338 | 15.349 |
| Mean trajectory Rg (nm) | 2.309 | 3.683 |
| Final Rg (nm) | 2.102 | 2.720 |

Mean trajectory values were calculated from the 10 saved frames between 70 and 700 ps.

### End-to-End Distance

| Measurement | Compact | Linear |
|---|---:|---:|
| Final end-to-end distance (nm) | 2.628 | 5.348 |

### RMSD Relative to Minimized Initial Structure

| Measurement | Compact | Linear |
|---|---:|---:|
| Mean RMSD (nm) | 2.119 | 12.878 |
| Maximum RMSD (nm) | 2.982 | 15.178 |
| Final RMSD (nm) | 2.257 | 14.458 |

RMSD was calculated using MDTraj, with each model's minimized initial structure as its reference.

### Preliminary Interpretation

The linearly initialized alpha-synuclein chain exhibited a pronounced reduction in global chain dimensions during the short pilot simulation.

The compactly initialized chain showed smaller changes in its radius of gyration.

These observations suggest that the initial conformation can influence early-time structural relaxation.

However, these results do not establish equilibrium conformational ensembles or biological aggregation mechanisms.

## 7. Analysis Files

The repository includes:

| File | Description |
|---|---|
| `rg_vs_time.png` | Radius of gyration comparison |
| `end_to_end_vs_time.png` | End-to-end distance comparison |
| `rmsd_vs_time.png` | RMSD relative to first saved frame |
| `rmsd_from_minimized.png` | RMSD relative to minimized starting structures |
| `initial_trajectory_comparison.csv` | Combined Rg and end-to-end data |
| `rmsd_comparison.csv` | First-frame-referenced RMSD |
| `rmsd_from_minimized.csv` | Minimized-reference RMSD |


### Figures

**Radius of gyration**

![Rg comparison](https://github.com/cerenozsoy/AlphaSynProject/raw/HEAD/single_IDR/analysis/rg_vs_time.png)

**End-to-end distance**

![End-to-end comparison](https://github.com/cerenozsoy/AlphaSynProject/raw/HEAD/single_IDR/analysis/end_to_end_vs_time.png)

**RMSD relative to first saved frame**

![RMSD comparison](https://github.com/cerenozsoy/AlphaSynProject/raw/HEAD/single_IDR/analysis/rmsd_vs_time.png)

**RMSD relative to minimized starting structures**

![Minimized reference RMSD](https://github.com/cerenozsoy/AlphaSynProject/raw/HEAD/single_IDR/analysis/rmsd_from_minimized.png)

## 8. Limitations

The current findings are preliminary computational observations.

- Only one independent trajectory was performed for each initial configuration.
- Each pilot simulation covered 0.7 ns.
- Ten trajectory frames were saved per simulation.
- Independent replicas and longer simulations are required.
- Convergence and equilibrium behavior have not been established.
- Oligomer formation and aggregation were not simulated in this stage.
- No experimental validation has been performed.

The results should not be interpreted as evidence of a confirmed disease mechanism or aggregation pathway.

## 9. Future Directions

Planned research steps include:

1. Perform independent simulation replicas.
2. Extend monomer simulations and assess conformational sampling.
3. Investigate residue-residue contacts and sequence-dependent interactions.
4. Develop multi-chain alpha-synuclein oligomer models.
5. Identify potential aggregation-related interaction regions.
6. Explore computational binder and inhibitor design.

## 10. Reproducibility and Data Sources

The Conda environment specification is provided in `environment.yml`.

Protein sequence:
- UniProt P37840: https://www.uniprot.org/uniprotkb/P37840/entry

CALVADOS software:
- https://github.com/KULL-Centre/CALVADOS

Residue parameters:
- Original CALVADOS2 single-IDR example input.
- https://github.com/KULL-Centre/CALVADOS/tree/df7d12a3428a0151a9c4683e1300e086d67d8fa5/examples/single_IDR/input

The residue parameter file was verified to be identical to the upstream file.

## 11. References

1. Tesei, G., Schulze, T. K., Crehuet, R., & Lindorff-Larsen, K. (2021). Accurate model of liquid-liquid phase behavior of intrinsically disordered proteins from optimization of single-chain properties. *PNAS, 118*(44), e2111696118. https://doi.org/10.1073/pnas.2111696118

2. Tesei, G., & Lindorff-Larsen, K. (2022). Improved predictions of phase behaviour of intrinsically disordered proteins by tuning the interaction range. *Open Research Europe, 2*, 94. https://doi.org/10.12688/openreseurope.14967.2

3. Cao, F., von Bülow, S., Tesei, G., & Lindorff-Larsen, K. (2024). A coarse-grained model for disordered and multi-domain proteins. *Protein Science, 33*(11), e5172. https://doi.org/10.1002/pro.5172

4. von Bülow, S., Yasuda, Y., Cao, F., et al. (2025). Software package for simulations using the coarse-grained CALVADOS model. https://doi.org/10.48550/arXiv.2504.10408

5. Dewison, K. M., Taylor, A. I. P., Brockwell, D. J., & Radford, S. E. (2025). Mapping the role of monomer conformation in the amyloid formation of α-synuclein splice variants. *Journal of the American Chemical Society, 147*(44), 40519–40536. https://doi.org/10.1021/jacs.5c12366

---

**Project status:** Active development. Further simulations, independent replicas, and validation are planned.
