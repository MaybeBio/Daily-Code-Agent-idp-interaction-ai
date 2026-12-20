# Output Format and Interpretation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [run_peptron_infer.sh](run_peptron_infer.sh)

</details>



This page documents the structure and format of outputs produced by the PepTron inference pipeline, including the directory organization, file formats, and interpretation of ensemble conformations. For information about configuring inference parameters, see [Inference Configuration](#6.1). For details on the execution of the pipeline stages, see [Inference Pipeline Stages](#6.2).

## Purpose and Scope

The PepTron inference pipeline generates three types of outputs:
1. Raw PyTorch tensor files (`.pt`) containing model predictions
2. Multi-model PDB trajectory files containing ensemble conformations
3. Filtered PDB trajectory files containing only physically plausible conformations

This page provides a technical specification of these output formats, their directory organization, and how to interpret the generated protein structure ensembles.

## Output Directory Structure

The inference pipeline creates a hierarchical directory structure under the path specified by `config.inference.results_path`:

```mermaid
graph TD
    Root["results_path/<br/>(Base Directory)"]
    
    Root --> RawPT["*.pt files<br/>(Raw Model Outputs)"]
    Root --> Ensembles["ensembles/<br/>(Converted Structures)"]
    Root --> Physical["physical_ensembles/<br/>(Filtered Structures)"]
    
    RawPT --> PTFile["<protein_name>.pt<br/>PyTorch tensors"]
    Ensembles --> PDBFile["<protein_name>.pdb<br/>Multi-model PDB"]
    Physical --> FilteredPDB["<protein_name>_filtered.pdb<br/>Validated PDB"]
    
    PTFile -.->|"peptron.pt_to_structure"| PDBFile
    PDBFile -.->|"filter_unphysical_traj"| FilteredPDB
```

**Sources:** [run_peptron_infer.sh:12-39]()

### Directory Creation and Population

| Directory | Created By | Contains | Format |
|-----------|-----------|----------|---------|
| `results_path/` | `peptron.infer` | Raw model outputs | `.pt` (PyTorch tensors) |
| `results_path/ensembles/` | `peptron.pt_to_structure` | Ensemble trajectories | Multi-model PDB files |
| `results_path/physical_ensembles/` | User script | Filtered trajectories | Multi-model PDB files |

The base directory is populated during model inference. The `ensembles/` subdirectory is created by the structure conversion module [run_peptron_infer.sh:27-29](). The `physical_ensembles/` subdirectory must be created manually if filtering is desired [run_peptron_infer.sh:32]().

**Sources:** [run_peptron_infer.sh:12-39]()

## Raw Model Outputs

### PyTorch Tensor Files

The `peptron.infer` module saves raw model predictions as PyTorch tensor files in the base results directory. Each file is named `<protein_name>.pt`, where `<protein_name>` corresponds to the `name` column in the input CSV file.

```mermaid
graph LR
    InputCSV["Input CSV<br/>name, seqres"]
    InferModule["peptron.infer<br/>Diffusion Model"]
    TensorFile["<name>.pt<br/>PyTorch Tensors"]
    
    InputCSV -->|"name column"| InferModule
    InferModule -->|"saves to results_path/"| TensorFile
    
    TensorFile --> Coords["Atom Coordinates<br/>(N × samples × atoms × 3)"]
    TensorFile --> Metadata["Additional Tensors<br/>(model-specific)"]
```

### Tensor Structure

Each `.pt` file contains PyTorch tensors representing the predicted atomic coordinates for the generated ensemble. The exact tensor structure depends on the model architecture and inference configuration parameters:

| Parameter | Configuration Key | Effect on Output |
|-----------|------------------|------------------|
| Number of samples | `config.inference.samples` | Number of conformations per protein |
| Inference steps | `config.inference.steps` | Diffusion denoising iterations |

The number of samples determines the ensemble size. With `samples=10` [run_peptron_infer.sh:24](), each protein will have 10 different predicted conformations representing structural heterogeneity.

**Sources:** [run_peptron_infer.sh:16-25]()

## Ensemble PDB Files

### Structure Conversion Process

The `peptron.pt_to_structure` module converts raw PyTorch tensors to standard PDB format [run_peptron_infer.sh:27-29](). This conversion operates in parallel using half the available CPU cores for efficiency.

```mermaid
graph LR
    PTFiles["results_path/*.pt<br/>Raw Tensors"]
    Converter["peptron.pt_to_structure<br/>-p N/2 workers"]
    PDBFiles["ensembles/*.pdb<br/>Multi-model PDB"]
    
    PTFiles -->|"input (-i)"| Converter
    Converter -->|"output (-o)"| PDBFiles
    
    PDBFiles --> Model1["MODEL 1<br/>Conformation 1"]
    PDBFiles --> Model2["MODEL 2<br/>Conformation 2"]
    PDBFiles --> ModelN["MODEL N<br/>Conformation N"]
```

### Multi-Model PDB Format

Each output PDB file contains multiple `MODEL` records, with each model representing one conformation from the ensemble:

```
MODEL        1
ATOM      1  N   MET A   1      10.123  20.456  30.789  1.00  0.00           N
ATOM      2  CA  MET A   1      11.234  21.567  31.890  1.00  0.00           C
...
ENDMDL
MODEL        2
ATOM      1  N   MET A   1      10.234  20.567  30.890  1.00  0.00           N
ATOM      2  CA  MET A   1      11.345  21.678  31.901  1.00  0.00           C
...
ENDMDL
```

The number of `MODEL` records equals the `samples` parameter specified during inference [run_peptron_infer.sh:24](). Each model represents a plausible conformation sampled from the learned distribution over protein structures.

**Sources:** [run_peptron_infer.sh:27-29]()

## Physical Filtering

### Filtering Pipeline

The optional filtering stage removes conformations that violate basic physical constraints using the `peptron.utils.filter_unphysical_traj` module [run_peptron_infer.sh:31-39]().

```mermaid
graph TD
    Input["ensembles/*.pdb<br/>All Conformations"]
    Filter["filter_unphysical_traj<br/>Physical Validation"]
    Output["physical_ensembles/*_filtered.pdb<br/>Valid Conformations"]
    
    Input -->|"--trajectory"| Filter
    Filter -->|"--outfile"| Output
    
    Filter --> Check1["Bond Length<br/>Validation"]
    Filter --> Check2["Steric Clash<br/>Detection"]
    Filter --> Check3["Geometry<br/>Constraints"]
    
    Check1 --> Pass["Pass: Include in Output"]
    Check2 --> Pass
    Check3 --> Pass
    
    Check1 --> Fail["Fail: Exclude"]
    Check2 --> Fail
    Check3 --> Fail
```

### Filtering Implementation

The filtering script processes each ensemble file individually in a loop [run_peptron_infer.sh:33-39]():

```bash
for trajectory_file in "$RESULTS_PATH/ensembles/"*.pdb; do
    base_name=$(basename "$trajectory_file" .pdb)
    output_file="$RESULTS_PATH/physical_ensembles/${base_name}_filtered.pdb"
    python -m peptron.utils.filter_unphysical_traj \
        --trajectory "$trajectory_file" \
        --outfile "$output_file"
done
```

The filtered output files are named `<protein_name>_filtered.pdb` and contain only the conformations that pass validation. The number of models in the filtered file may be less than the original ensemble size.

**Sources:** [run_peptron_infer.sh:31-39]()

### When to Use Filtering

| Use Case | Filtering Recommended | Rationale |
|----------|----------------------|-----------|
| Downstream molecular dynamics | Yes | Prevents simulation instability |
| Docking studies | Yes | Ensures realistic binding geometries |
| Ensemble analysis | Maybe | Depends on analysis goals |
| Visualization | No | May be acceptable for qualitative inspection |

Users can disable filtering by commenting out lines 31-39 in the inference script [run_peptron_infer.sh:31]() if unfiltered ensembles are sufficient for their application.

**Sources:** [run_peptron_infer.sh:31-39]()

## Interpreting Ensemble Conformations

### Conformational Diversity

Each ensemble represents the model's prediction of structural heterogeneity for the input sequence. The diversity of conformations reflects:

1. **Intrinsic disorder**: Proteins or regions predicted to be disordered will show higher conformational variability
2. **Structural uncertainty**: Regions with limited evolutionary information (sparse MSAs) may show broader conformational sampling
3. **Alternative states**: Structured proteins may show multiple stable conformations if they exist in the training data distribution

### Ensemble Statistics

To quantify conformational diversity, users can calculate:

| Metric | Description | Interpretation |
|--------|-------------|----------------|
| RMSD matrix | Pairwise root-mean-square deviation between all models | Larger values indicate greater diversity |
| Radius of gyration | Compactness of each conformation | Variation indicates disorder/flexibility |
| Secondary structure | DSSP assignments per model | Conservation indicates structural stability |
| Contact maps | Per-residue contact frequency | High frequency indicates stable interactions |

### Model Selection

For applications requiring a single structure:

- **Representative structure**: Select the medoid (structure closest to ensemble center by RMSD)
- **Lowest energy**: If filtering is enabled, the first model in the filtered output
- **Ensemble average**: Generate a mean structure by averaging atomic coordinates (may require energy minimization)

**Sources:** [run_peptron_infer.sh:16-39]()

## File Naming Conventions

The naming scheme ensures traceability from input sequences to final outputs:

```mermaid
graph LR
    CSV["CSV: name='protein_A'"]
    Raw["protein_A.pt"]
    Ensemble["protein_A.pdb"]
    Filtered["protein_A_filtered.pdb"]
    
    CSV -->|"inference"| Raw
    Raw -->|"pt_to_structure"| Ensemble
    Ensemble -->|"filter_unphysical_traj"| Filtered
```

| Stage | File Pattern | Location |
|-------|-------------|----------|
| Input | `<name>` in CSV | User-specified |
| Raw output | `<name>.pt` | `results_path/` |
| Ensemble | `<name>.pdb` | `results_path/ensembles/` |
| Filtered | `<name>_filtered.pdb` | `results_path/physical_ensembles/` |

This consistent naming allows programmatic batch processing and result tracking across large-scale inference runs.

**Sources:** [run_peptron_infer.sh:14-39]()

## Summary of Output Pipeline

```mermaid
graph TD
    Stage1["Stage 1: Model Inference<br/>peptron.infer"]
    Stage2["Stage 2: Structure Conversion<br/>peptron.pt_to_structure"]
    Stage3["Stage 3: Physical Filtering<br/>filter_unphysical_traj"]
    
    Out1["results_path/<name>.pt<br/>PyTorch tensors"]
    Out2["ensembles/<name>.pdb<br/>Multi-model PDB<br/>N models"]
    Out3["physical_ensembles/<name>_filtered.pdb<br/>Validated PDB<br/>≤N models"]
    
    Stage1 --> Out1
    Out1 --> Stage2
    Stage2 --> Out2
    Out2 --> Stage3
    Stage3 --> Out3
    
    Stage3 -.->|"optional"| Skip["Skip if filtering<br/>not required"]
```

The complete inference pipeline produces three output types in hierarchical directories. Users can stop after stage 2 if unfiltered ensembles are sufficient, or proceed through stage 3 for physically validated conformations suitable for downstream computational studies.

**Sources:** [run_peptron_infer.sh:16-39]()

---