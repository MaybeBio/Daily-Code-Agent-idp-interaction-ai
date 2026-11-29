# AlphaFold2 ColabFold Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)
- [old/alphafold_interaction_scores_github_20240209.ipynb](old/alphafold_interaction_scores_github_20240209.ipynb)
- [old/alphafold_interaction_scores_github_20240421.ipynb](old/alphafold_interaction_scores_github_20240421.ipynb)

</details>



## Purpose and Scope

This document covers the AlphaFold2 ColabFold processing pipeline, which analyzes protein-protein interactions from ColabFold-generated structure predictions. The pipeline processes PDB structure files and their corresponding JSON confidence files to compute Local Interaction Scores (LIS), Local Interaction Areas (LIA), and contact-based metrics.

For processing original AlphaFold-Multimer outputs, see [AlphaFold2 Original Pipeline](#2.2). For AlphaFold3 analysis, see [AlphaFold3 Pipeline](#2.3). For core concepts and terminology, see [Core Concepts and Terminology](#1.1).

## Pipeline Overview

```mermaid
graph TB
    subgraph "Input Files"
        PDB["PDB Files<br/>*_unrelaxed_rank_*.pdb"]
        JSON["JSON Files<br/>*_scores_rank_*.json<br/>{pae, ptm, iptm, plddt}"]
    end
    
    subgraph "Processing Components"
        NB["alphafold_interaction_scores<br/>_github_20240209.ipynb"]
        CLI["lis_analysis_colabfold.py"]
        PARSE["parse_pdb_chains_from_structure()"]
        CALC["calculate_pae()"]
        TRANSFORM["transform_pae_matrix()"]
        CONTACT["calculate_contact_map_from_structure()"]
    end
    
    subgraph "Core Analysis Functions"
        LIS["calculate_mean_lis()<br/>LIS computation"]
        CLIS["cLIS calculation<br/>contact-filtered LIS"]
        ILIS["iLIS = sqrt(LIS × cLIS)"]
    end
    
    subgraph "Output Generation"
        CSV["CSV Results<br/>*_lis_analysis.csv"]
        EXCEL["Excel Reports<br/>*_processed.xlsx"]
    end
    
    PDB --> PARSE
    JSON --> CALC
    PARSE --> TRANSFORM
    CALC --> TRANSFORM
    PDB --> CONTACT
    
    NB --> CALC
    CLI --> CALC
    
    TRANSFORM --> LIS
    CONTACT --> CLIS
    LIS --> ILIS
    CLIS --> ILIS
    
    ILIS --> CSV
    CSV --> EXCEL
```

Sources: [lis_analysis_colabfold.py:1-313](), [old/alphafold_interaction_scores_github_20240209.ipynb:1-525]()

## Input Requirements

### File Structure and Naming Conventions

The pipeline expects ColabFold outputs with specific naming patterns:

| Component | Pattern | Example |
|-----------|---------|---------|
| PDB File | `{protein1}___{protein2}_unrelaxed_rank_{rank}_model_{model}.pdb` | `protA___protB_unrelaxed_rank_001_model_1.pdb` |
| JSON File | `{protein1}___{protein2}_scores_rank_{rank}_model_{model}.json` | `protA___protB_scores_rank_001_model_1.json` |
| Separator | `___` (three underscores) | Distinguishes protein1 from protein2 |

### JSON File Requirements

ColabFold JSON files must contain:

```json
{
  "pae": [[float]], 
  "ptm": float,
  "iptm": float, 
  "plddt": [float]
}
```

Sources: [lis_analysis_colabfold.py:40-62](), [old/alphafold_interaction_scores_github_20240209.ipynb:22-48]()

## Core Processing Components

### Notebook Interface

```mermaid
graph LR
    subgraph "Notebook Workflow"
        SETUP["Setup<br/>cutoff = 12<br/>name_separator = '___'"]
        MAIN["main()<br/>Batch Processing"]
        PROCESS["process_pdb_files()<br/>Directory Scanning"]
        CALC["calculate_pae()<br/>Core Analysis"]
        POSTPROC["process_dataframe()<br/>Rank1 + Averaging"]
    end
    
    SETUP --> MAIN
    MAIN --> PROCESS
    PROCESS --> CALC
    CALC --> POSTPROC
```

The primary notebook interface provides batch processing capabilities through the `main()` function, which processes entire directories of ColabFold outputs.

### Command-Line Interface

```mermaid
graph LR
    subgraph "CLI Workflow"
        ARGS["argparse<br/>pdb_file, json_file<br/>--pae_cutoff, --distance_cutoff"]
        FUNC["colabfold_lis_analysis_to_df()<br/>Single File Analysis"]
        OUTPUT["CSV Output<br/>*_lis_analysis.csv"]
    end
    
    ARGS --> FUNC
    FUNC --> OUTPUT
```

The `lis_analysis_colabfold.py` script provides single-file processing through command-line arguments.

Sources: [lis_analysis_colabfold.py:287-312](), [old/alphafold_interaction_scores_github_20240209.ipynb:276-318]()

## Analysis Algorithm

### PAE Matrix Transformation

```mermaid
graph TB
    subgraph "PAE Processing"
        PAE_IN["PAE Matrix<br/>NxN float array"]
        THRESHOLD["pae_cutoff = 12.0"]
        TRANSFORM["transform_pae_matrix()<br/>LIS = 1 - (PAE/cutoff)"]
        BINARY["Binary Mask<br/>thresholded_pae"]
    end
    
    PAE_IN --> TRANSFORM
    THRESHOLD --> TRANSFORM
    TRANSFORM --> BINARY
```

The core transformation converts PAE values to Local Interaction Scores using the formula: `LIS = 1 - (PAE / pae_cutoff)` for PAE values below the cutoff.

### Contact Map Calculation

```mermaid
graph TB
    subgraph "Contact Analysis"
        COORDS["Residue Coordinates<br/>CB or CA atoms"]
        DISTANCE["distance_threshold = 8.0Å"]
        CONTACT_MAP["calculate_contact_map_from_structure()<br/>Binary contact matrix"]
        CLIA_MAP["cLIA = LIA & contacts"]
    end
    
    COORDS --> CONTACT_MAP
    DISTANCE --> CONTACT_MAP
    CONTACT_MAP --> CLIA_MAP
```

Sources: [lis_analysis_colabfold.py:67-94](), [lis_analysis_colabfold.py:176-186]()

## Chain Pair Analysis

The pipeline analyzes all possible chain pairs in multi-subunit complexes:

```mermaid
graph TB
    subgraph "Chain Pair Metrics"
        CHAINS["Chain Identification<br/>parse_pdb_chains_from_structure()"]
        SUBMATRIX["Submatrix Extraction<br/>chain_i × chain_j blocks"]
        
        subgraph "Count Metrics"
            LIA_COUNT["LIA = count(LIS > 0)"]
            CLIA_COUNT["cLIA = count(cLIS > 0)"]
            LIR_COUNT["LIR = unique residues"]
        end
        
        subgraph "Score Metrics"
            LIS_MEAN["LIS = mean(transformed_pae)"]
            CLIS_MEAN["cLIS = mean(contact_filtered)"]
            ILIS_CALC["iLIS = sqrt(LIS × cLIS)"]
        end
    end
    
    CHAINS --> SUBMATRIX
    SUBMATRIX --> LIA_COUNT
    SUBMATRIX --> LIS_MEAN
    LIS_MEAN --> ILIS_CALC
    CLIS_MEAN --> ILIS_CALC
```

Sources: [lis_analysis_colabfold.py:99-116](), [lis_analysis_colabfold.py:192-238]()

## Output Format

### Primary Output Columns

| Column | Description | Calculation |
|--------|-------------|-------------|
| `file_name` | Base filename | Extracted from PDB filename |
| `chain_1`, `chain_2` | Chain pair identifiers | 1-based indexing |
| `rank`, `model` | ColabFold model info | Extracted from filename |
| `iLIS` | Integrated LIS | `sqrt(LIS × cLIS)` |
| `LIS` | Local Interaction Score | Mean of transformed PAE |
| `cLIS` | Contact-filtered LIS | Contact-based LIS |
| `LIA`, `cLIA` | Interaction areas | Count of interactions |
| `LIR`, `cLIR` | Interaction residues | Unique residue count |
| `LIR_indices_A/B` | Residue indices | 1-based local indices |
| `iptm`, `ptm` | Confidence metrics | From ColabFold JSON |

### Post-Processing Workflow

```mermaid
graph TB
    subgraph "Data Processing"
        RAW["Raw CSV<br/>All chain pairs, all ranks"]
        GROUP["Grouping<br/>Average symmetric pairs"]
        RANK1["Rank 1 Extraction<br/>Best models only"]
        AVG["Averaging<br/>Cross-model statistics"]
        FINAL["Final Excel<br/>Best + Average metrics"]
    end
    
    RAW --> GROUP
    GROUP --> RANK1
    GROUP --> AVG
    RANK1 --> FINAL
    AVG --> FINAL
```

Sources: [lis_analysis_colabfold.py:242-283](), [old/alphafold_interaction_scores_github_20240209.ipynb:398-492]()

## Usage Examples

### Command-Line Usage

```bash
python lis_analysis_colabfold.py protein_complex.pdb protein_complex.json \
  --pae_cutoff 12.0 \
  --distance_cutoff 8.0 \
  --output_folder results/
```

### Notebook Configuration

Key parameters in the notebook interface:

```python
cutoff = 12  # PAE cutoff threshold
name_separator = "___"  # Protein name separator
base_path = "AFM output folder"  # Input directory
saving_base_path = "/LIS_analysis/analysis_pae_12"  # Output directory
```

### Batch Processing

The notebook processes entire directory structures:

```mermaid
graph LR
    subgraph "Directory Structure"
        BASE["base_path/"]
        SUB1["folder1/"]
        SUB2["folder2/"]
        FILES["*.pdb, *.json files"]
    end
    
    subgraph "Output Structure"
        SAVE_BASE["saving_base_path/"]
        CSV1["folder1_alphafold_analysis.csv"]
        CSV2["folder2_alphafold_analysis.csv"]
        AVG_DIR["averaged/"]
        EXCEL["*_processed.xlsx"]
    end
    
    BASE --> SUB1
    BASE --> SUB2
    SUB1 --> FILES
    SUB2 --> FILES
    
    FILES --> CSV1
    FILES --> CSV2
    CSV1 --> AVG_DIR
    CSV2 --> AVG_DIR
    AVG_DIR --> EXCEL
```

Sources: [lis_analysis_colabfold.py:120-283](), [old/alphafold_interaction_scores_github_20240209.ipynb:375-492]()

---