# Basic Binary Interaction Analysis

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



This document provides a step-by-step guide for analyzing simple two-protein interactions using the AFM-LIS system. Binary interaction analysis focuses on evaluating protein-protein interactions between exactly two protein chains, making it the most straightforward application of the LIS methodology.

For multi-subunit complex analysis involving more than two protein chains, see [Multi-subunit Complex Analysis](#5.2). For automated processing of large datasets, see [Batch Processing and Automation](#5.3).

## Overview

Binary interaction analysis evaluates the interaction strength between two protein chains using Local Interaction Score (LIS) and Local Interaction Area (LIA) metrics derived from AlphaFold structure predictions. The analysis transforms Predicted Aligned Error (PAE) matrices into interaction confidence scores that can predict positive protein-protein interactions (PPIs).

### Binary Analysis Workflow

```mermaid
flowchart TD
    A["Input Files"] --> B["alphafold_interaction_scores_github_20240209.ipynb"]
    A --> C["lis_analysis_colabfold.py"]
    A --> D["alphafold3_local_interaction_score.ipynb"]
    
    B --> E["colabfold_lis_analysis_to_df()"]
    C --> E
    D --> F["AF3 Processing Pipeline"]
    
    E --> G["transform_pae_matrix()"]
    G --> H["calculate_contact_map_from_structure()"]
    H --> I["calculate_mean_lis()"]
    
    I --> J["Output Metrics"]
    F --> J
    
    J --> K["LIS ≥ 0.203 & LIA ≥ 3432"]
    J --> L["LIS ≥ 0.073 & LIA ≥ 1610"]
    
    K --> M{{"Positive PPI Prediction"}}
    L --> M
    
    subgraph "Input Requirements"
        N["PDB File"]
        O["JSON File (PAE, pTM, ipTM, pLDDT)"]
        P["Two Protein Chains Only"]
    end
    
    N --> A
    O --> A
    P --> A
```

Sources: [README.md:1-99](), [lis_analysis_colabfold.py:120-313]()

## Required Input Files

Binary interaction analysis requires paired input files from AlphaFold predictions:

| File Type | Content | Source | Required Fields |
|-----------|---------|---------|----------------|
| PDB File | 3D structure coordinates | AlphaFold2/3, ColabFold | Two protein chains (A, B) |
| JSON File | Confidence metrics | AlphaFold2/3, ColabFold | `pae`, `ptm`, `iptm`, `plddt` |

### Input File Naming Convention

The system expects specific naming patterns for automatic processing:

```mermaid
flowchart LR
    A["File Naming Pattern"] --> B["protein1___protein2_unrelaxed_rank_001_model_1.pdb"]
    A --> C["protein1___protein2_scores_rank_001_model_1.json"]
    
    B --> D["parse_pdb_chains_from_structure()"]
    C --> E["read_colabfold_json()"]
    
    D --> F["chain_order = ['A', 'B']"]
    D --> G["chain_lengths = [len_A, len_B]"]
    
    E --> H["pae_matrix[N×N]"]
    E --> I["ptm, iptm, plddt values"]
```

Sources: [lis_analysis_colabfold.py:21-36](), [lis_analysis_colabfold.py:40-62](), [README.md:81-82]()

## Core Processing Steps

### Step 1: Structure Parsing

The analysis begins by parsing the PDB structure to identify chain boundaries:

```mermaid
graph TD
    A["get_structure(pdb_file)"] --> B["PDBParser.get_structure()"]
    B --> C["parse_pdb_chains_from_structure()"]
    
    C --> D["chain_order = ['A', 'B']"]
    C --> E["chain_lengths = [residues_A, residues_B]"]
    
    E --> F["total_res = sum(chain_lengths)"]
    F --> G["Validation: PAE.shape[0] == total_res"]
```

Sources: [lis_analysis_colabfold.py:13-16](), [lis_analysis_colabfold.py:21-35]()

### Step 2: PAE Matrix Transformation

The PAE matrix is transformed into a Local Interaction Score using the `transform_pae_matrix()` function:

```mermaid
graph TD
    A["PAE Matrix [N×N]"] --> B["transform_pae_matrix(pae, pae_cutoff=12.0)"]
    
    B --> C{{"PAE < cutoff?"}}
    C -->|Yes| D["LIS = 1 - (PAE/cutoff)"]
    C -->|No| E["LIS = 0"]
    
    D --> F["transformed_pae[i,j] ∈ [0,1]"]
    E --> F
    
    F --> G["lia_map = (transformed_pae > 0)"]
    G --> H["Binary interaction map"]
```

Sources: [lis_analysis_colabfold.py:67-74](), [lis_analysis_colabfold.py:176-177]()

### Step 3: Contact Analysis

For enhanced accuracy, the system calculates contact-based metrics using 3D structure information:

```mermaid
graph TD
    A["calculate_contact_map_from_structure()"] --> B["Extract CB/CA coordinates"]
    B --> C["Calculate pairwise distances"]
    C --> D["contact_map = distances < 8.0Å"]
    
    D --> E["clia_map = (transformed_pae > 0) & contact_map"]
    E --> F["Contact-filtered interaction map"]
    
    F --> G["calculate_mean_lis(clia_filtered)"]
    G --> H["cLIS values per chain pair"]
```

Sources: [lis_analysis_colabfold.py:78-94](), [lis_analysis_colabfold.py:180-182]()

### Step 4: Metric Calculation

The final step computes interaction metrics for each chain pair:

```mermaid
graph TD
    A["Chain Pair Submatrix"] --> B["LIA = count_nonzero(lia_block)"]
    A --> C["LIS = mean(positive_values)"]
    A --> D["cLIA = count_nonzero(clia_block)"]
    A --> E["cLIS = mean(contact_positive_values)"]
    
    C --> F["iLIS = sqrt(LIS × cLIS)"]
    E --> F
    
    B --> G["Output Metrics DataFrame"]
    C --> G
    D --> G
    E --> G
    F --> G
```

Sources: [lis_analysis_colabfold.py:184-213](), [lis_analysis_colabfold.py:99-115]()

## Command Line Usage

The `lis_analysis_colabfold.py` script provides command-line access to binary interaction analysis:

```bash
python lis_analysis_colabfold.py protein_pair.pdb protein_pair.json \
    --output_folder results \
    --pae_cutoff 12.0 \
    --distance_cutoff 8.0
```

### Command Line Parameters

| Parameter | Default | Description | Function Reference |
|-----------|---------|-------------|-------------------|
| `pdb_file` | Required | Input PDB structure file | `get_structure()` |
| `json_file` | Required | Input JSON metrics file | `read_colabfold_json()` |
| `--output_folder` | `lis_output` | Output directory path | `main()` |
| `--pae_cutoff` | `12.0` | PAE threshold for interactions | `transform_pae_matrix()` |
| `--distance_cutoff` | `8.0` | Distance threshold (Angstroms) | `calculate_contact_map_from_structure()` |

Sources: [lis_analysis_colabfold.py:287-296](), [lis_analysis_colabfold.py:302-309]()

## Output Interpretation

### Binary PPI Prediction Thresholds

The system uses established thresholds to predict positive protein-protein interactions:

| Condition | Best LIS Threshold | Best LIA Threshold | Average LIS Threshold | Average LIA Threshold |
|-----------|-------------------|-------------------|---------------------|---------------------|
| Condition 1 | ≥ 0.203 | ≥ 3432 | - | - |
| Condition 2 | - | - | ≥ 0.073 | ≥ 1610 |

**Positive PPI Prediction**: Either condition must be satisfied for a positive interaction prediction.

### Output Metrics Table

The analysis generates a CSV file with the following key columns:

```mermaid
graph LR
    A["Binary Analysis Output"] --> B["file_name"]
    A --> C["chain_1, chain_2"]
    A --> D["LIS, cLIS, iLIS"]
    A --> E["LIA, cLIA"]
    A --> F["iptm, ptm, confidence"]
    
    D --> G["Interaction Strength Scores"]
    E --> H["Interaction Area Counts"]
    F --> I["Overall Structure Quality"]
    
    G --> J{{"PPI Prediction Logic"}}
    H --> J
    I --> J
```

Sources: [README.md:25-29](), [lis_analysis_colabfold.py:269-275]()

## Practical Example Workflow

### Example: Analyzing a Protein-Protein Interaction

1. **Input Preparation**:
   - `proteinA___proteinB_unrelaxed_rank_001_model_1.pdb`
   - `proteinA___proteinB_scores_rank_001_model_1.json`

2. **Command Execution**:
   ```bash
   python lis_analysis_colabfold.py \
       proteinA___proteinB_unrelaxed_rank_001_model_1.pdb \
       proteinA___proteinB_scores_rank_001_model_1.json \
       -o analysis_results
   ```

3. **Result Interpretation**:
   ```
   file_name,chain_1,chain_2,LIS,LIA,cLIS,cLIA,iLIS,iptm,confidence
   proteinA___proteinB,1,2,0.245,4200,0.198,3800,0.220,0.65,0.72
   ```

4. **PPI Prediction**: LIS (0.245) ≥ 0.203 AND LIA (4200) ≥ 3432 → **Positive PPI**

Sources: [lis_analysis_colabfold.py:277-282](), [README.md:25-29]()

---