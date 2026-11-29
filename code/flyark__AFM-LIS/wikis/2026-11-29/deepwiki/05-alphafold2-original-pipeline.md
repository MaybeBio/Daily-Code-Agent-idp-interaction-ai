# AlphaFold2 Original Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb](alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb)
- [old/alphafold_interaction_scores_for alphafold-multimer data_v0.2.ipynb](old/alphafold_interaction_scores_for alphafold-multimer data_v0.2.ipynb)
- [old/alphafold_interaction_scores_for alphafold-multimer data_v0.3.ipynb](old/alphafold_interaction_scores_for alphafold-multimer data_v0.3.ipynb)

</details>



This document covers the processing pipeline for original AlphaFold-Multimer outputs, specifically designed to handle the native file formats and data structures produced by AlphaFold-Multimer v3. This pipeline processes PDB structures, PKL result files, and metadata to calculate Local Interaction Scores (LIS) and Areas (LIA) for protein-protein interaction analysis.

For processing ColabFold-generated outputs, see [AlphaFold2 ColabFold Pipeline](#2.1). For AlphaFold3 outputs, see [AlphaFold3 Pipeline](#2.3).

## Pipeline Overview

The AlphaFold2 Original Pipeline processes multiple models and recycling predictions from native AlphaFold-Multimer runs. It extracts structural confidence metrics, calculates interaction scores, and applies validated thresholds to predict protein-protein interactions.

```mermaid
graph TB
    subgraph "Input Files"
        PDB["PDB Files<br/>unrelaxed_model_X_multimer_v3_pred_Y.pdb"]
        PKL["PKL Files<br/>result_model_X_multimer_v3_pred_Y.pkl"]
        JSON["JSON Files<br/>pae_model_X_multimer_v3_pred_Y.json<br/>(Deprecated in v0.31)"]
    end
    
    subgraph "Core Processing"
        PARSE["parse_structure()"]
        LOAD["load_pkl_data()"]
        THRESHOLD["apply_pae_threshold()"]
        CALC["calculate_lis_lia()"]
    end
    
    subgraph "Output Generation"
        FILTER["apply_thresholds()"]
        EXCEL["generate_excel_output()"]
        METRICS["optimal_thresholds_sheet"]
    end
    
    PDB --> PARSE
    PKL --> LOAD
    JSON -.-> LOAD
    
    PARSE --> THRESHOLD
    LOAD --> THRESHOLD
    THRESHOLD --> CALC
    CALC --> FILTER
    FILTER --> EXCEL
    FILTER --> METRICS
    
    classDef input fill:#e1f5fe
    classDef process fill:#f3e5f5
    classDef output fill:#fff3e0
    
    class PDB,PKL,JSON input
    class PARSE,LOAD,THRESHOLD,CALC process
    class FILTER,EXCEL,METRICS output
```

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:1-323]()

## File Structure and Expected Inputs

The pipeline expects AlphaFold-Multimer output files following the standard naming convention with specific model and recycling indices.

### Input File Format

| File Type | Naming Pattern | Content | Status |
|-----------|---------------|---------|--------|
| PDB | `unrelaxed_model_{model}_multimer_v3_pred_{recycle}.pdb` | 3D protein structure coordinates | Required |
| PKL | `result_model_{model}_multimer_v3_pred_{recycle}.pkl` | Confidence metrics, PAE matrix | Required |
| JSON | `pae_model_{model}_multimer_v3_pred_{recycle}.json` | PAE matrix (legacy) | Deprecated |

**Default Processing Range:**
- Models: 1-5 (`model_numbers = 5`)
- Recycling indices: 0-4 (`recycling_numbers = 5`)

```mermaid
graph LR
    subgraph "File Processing Loop"
        START["model_num: 1-5<br/>recycling_num: 0-4"]
        PDB_LOAD["load_pdb_structure()"]
        PKL_LOAD["load_pkl_data()"]
        CHAIN_PARSE["extract_chain_lengths()"]
        METRICS_CALC["calculate_interaction_metrics()"]
        
        START --> PDB_LOAD
        START --> PKL_LOAD
        PDB_LOAD --> CHAIN_PARSE
        PKL_LOAD --> CHAIN_PARSE
        CHAIN_PARSE --> METRICS_CALC
    end
```

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:60-90](), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:250-259]()

## Core Processing Workflow

### Data Extraction and Chain Analysis

The pipeline begins by parsing PDB structures to determine chain lengths and loading confidence metrics from PKL files.

```mermaid
graph TB
    subgraph "Structure Analysis"
        PDB_PARSE["PDB.PDBParser()"]
        CHAIN_EXTRACT["extract_chain_lengths()"]
        PROTEIN_A_LEN["protein_a_len = chain_lengths.get('B', 0)"]
    end
    
    subgraph "Confidence Data Loading"
        PKL_LOAD["pickle.load()"]
        EXTRACT_IPTM["iptm = d.get('iptm')"]
        EXTRACT_PTM["ptm = d.get('ptm')"]
        EXTRACT_PAE["pae = d.get('predicted_aligned_error')"]
        EXTRACT_PLDDT["plddt = np.mean(d.get('plddt'))"]
    end
    
    PDB_PARSE --> CHAIN_EXTRACT
    CHAIN_EXTRACT --> PROTEIN_A_LEN
    PKL_LOAD --> EXTRACT_IPTM
    PKL_LOAD --> EXTRACT_PTM
    PKL_LOAD --> EXTRACT_PAE
    PKL_LOAD --> EXTRACT_PLDDT
```

**Key Change in v0.31:** PAE matrix extraction moved from JSON files to PKL files to improve reliability and performance.

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:75-98]()

### PAE Matrix Processing and Thresholding

The Predicted Aligned Error (PAE) matrix is processed using a fixed cutoff to identify reliable interaction regions.

```mermaid
graph TB
    subgraph "PAE Processing Pipeline"
        PAE_INPUT["pae_matrix (from PKL)"]
        THRESHOLD_APPLY["np.where(pae < pae_cutoff, 1, 0)"]
        PAE_CUTOFF["pae_cutoff = 12.0"]
        
        subgraph "Matrix Regions"
            PROTEIN_A["pae[:protein_a_len, :protein_a_len]<br/>Intra-protein A"]
            PROTEIN_B["pae[protein_a_len:, protein_a_len:]<br/>Intra-protein B"]
            INTERFACE_1["pae[:protein_a_len, protein_a_len:]<br/>A→B Interface"]
            INTERFACE_2["pae[protein_a_len:, :protein_a_len]<br/>B→A Interface"]
        end
        
        SCALING["reverse_and_scale_matrix()"]
        LIS_CALC["calculate_local_interaction_scores()"]
    end
    
    PAE_INPUT --> THRESHOLD_APPLY
    PAE_CUTOFF --> THRESHOLD_APPLY
    THRESHOLD_APPLY --> PROTEIN_A
    THRESHOLD_APPLY --> PROTEIN_B
    THRESHOLD_APPLY --> INTERFACE_1
    THRESHOLD_APPLY --> INTERFACE_2
    
    PAE_INPUT --> SCALING
    SCALING --> LIS_CALC
```

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:111-122](), [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:21-38]()

## Key Functions and Algorithms

### reverse_and_scale_matrix Function

Transforms PAE values into interaction confidence scores using linear scaling.

**Algorithm:**
- Input: PAE matrix, cutoff threshold (default: 12.0)
- Transformation: `scaled_matrix = (pae_cutoff - matrix) / pae_cutoff`
- Clipping: `np.clip(scaled_matrix, 0, 1)`
- Result: Values where 0 PAE → 1.0 confidence, cutoff PAE → 0.0 confidence

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:21-38]()

### process_alphafold_output Function

Main processing function that orchestrates the entire pipeline workflow.

**Key Parameters:**
| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `base_directory` | str | Required | Directory containing AlphaFold outputs |
| `model_numbers` | int | 5 | Number of models to process |
| `recycling_numbers` | int | 5 | Number of recycling predictions |
| `Protein_1` | str | "A" | First protein chain identifier |
| `Protein_2` | str | "B" | Second protein chain identifier |
| `pae_cutoff` | float | 12.0 | PAE threshold for interaction detection |
| `lis_threshold` | float | 0.203 | LIS threshold for positive prediction |
| `lia_threshold` | float | 3432.0 | LIA threshold for positive prediction |

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:41-55]()

## Metrics Calculation

### Local Interaction Score (LIS) and Area (LIA)

```mermaid
graph TB
    subgraph "LIS Calculation"
        SCALED_PAE["scaled_pae_matrix"]
        THRESHOLD_MASK["thresholded_pae == 1"]
        SELECT_VALUES["selected_values = scaled_pae[mask]"]
        MEAN_LIS["LIS = np.mean(selected_values)"]
    end
    
    subgraph "LIA Calculation"
        THRESHOLDED["thresholded_pae_matrix"]
        COUNT_INTERFACE1["np.count_nonzero([:protein_a_len, protein_a_len:])"]
        COUNT_INTERFACE2["np.count_nonzero([protein_a_len:, :protein_a_len])"]
        SUM_LIA["LIA = interface1 + interface2"]
    end
    
    subgraph "Interface Regions"
        INTERFACE1["A→B Interface<br/>average_selected_interaction1_score"]
        INTERFACE2["B→A Interface<br/>average_selected_interaction2_score"]
        AVERAGE["Final LIS<br/>(interface1 + interface2) / 2"]
    end
    
    SCALED_PAE --> SELECT_VALUES
    THRESHOLD_MASK --> SELECT_VALUES
    SELECT_VALUES --> MEAN_LIS
    
    THRESHOLDED --> COUNT_INTERFACE1
    THRESHOLDED --> COUNT_INTERFACE2
    COUNT_INTERFACE1 --> SUM_LIA
    COUNT_INTERFACE2 --> SUM_LIA
    
    MEAN_LIS --> INTERFACE1
    MEAN_LIS --> INTERFACE2
    INTERFACE1 --> AVERAGE
    INTERFACE2 --> AVERAGE
```

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:115-203]()

### Confidence Score Calculation

The pipeline calculates a composite confidence score combining ipTM and pTM values:

`Confidence = 0.8 × ipTM + 0.2 × pTM`

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:212]()

## Output Generation and Filtering

### Result DataFrame Structure

Each processed model-recycle combination generates a record with the following fields:

| Field | Description | Calculation |
|-------|-------------|-------------|
| `Protein_1` | First protein identifier | User-defined |
| `Protein_2` | Second protein identifier | User-defined |
| `LIS` | Local Interaction Score | Mean of interface confidence scores |
| `LIA` | Local Interaction Area | Count of reliable interface contacts |
| `ipTM` | Interface Template Modeling score | From PKL file |
| `pTM` | Template Modeling score | From PKL file |
| `pLDDT` | Mean per-residue confidence | Mean of PKL pLDDT values |
| `Confidence` | Composite score | 0.8×ipTM + 0.2×pTM |
| `Model` | Model number | 1-5 |
| `Recycle` | Recycling index | 0-4 |

### Excel Output Generation

The pipeline generates comprehensive Excel reports with three sheets:

```mermaid
graph TB
    subgraph "Excel Output Structure"
        WRITER["pd.ExcelWriter('alphafold_predictions_test.xlsx')"]
        
        subgraph "Sheet 1: Positive_PPI"
            POSITIVE["Filtered Results<br/>LIS ≥ 0.203 AND LIA ≥ 3432"]
        end
        
        subgraph "Sheet 2: Total_Prediction"
            TOTAL["All Processed Results<br/>Complete Dataset"]
        end
        
        subgraph "Sheet 3: Optimal Thresholds"
            THRESHOLDS["Validation Metrics<br/>AUC, Sensitivity, Specificity"]
        end
    end
    
    WRITER --> POSITIVE
    WRITER --> TOTAL
    WRITER --> THRESHOLDS
```

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:268-291]()

## Optimal Thresholds and Validation Metrics

The pipeline includes pre-calculated optimal thresholds based on validation studies:

### Performance Metrics Table

| Metric | Optimal Threshold | Specificity | Sensitivity | AUC | Youden's Index |
|--------|------------------|-------------|-------------|-----|----------------|
| Best LIS | 0.203 | 0.919 | 0.730 | 0.891 | 0.649 |
| Average LIS | 0.073 | 0.926 | 0.787 | 0.911 | 0.713 |
| Best LIA | 3432 | 0.855 | 0.775 | 0.866 | 0.631 |
| Average LIA | 1610.4 | 0.876 | 0.768 | 0.887 | 0.644 |

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:231-238]()

## Configuration and Usage

### Basic Usage Example

```python
# Configuration parameters
base_directory = 'YOUR ALPHAFOLD OUTPUT FOLDER'
model_numbers = 5
recycling_numbers = 5
Protein_1 = "A"
Protein_2 = "B"
pae_cutoff = 12.0
lis_threshold = 0.203  # Strict threshold for high-confidence interactions
lia_threshold = 3432.0

# Process AlphaFold outputs
total_prediction, positive_prediction = process_alphafold_output(
    base_directory, model_numbers, recycling_numbers, 
    Protein_1, Protein_2, pae_cutoff, lis_threshold, lia_threshold
)
```

### Alternative Threshold Strategies

For detection of weaker or transient interactions, consider using average-based thresholds:
- Average LIS threshold: 0.073
- Average LIA threshold: 1610.4

**Sources:** [alphafold_interaction_scores_for alphafold-multimer data_v0.31.ipynb:250-259]()

---