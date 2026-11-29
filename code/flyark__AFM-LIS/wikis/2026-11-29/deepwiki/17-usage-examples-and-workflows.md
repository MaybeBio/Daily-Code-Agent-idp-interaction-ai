# Usage Examples and Workflows

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb)

</details>



This page provides practical examples and step-by-step workflows for analyzing protein-protein interactions using the AFM-LIS system. It covers common usage patterns across different AlphaFold versions and analysis types, with concrete examples using the available Jupyter notebooks and Python utilities.

For detailed methodology behind the scoring algorithms, see [Metrics and Analysis](#4). For information about specific pipeline components, see [Core Components](#3).

## Workflow Selection Guide

The AFM-LIS system supports multiple workflows depending on your input data type and analysis requirements. Use this decision tree to select the appropriate workflow:

### Workflow Decision Tree

```mermaid
flowchart TD
    A["Start: AlphaFold Output Files"] --> B{"Input Data Source?"}
    
    B --> C["AlphaFold2 ColabFold<br/>(JSON + PDB)"]
    B --> D["AlphaFold2 Original<br/>(JSON + PDB)"] 
    B --> E["AlphaFold3<br/>(JSON + PDB)"]
    
    C --> F{"Analysis Type?"}
    D --> G{"Analysis Type?"}
    E --> H{"Analysis Type?"}
    
    F --> I["Binary PPI<br/>2 proteins"]
    F --> J["Multi-subunit<br/>Complex"]
    
    G --> K["Binary PPI<br/>2 proteins"]
    G --> L["Multi-subunit<br/>Complex"]
    
    H --> M["Binary PPI<br/>2 proteins"]
    H --> N["Multi-subunit<br/>Complex"]
    
    I --> O["alphafold_interaction_scores<br/>_github_20240209.ipynb"]
    J --> P["alphafold_interaction_scores<br/>_github_20240209.ipynb"]
    
    K --> Q["alphafold_interaction_scores<br/>_for_alphafold-multimer<br/>_data_v0.31.ipynb"]
    L --> R["alphafold_interaction_scores<br/>_for_alphafold-multimer<br/>_data_v0.31.ipynb"]
    
    M --> S{"Execution Environment?"}
    N --> T{"Contact Analysis Needed?"}
    
    S --> U["Local Jupyter<br/>alphafold3_lis_contact_v0.15.ipynb"]
    S --> V["Google Colab<br/>alphafold3_local_interaction_score.ipynb"]
    
    T --> W["Yes: Use cLIS/cLIA<br/>alphafold3_lis_contact_v0.15.ipynb"]
    T --> X["No: Standard LIS/LIA<br/>alphafold3_local_interaction_score.ipynb"]
    
    I --> Y{"Batch Processing?"}
    Y --> Z["Yes: lis_analysis_colabfold.py"]
    Y --> O
```

Sources: README.md:54-61

## Common Workflow Components

### Input Data Requirements

All workflows require specific file naming conventions and directory structures:

```mermaid
graph TB
    subgraph "Input Directory Structure"
        DIR["input_directory/"]
        DIR --> PDB["protein1___protein2.pdb"]
        DIR --> JSON["protein1___protein2_scores.json"]
        DIR --> CONF["confidence_protein1___protein2.json"]
    end
    
    subgraph "File Naming Convention"
        PATTERN["protein1___protein2.*"]
        PATTERN --> SEP["Triple underscore separator: ___"]
        PATTERN --> EXT1[".pdb (structure file)"]
        PATTERN --> EXT2["_scores.json (PAE data)"]
        PATTERN --> EXT3["confidence_*.json (pTM/ipTM)"]
    end
    
    subgraph "Configuration Parameters"
        PAE_CUT["PAE Cutoff: 12 (default)"]
        DIST_CUT["Distance Cutoff: 8 Å (AF3 only)"]
        BASE_PATH["base_path variable"]
        SAVE_PATH["saving_base_path variable"]
    end
```

Sources: README.md:81-83

### Core Processing Steps

All workflows follow this general pattern:

```mermaid
flowchart LR
    subgraph "Data Loading"
        A["load_pdb_structure()"] --> B["extract_pae_matrix()"]
        B --> C["extract_confidence_scores()"]
    end
    
    subgraph "LIS Calculation"
        C --> D["apply_pae_cutoff()"]
        D --> E["calculate_lia()"]
        D --> F["calculate_lis()"]
    end
    
    subgraph "Contact Analysis (AF3)"
        E --> G["filter_by_distance()"]
        F --> G
        G --> H["calculate_clia()"]
        G --> I["calculate_clis()"]
    end
    
    subgraph "Integration & Output"
        F --> J["calculate_ilis()"]
        I --> J
        J --> K["generate_heatmaps()"]
        J --> L["save_csv_results()"]
        J --> M["save_excel_reports()"]
    end
```

Sources: README.md:70-75

## Basic Binary Interaction Analysis

### AlphaFold2 ColabFold Workflow

For analyzing two-protein interactions from ColabFold outputs:

**Notebook**: `alphafold_interaction_scores_github_20240209.ipynb`

**Key Parameters**:
- `base_path`: Directory containing input files
- `saving_base_path`: Output directory for results
- `pae_cutoff`: PAE threshold (default: 12)

**Expected Outputs**:
- CSV file with LIS/LIA scores per protein pair
- Excel report with comprehensive metrics
- Optional visualization plots

### AlphaFold3 Local Analysis

**Notebook**: `alphafold3_lis_contact_v0.15.ipynb`

**Key Features**:
- Standard LIS/LIA calculation
- Contact-based cLIS/cLIA analysis
- Distance filtering (8 Å default)
- Integrated iLIS scoring

**Configuration Example**:
```python
# Key variables to set in notebook
pae_cutoff = 12          # PAE threshold
distance_cutoff = 8      # Distance threshold in Angstroms
base_path = "input/"     # Input directory
output_path = "results/" # Output directory
```

Sources: README.md:19, README.md:54-61

### Command-Line Batch Processing

For automated processing of multiple protein pairs:

**Script**: `lis_analysis_colabfold.py`

**Usage Pattern**:
1. Organize files in input directory with proper naming convention
2. Configure script parameters
3. Execute batch processing
4. Review generated CSV outputs

Sources: README.md:58, README.md:73

## Multi-subunit Complex Analysis

### Contact-Based Analysis (cLIS/cLIA)

For protein complexes with more than two subunits, contact analysis provides better interaction partner prediction:

```mermaid
graph TB
    subgraph "Multi-subunit Input"
        COMPLEX["Complex Structure<br/>3+ subunits"]
        COMPLEX --> CHAIN_A["Chain A"]
        COMPLEX --> CHAIN_B["Chain B"] 
        COMPLEX --> CHAIN_C["Chain C"]
    end
    
    subgraph "Pairwise Analysis"
        CHAIN_A --> PAIR_AB["A-B Interface"]
        CHAIN_A --> PAIR_AC["A-C Interface"]
        CHAIN_B --> PAIR_BC["B-C Interface"]
    end
    
    subgraph "Contact Filtering"
        PAIR_AB --> DIST_AB["Distance < 8Å Filter"]
        PAIR_AC --> DIST_AC["Distance < 8Å Filter"]
        PAIR_BC --> DIST_BC["Distance < 8Å Filter"]
    end
    
    subgraph "Scoring Metrics"
        DIST_AB --> CLIS_AB["cLIS_AB"]
        DIST_AC --> CLIS_AC["cLIS_AC"]
        DIST_BC --> CLIS_BC["cLIS_BC"]
        
        CLIS_AB --> ILIS_AB["iLIS_AB = sqrt(LIS * cLIS)"]
        CLIS_AC --> ILIS_AC["iLIS_AC = sqrt(LIS * cLIS)"]
        CLIS_BC --> ILIS_BC["iLIS_BC = sqrt(LIS * cLIS)"]
    end
```

**Recommended Workflow**: `alphafold3_lis_contact_v0.15.ipynb`

Sources: README.md:4, README.md:15-19

### AlphaFold3 Google Colab Workflow

**Notebook**: `alphafold3_local_interaction_score.ipynb`

**Advantages**:
- Cloud execution environment
- Built-in visualization capabilities
- No local setup required
- Direct CSV export functionality

**Key Steps**:
1. Upload AlphaFold3 output files to Colab
2. Set file paths and parameters
3. Execute analysis cells sequentially
4. Download generated CSV results

Sources: README.md:19, README.md:56

## PPI Prediction Thresholds

### Binary Interaction Thresholds

For predicting positive protein-protein interactions, apply these validated thresholds:

| Metric Type | LIS Threshold | LIA Threshold | Logic |
|-------------|---------------|---------------|--------|
| **Best** scores | ≥ 0.203 | ≥ 3432 | AND |
| **Average** scores | ≥ 0.073 | ≥ 1610 | AND |
| **Final Decision** | Either condition met | Either condition met | OR |

### Threshold Application Example

```mermaid
flowchart TD
    A["Calculate LIS/LIA Scores"] --> B{"Best LIS ≥ 0.203<br/>AND Best LIA ≥ 3432?"}
    
    B --> C["Yes: Condition 1 Met"]
    B --> D["No: Check Condition 2"]
    
    D --> E{"Average LIS ≥ 0.073<br/>AND Average LIA ≥ 1610?"}
    
    E --> F["Yes: Condition 2 Met"]
    E --> G["No: Both Conditions Failed"]
    
    C --> H["Predict: Positive PPI"]
    F --> H
    G --> I["Predict: Negative PPI"]
    
    H --> J["Recommend: Experimental Validation"]
    I --> K["Consider: Alternative Analysis"]
```

**Important Note**: These thresholds are derived from fly and human protein datasets and may require adjustment for other organism types or specific PPI categories.

Sources: README.md:21-29

## Configuration Files and Customization

### Threshold Configuration Files

The system includes pre-configured threshold files:

| File | Purpose | Usage |
|------|---------|--------|
| `thresholds_data_yfh_keep_iLIS.xlsx` | Optimized thresholds for iLIS analysis | AlphaFold3 workflows |
| `old/metrics_optimal_threshold.xlsx` | Legacy threshold configurations | AlphaFold2 workflows |

### Custom Parameter Configuration

**Common Parameters Across Workflows**:

| Parameter | Default | Description | Workflow Impact |
|-----------|---------|-------------|-----------------|
| `pae_cutoff` | 12 | PAE threshold for interaction filtering | Higher values = more permissive |
| `distance_cutoff` | 8 | Distance threshold in Angstroms (AF3 only) | Lower values = stricter contact definition |
| `multiprocessing` | enabled | Parallel processing for batch analysis | Affects processing speed |

Sources: README.md:19

## Integration Pipeline

### Advanced Integrated Processing

**Notebook**: `integrated_local_interaction_score_20250514.ipynb`

**Features**:
- Parallel processing of multiple protein pairs
- Comprehensive metric calculation (LIS, LIA, cLIS, cLIA, iLIS)
- Automated batch export to multiple formats
- Advanced visualization generation

**Use Cases**:
- Large-scale PPI screening
- Comparative analysis across datasets
- Research pipeline integration

Sources: System architecture diagrams

## Common Troubleshooting

### File Naming Issues

**Problem**: Files not recognized by processing scripts
**Solution**: Ensure file names follow the `protein1___protein2.*` convention with triple underscores

### Memory and Performance

**Problem**: Large datasets causing memory issues
**Solution**: 
- Use batch processing with `lis_analysis_colabfold.py`
- Enable multiprocessing in notebook configurations
- Process subsets of data iteratively

### Threshold Interpretation

**Problem**: Unclear PPI predictions
**Solution**:
- Apply both threshold conditions as described
- Consider organism-specific threshold adjustments
- Prioritize experimental validation for borderline cases

Sources: README.md:29, README.md:81

---