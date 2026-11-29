# Integrated Scoring (iLIS)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb)
- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



## Purpose and Scope

The integrated Local Interaction Score (iLIS) is a composite metric that combines Local Interaction Score (LIS) and Contact Local Interaction Score (cLIS) to provide a unified assessment of protein-protein interactions. This page documents the calculation methodology, implementation details, and integration of iLIS within the AFM-LIS system.

For basic LIS and LIA calculations, see [LIS and LIA Calculation](#4.1). For contact-based analysis methodology, see [Contact Analysis (cLIS/cLIA)](#4.2). For PPI prediction using iLIS thresholds, see [PPI Prediction and Validation](#4.4).

## Calculation Methodology

The iLIS metric is calculated as the geometric mean of LIS and cLIS values:

```
iLIS = √(LIS × cLIS)
```

This formulation provides several advantages:
- Balances both PAE-based confidence (LIS) and structural contact validation (cLIS)
- Geometric mean prevents high scores when one component is zero
- Maintains interpretability while combining complementary information sources

### Mathematical Foundation

```mermaid
graph TD
    PAE["PAE Matrix<br/>Predicted Aligned Error"] --> TRANS["transform_pae_matrix()"]
    TRANS --> LIS_MAP["LIS Map<br/>(PAE < cutoff)"]
    
    PDB["PDB Structure"] --> CONTACT["calculate_contact_map_from_structure()"]
    CONTACT --> CONTACT_MAP["Contact Map<br/>(distance < 8Å)"]
    
    LIS_MAP --> LIS_CALC["calculate_mean_lis()"]
    LIS_CALC --> LIS["LIS<br/>Local Interaction Score"]
    
    LIS_MAP --> CLIS_FILTER["Contact Filtering<br/>LIS ∩ Contact"]
    CONTACT_MAP --> CLIS_FILTER
    CLIS_FILTER --> CLIS_CALC["calculate_mean_lis()"]
    CLIS_CALC --> CLIS["cLIS<br/>Contact LIS"]
    
    LIS --> ILIS["iLIS = √(LIS × cLIS)"]
    CLIS --> ILIS
    
    ILIS --> FINAL["Integrated Score<br/>0.0 - 1.0 range"]
```

**iLIS Calculation Flow**
Sources: [lis_analysis_colabfold.py:66-95](), [integrated_local_interaction_score_20250514.ipynb:20-57]()

## Implementation Details

### Core Calculation Functions

The iLIS calculation is implemented across multiple components in the system:

```mermaid
graph LR
    subgraph "colabfold_lis_analysis_to_df"
        MEAN_LIS["calculate_mean_lis()<br/>LIS calculation"]
        MEAN_CLIS["calculate_mean_lis()<br/>cLIS calculation"]
        ILIS_CALC["np.sqrt(LIS_val * cLIS_val)"]
    end
    
    subgraph "process_interaction_results"
        DOMAIN_PAE["inversed_mean_domain_pae_both"]
        CONTACT_PAE["inversed_mean_contact_pae_both"] 
        SQRT_CALC["np.sqrt(domain × contact)"]
    end
    
    MEAN_LIS --> ILIS_CALC
    MEAN_CLIS --> ILIS_CALC
    
    DOMAIN_PAE --> SQRT_CALC
    CONTACT_PAE --> SQRT_CALC
```

**iLIS Implementation Components**
Sources: [lis_analysis_colabfold.py:184-213](), [integrated_local_interaction_score_20250514.ipynb:283]()

### Key Implementation Functions

| Function | Location | Purpose |
|----------|----------|---------|
| `transform_pae_matrix` | [lis_analysis_colabfold.py:67-74]() | Convert PAE to LIS values |
| `calculate_contact_map_from_structure` | [lis_analysis_colabfold.py:79-94]() | Generate contact map from PDB |
| `calculate_mean_lis` | [lis_analysis_colabfold.py:99-115]() | Compute mean LIS/cLIS for chain pairs |
| `process_interaction_results` | [integrated_local_interaction_score_20250514.ipynb:221-329]() | Integrated processing pipeline |

Sources: [lis_analysis_colabfold.py:1-313](), [integrated_local_interaction_score_20250514.ipynb:1-917]()

### Chain Pair Processing

For multi-chain complexes, iLIS is calculated for each chain pair:

```mermaid
graph TD
    CHAINS["Chain Lengths<br/>[len_A, len_B, len_C]"] --> CUM["Cumulative Lengths<br/>[0, len_A, len_A+len_B]"]
    
    CUM --> LOOP["For each chain pair (i,j)"]
    LOOP --> EXTRACT["Extract submatrix<br/>transformed_map[si:ei, sj:ej]"]
    
    EXTRACT --> LIS_BLOCK["LIS block calculation<br/>mean of positive values"]
    EXTRACT --> CONTACT_FILTER["Apply contact mask<br/>block ∩ contact_map"]
    
    CONTACT_FILTER --> CLIS_BLOCK["cLIS block calculation<br/>mean of filtered values"]
    
    LIS_BLOCK --> ILIS_PAIR["iLIS[i,j] = √(LIS[i,j] × cLIS[i,j])"]
    CLIS_BLOCK --> ILIS_PAIR
```

**Chain Pair iLIS Calculation**
Sources: [lis_analysis_colabfold.py:188-213]()

## Integration with Other Metrics

The iLIS metric is designed to work alongside other AlphaFold confidence metrics:

| Metric | Range | Purpose | Relationship to iLIS |
|--------|-------|---------|---------------------|
| iLIS | 0.0 - 1.0 | Integrated interaction confidence | Primary composite metric |
| LIS | 0.0 - 1.0 | PAE-based interaction score | Component of iLIS |
| cLIS | 0.0 - 1.0 | Contact-filtered interaction score | Component of iLIS |
| ipTM | 0.0 - 1.0 | Interface confidence | Complementary structural metric |
| Confidence | 0.0 - 1.0 | Overall model confidence | `0.8 × ipTM + 0.2 × pTM` |

Sources: [lis_analysis_colabfold.py:169](), [integrated_local_interaction_score_20250514.ipynb:315]()

### Threshold Integration

The system uses pre-calculated thresholds for iLIS-based PPI prediction:

```mermaid
graph LR
    THRESH_FILE["thresholds_data_yfh_keep_iLIS.xlsx"] --> EXTRACT["Extract thresholds"]
    
    subgraph "Threshold Levels"
        T10["Threshold@0.10: 0.223"]
        T05["Threshold@0.05: 0.465"] 
        T01["Threshold@0.01: 0.716"]
    end
    
    EXTRACT --> T10
    EXTRACT --> T05
    EXTRACT --> T01
    
    ILIS_VAL["iLIS Value"] --> COMPARE["Compare with thresholds"]
    T10 --> COMPARE
    T05 --> COMPARE  
    T01 --> COMPARE
    
    COMPARE --> SCORE["Score calculation<br/>+1 for each threshold met"]
```

**iLIS Threshold Application**
Sources: [integrated_local_interaction_score_20250514.ipynb:697-734]()

## Pipeline Integration

### ColabFold Pipeline Integration

In the ColabFold processing pipeline, iLIS is calculated and stored with other metrics:

```mermaid
graph TD
    INPUT["PDB + JSON files"] --> PARSE["colabfold_lis_analysis_to_df()"]
    
    subgraph "Metric Calculation"
        LIS_CALC["LIS calculation"]
        CLIS_CALC["cLIS calculation"] 
        ILIS_CALC["iLIS = √(LIS × cLIS)"]
    end
    
    PARSE --> LIS_CALC
    PARSE --> CLIS_CALC
    LIS_CALC --> ILIS_CALC
    CLIS_CALC --> ILIS_CALC
    
    ILIS_CALC --> OUTPUT["DataFrame with iLIS column"]
    OUTPUT --> CSV["CSV output with all metrics"]
```

**ColabFold iLIS Integration**
Sources: [lis_analysis_colabfold.py:120-283]()

### Integrated Processing Pipeline

The integrated notebook provides comprehensive iLIS processing with parallel execution:

```mermaid
graph TD
    BASE_PATH["colabfold_output/"] --> GET_DIRS["get_subdirectories()"]
    GET_DIRS --> FOLDERS["List of analysis folders"]
    
    FOLDERS --> PARALLEL["ProcessPoolExecutor"]
    
    subgraph "Parallel Processing"
        PROC1["process_interaction_results_if_needed()"]
        PROC2["process_interaction_results_if_needed()"]
        PROC3["process_interaction_results_if_needed()"]
    end
    
    PARALLEL --> PROC1
    PARALLEL --> PROC2
    PARALLEL --> PROC3
    
    PROC1 --> TSV1["Individual TSV files"]
    PROC2 --> TSV2["Individual TSV files"]
    PROC3 --> TSV3["Individual TSV files"]
    
    TSV1 --> COMBINE["combine_tsv_files_incrementally()"]
    TSV2 --> COMBINE
    TSV3 --> COMBINE
    
    COMBINE --> FINAL_CSV["Combined CSV with iLIS"]
```

**Integrated Pipeline iLIS Processing**
Sources: [integrated_local_interaction_score_20250514.ipynb:364-469]()

## Output Formats and Storage

The iLIS metric is included in multiple output formats:

### CSV Output Structure
```
file_name,chain_1,chain_2,rank,model,iLIS,LIS,cLIS,iptm,confidence,...
protein1_protein2,1,2,1,1,0.456,0.523,0.398,0.67,0.634,...
```

### Excel Output with README
The integrated pipeline generates Excel files with embedded documentation:
- **Data sheet**: Complete results with iLIS and all metrics
- **README sheet**: Formula documentation and threshold benchmarks

Sources: [integrated_local_interaction_score_20250514.ipynb:854-891]()

### Integration Points

| Component | iLIS Usage | Output Format |
|-----------|------------|---------------|
| `lis_analysis_colabfold.py` | Command-line calculation | CSV with rounded iLIS (3 decimals) |
| Integrated notebook | Batch processing | Excel with iLIS + documentation |
| Threshold analysis | PPI prediction | Summary CSV with scores |

Sources: [lis_analysis_colabfold.py:264](), [integrated_local_interaction_score_20250514.ipynb:749]()

---