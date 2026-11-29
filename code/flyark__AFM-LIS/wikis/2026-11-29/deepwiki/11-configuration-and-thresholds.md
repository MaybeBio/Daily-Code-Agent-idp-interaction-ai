# Configuration and Thresholds

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [old/metrics_optimal_threshold.xlsx](old/metrics_optimal_threshold.xlsx)
- [thresholds_data_yfh_keep_iLIS.xlsx](thresholds_data_yfh_keep_iLIS.xlsx)

</details>



## Purpose and Scope

This document covers the configuration parameters and threshold values used throughout the AFM-LIS system for protein-protein interaction analysis. It explains the default settings, threshold derivation methodology, and how to customize these values for different use cases.

For information about using these configurations in specific processing workflows, see [Processing Pipelines](#2). For details about the calculation methods that use these thresholds, see [Metrics and Analysis](#4).

## Core Configuration Parameters

The AFM-LIS system uses several key configuration parameters that control the analysis behavior across all processing pipelines:

| Parameter | Default Value | Purpose | Scope |
|-----------|---------------|---------|--------|
| PAE Cutoff | 12.0 | Maximum PAE value for interaction consideration | All pipelines |
| Distance Cutoff | 8.0 Å | Maximum atomic distance for contact analysis | AF3 contact analysis |
| File Separator | `___` | Protein name separator in filenames | Input file parsing |
| Best LIS Threshold | 0.203 | Minimum LIS for positive PPI (best model) | Binary PPI prediction |
| Best LIA Threshold | 3432 | Minimum LIA for positive PPI (best model) | Binary PPI prediction |
| Average LIS Threshold | 0.073 | Minimum LIS for positive PPI (average) | Binary PPI prediction |
| Average LIA Threshold | 1610 | Minimum LIA for positive PPI (average) | Binary PPI prediction |

### Configuration Flow Across System Components

```mermaid
graph TD
    subgraph "Configuration Sources"
        DEFAULT_PAE["Default PAE Cutoff: 12"]
        DEFAULT_DIST["Default Distance Cutoff: 8"]
        THRESH_FILE["thresholds_data_yfh_keep_iLIS.xlsx"]
        OLD_THRESH["old/metrics_optimal_threshold.xlsx"]
    end
    
    subgraph "Processing Notebooks"
        AF2_CF["alphafold_interaction_scores_github_20240209.ipynb"]
        AF2_OG["alphafold_interaction_scores_for alphafold-multimer"]
        AF3_MAIN["alphafold3_local_interaction_score.ipynb"]
        AF3_CONTACT["alphafold3_lis_contact_v0.15.ipynb"]
    end
    
    subgraph "Configuration Variables"
        PAE_CUTOFF["pae_cutoff"]
        DIST_CUTOFF["distance_cutoff"]
        BASE_PATH["base_path"]
        SAVE_PATH["saving_base_path"]
    end
    
    subgraph "Analysis Functions"
        LIS_CALC["LIS Calculation"]
        LIA_CALC["LIA Calculation"]
        PPI_PRED["PPI Prediction"]
        CONTACT_ANALYSIS["Contact Analysis"]
    end
    
    DEFAULT_PAE --> PAE_CUTOFF
    DEFAULT_DIST --> DIST_CUTOFF
    THRESH_FILE --> PPI_PRED
    OLD_THRESH --> AF2_CF
    
    PAE_CUTOFF --> LIS_CALC
    PAE_CUTOFF --> LIA_CALC
    PAE_CUTOFF --> CONTACT_ANALYSIS
    DIST_CUTOFF --> CONTACT_ANALYSIS
    
    BASE_PATH --> AF2_CF
    BASE_PATH --> AF2_OG
    SAVE_PATH --> AF2_CF
    SAVE_PATH --> AF2_OG
    
    LIS_CALC --> PPI_PRED
    LIA_CALC --> PPI_PRED
```

**Sources:** [README.md:19](), [README.md:25-27]()

## Threshold Derivation and Validation

### PPI Prediction Thresholds

The system uses a dual-threshold approach for binary protein-protein interaction prediction, derived from comprehensive analysis of reference datasets:

```mermaid
graph LR
    subgraph "Reference Datasets"
        FLY_DATA["Fly Dataset<br/>Tang et al. 2023"]
        HUMAN_DATA["Human Dataset<br/>Braun et al. 2009"]
    end
    
    subgraph "Threshold Analysis"
        BEST_ANALYSIS["Best Model Analysis<br/>LIS ≥ 0.203<br/>LIA ≥ 3432"]
        AVG_ANALYSIS["Average Model Analysis<br/>LIS ≥ 0.073<br/>LIA ≥ 1610"]
    end
    
    subgraph "Decision Logic"
        PPI_DECISION["Positive PPI Prediction<br/>IF (Best_LIS ≥ 0.203 AND Best_LIA ≥ 3432)<br/>OR (Avg_LIS ≥ 0.073 AND Avg_LIA ≥ 1610)"]
    end
    
    FLY_DATA --> BEST_ANALYSIS
    HUMAN_DATA --> BEST_ANALYSIS
    FLY_DATA --> AVG_ANALYSIS
    HUMAN_DATA --> AVG_ANALYSIS
    
    BEST_ANALYSIS --> PPI_DECISION
    AVG_ANALYSIS --> PPI_DECISION
```

**Sources:** [README.md:23-29]()

### Threshold Files Structure

The system maintains threshold data in Excel files with specific organizational structure:

| File | Purpose | Content |
|------|---------|---------|
| `thresholds_data_yfh_keep_iLIS.xlsx` | Current optimal thresholds with iLIS integration | Multi-sheet threshold data |
| `old/metrics_optimal_threshold.xlsx` | Legacy threshold analysis | Historical threshold derivation |

**Sources:** [thresholds_data_yfh_keep_iLIS.xlsx](), [old/metrics_optimal_threshold.xlsx]()

## Pipeline-Specific Configuration

### AlphaFold2 ColabFold Configuration

The ColabFold pipeline uses standard configuration parameters with file path specifications:

```mermaid
graph TD
    subgraph "Input Configuration"
        BASE_PATH_VAR["base_path variable"]
        SAVE_PATH_VAR["saving_base_path variable"]
        FILE_PATTERN["filename pattern:<br/>protein1___protein2"]
    end
    
    subgraph "Processing Parameters"
        PAE_12["PAE cutoff: 12"]
        JSON_PARSE["JSON parsing"]
        PDB_PARSE["PDB parsing"]
    end
    
    subgraph "Output Configuration"
        CSV_OUT["CSV output"]
        EXCEL_OUT["Excel output"]
    end
    
    BASE_PATH_VAR --> JSON_PARSE
    BASE_PATH_VAR --> PDB_PARSE
    FILE_PATTERN --> JSON_PARSE
    FILE_PATTERN --> PDB_PARSE
    PAE_12 --> JSON_PARSE
    
    SAVE_PATH_VAR --> CSV_OUT
    SAVE_PATH_VAR --> EXCEL_OUT
```

**Sources:** [README.md:58](), [README.md:81-83]()

### AlphaFold3 Contact Analysis Configuration

The AlphaFold3 pipeline extends standard configuration with contact-specific parameters:

```mermaid
graph TD
    subgraph "Standard Parameters"
        PAE_CUTOFF_AF3["PAE cutoff: 12"]
        DIST_CUTOFF_AF3["Distance cutoff: 8 Å"]
    end
    
    subgraph "Contact Analysis"
        CLIS_CALC["cLIS calculation"]
        CLIA_CALC["cLIA calculation"]
        ILIS_CALC["iLIS calculation<br/>sqrt(LIS × cLIS)"]
    end
    
    subgraph "Output Formats"
        CSV_SAVE["CSV save functionality"]
        HEATMAP_VIZ["PAE/LIS heatmaps"]
        IPTM_VIZ["ipTM heatmaps"]
    end
    
    PAE_CUTOFF_AF3 --> CLIS_CALC
    PAE_CUTOFF_AF3 --> CLIA_CALC
    DIST_CUTOFF_AF3 --> CLIS_CALC
    DIST_CUTOFF_AF3 --> CLIA_CALC
    
    CLIS_CALC --> ILIS_CALC
    CLIS_CALC --> CSV_SAVE
    CLIA_CALC --> ILIS_CALC
    CLIA_CALC --> CSV_SAVE
    
    ILIS_CALC --> CSV_SAVE
```

**Sources:** [README.md:19](), [README.md:56]()

## Customization Guidelines

### Adjusting PAE and Distance Cutoffs

The default cutoffs can be modified based on specific research requirements:

| Use Case | Recommended PAE Cutoff | Recommended Distance Cutoff | Rationale |
|----------|------------------------|----------------------------|-----------|
| High-confidence interactions | 8-10 | 6-7 Å | Stricter criteria for confident predictions |
| Exploratory analysis | 15-20 | 10-12 Å | Broader interaction detection |
| Multi-subunit complexes | 12 (default) | 8 Å (default) | Balanced sensitivity and specificity |

### Customizing PPI Thresholds

When working with different protein types or experimental conditions, threshold adjustment may be necessary:

```mermaid
flowchart TD
    START["Start with default thresholds"]
    VALIDATE["Validate against known interactions"]
    
    subgraph "Threshold Adjustment Process"
        CHECK_SENS["Check sensitivity:<br/>True positives detected?"]
        CHECK_SPEC["Check specificity:<br/>False positives acceptable?"]
        ADJUST_UP["Increase thresholds<br/>(reduce false positives)"]
        ADJUST_DOWN["Decrease thresholds<br/>(increase sensitivity)"]
    end
    
    EXPERIMENTAL_VAL["Experimental validation<br/>recommended for new thresholds"]
    
    START --> VALIDATE
    VALIDATE --> CHECK_SENS
    CHECK_SENS --> CHECK_SPEC
    CHECK_SPEC --> ADJUST_UP
    CHECK_SPEC --> ADJUST_DOWN
    ADJUST_UP --> EXPERIMENTAL_VAL
    ADJUST_DOWN --> EXPERIMENTAL_VAL
```

**Sources:** [README.md:29]()

### File System Configuration

Path configuration requires modification of notebook variables:

| Notebook | Path Variables | Purpose |
|----------|----------------|---------|
| `alphafold_interaction_scores_github_20240209.ipynb` | `base_path`, `saving_base_path` | Input and output directories |
| `alphafold_interaction_scores_for alphafold-multimer` | `base_path`, `saving_base_path` | Input and output directories |

The file naming convention expects protein names separated by `___` (three underscores). Alternative separators require code modification in the parsing logic.

**Sources:** [README.md:81-83]()

## Configuration Validation

### Pre-Analysis Validation Checklist

Before running analysis, verify the following configuration elements:

- [ ] PAE cutoff appropriate for confidence level required
- [ ] Distance cutoff suitable for interaction detection sensitivity  
- [ ] Input file naming follows `protein1___protein2` convention
- [ ] Base path points to directory containing PDB and JSON files
- [ ] Output path is writable and has sufficient space
- [ ] Threshold values align with experimental validation requirements

### Post-Analysis Configuration Review

After obtaining results, consider adjusting configuration if:

- High proportion of weak predictions (near threshold values)
- Known positive interactions not detected (increase sensitivity)
- Excessive false positive predictions (increase stringency)
- Multi-subunit complexes require contact-based analysis (use AF3 pipeline)

**Sources:** [README.md:29](), [README.md:4]()

---