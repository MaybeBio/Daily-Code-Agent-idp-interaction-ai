# AFM-LIS Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [LICENSE](LICENSE)
- [README.md](README.md)

</details>



## Purpose and Scope

This document provides a comprehensive overview of the AlphaFold-Multimer Local Interaction Score (AFM-LIS) system, a computational framework for analyzing protein-protein interactions using AlphaFold predictions. The system processes AlphaFold outputs (PDB structures and JSON metadata) to calculate local interaction metrics and predict protein-protein interactions (PPIs).

The AFM-LIS system supports multiple AlphaFold versions and provides various processing pipelines for different use cases. For detailed processing workflows, see [Processing Pipelines](#2). For specific metric calculations, see [Metrics and Analysis](#4). For practical usage examples, see [Usage Examples and Workflows](#5).

## System Architecture

The AFM-LIS system consists of multiple processing pipelines, each optimized for different AlphaFold versions and execution environments. The architecture centers around Jupyter notebooks that implement the core algorithms, with supporting Python utilities for command-line processing.

```mermaid
graph TD
    subgraph "Input_Sources" ["Input Sources"]
        AF2_CF["ColabFold Outputs<br/>PDB + JSON"]
        AF2_OG["AlphaFold2 Original<br/>PDB + JSON"] 
        AF3["AlphaFold3 Outputs<br/>PDB + JSON"]
    end
    
    subgraph "Core_Processing" ["Core Processing Notebooks"]
        NB_CF["alphafold_interaction_scores_github_20240209.ipynb"]
        NB_OG["alphafold_interaction_scores_for_alphafold-multimer"]
        NB_AF3_MAIN["alphafold3_local_interaction_score.ipynb"]
        NB_AF3_CONTACT["alphafold3_lis_contact_v0.15.ipynb"]
        NB_INTEGRATED["integrated_local_interaction_score_20250514.ipynb"]
    end
    
    subgraph "Utilities" ["Python Utilities"]
        PY_UTIL["lis_analysis_colabfold.py"]
    end
    
    subgraph "Configuration" ["Configuration Files"] 
        THRESH_1["thresholds_data_yfh_keep_iLIS.xlsx"]
        THRESH_2["old/metrics_optimal_threshold.xlsx"]
    end
    
    subgraph "Outputs" ["Output Formats"]
        CSV["CSV Reports"]
        EXCEL["Excel Reports"] 
        VIZ["PAE/LIS Heatmaps"]
    end
    
    AF2_CF --> NB_CF
    AF2_CF --> PY_UTIL
    AF2_OG --> NB_OG
    AF3 --> NB_AF3_MAIN
    AF3 --> NB_AF3_CONTACT
    
    THRESH_1 --> NB_AF3_MAIN
    THRESH_2 --> NB_CF
    
    NB_CF --> CSV
    NB_CF --> EXCEL
    NB_OG --> CSV
    NB_OG --> EXCEL
    NB_AF3_MAIN --> VIZ
    NB_AF3_CONTACT --> CSV
    NB_INTEGRATED --> EXCEL
    PY_UTIL --> CSV
```

**AFM-LIS System Architecture Overview**

The system provides specialized processing paths for different AlphaFold versions, with each notebook implementing the core LIS/LIA calculation algorithms optimized for specific input formats and analysis requirements.

Sources: [README.md:1-99]()

## Core Data Processing Pipeline

The AFM-LIS processing pipeline transforms AlphaFold predictions into interaction scores through a series of algorithmic steps involving PAE matrix manipulation, contact analysis, and score integration.

```mermaid
graph LR
    subgraph "Raw_Inputs" ["Raw Inputs"]
        PDB["PDB Structure Files"]
        JSON["JSON Metadata<br/>PAE, pTM, ipTM, pLDDT"]
        CONFIG["Configuration<br/>PAE_cutoff: 12<br/>distance_cutoff: 8"]
    end
    
    subgraph "Core_Algorithm" ["Core Algorithm Pipeline"]
        PAE_EXTRACT["PAE Matrix Extraction"]
        PAE_TRANSFORM["PAE Transformation<br/>(1 - PAE/PAE_max)"]
        LIA_CALC["LIA Calculation<br/>Count interactions < PAE_cutoff"]
        LIS_CALC["LIS Calculation<br/>Mean transformed PAE"]
        CONTACT_FILTER["Contact Distance Filter<br/>< distance_cutoff Angstroms"]
        CLIA_CALC["cLIA Calculation<br/>Contact-filtered LIA"]
        CLIS_CALC["cLIS Calculation<br/>Contact-filtered LIS"]
        ILIS_CALC["iLIS Calculation<br/>sqrt(LIS × cLIS)"]
    end
    
    subgraph "PPI_Decision" ["PPI Decision Logic"]
        THRESH_CHECK["Threshold Evaluation<br/>Best: LIS≥0.203 & LIA≥3432<br/>Avg: LIS≥0.073 & LIA≥1610"]
        PPI_PRED["PPI Prediction<br/>Positive/Negative"]
    end
    
    subgraph "Output_Generation" ["Output Generation"]
        RESULTS["Structured Results<br/>DataFrame"]
        CSV_OUT["CSV Export"]
        EXCEL_OUT["Excel Export"]
        HEATMAP["Heatmap Visualization"]
    end
    
    PDB --> PAE_EXTRACT
    JSON --> PAE_EXTRACT
    CONFIG --> PAE_EXTRACT
    
    PAE_EXTRACT --> PAE_TRANSFORM
    PAE_TRANSFORM --> LIA_CALC
    PAE_TRANSFORM --> LIS_CALC
    PAE_EXTRACT --> CONTACT_FILTER
    CONTACT_FILTER --> CLIA_CALC
    CONTACT_FILTER --> CLIS_CALC
    LIS_CALC --> ILIS_CALC
    CLIS_CALC --> ILIS_CALC
    
    LIA_CALC --> THRESH_CHECK
    LIS_CALC --> THRESH_CHECK
    THRESH_CHECK --> PPI_PRED
    
    PPI_PRED --> RESULTS
    RESULTS --> CSV_OUT
    RESULTS --> EXCEL_OUT
    RESULTS --> HEATMAP
```

**Core Data Processing Pipeline**

The pipeline processes AlphaFold outputs through standardized algorithmic steps, with configuration parameters controlling PAE cutoffs and distance thresholds for contact analysis.

Sources: [README.md:1-29]()

## Platform and Version Support Matrix

The AFM-LIS system supports multiple AlphaFold versions with different execution environments and analysis capabilities. Each processing approach is optimized for specific input formats and use cases.

| AlphaFold Version | Processing Notebook | Execution Environment | Contact Analysis | Multi-subunit Support |
|-------------------|--------------------|--------------------|------------------|---------------------|
| AF2 ColabFold | `alphafold_interaction_scores_github_20240209.ipynb` | Local Jupyter | No | Yes |
| AF2 ColabFold | `lis_analysis_colabfold.py` | Command Line | No | Yes |
| AF2 Original | `alphafold_interaction_scores_for_alphafold-multimer` | Local Jupyter | No | Yes |
| AF3 | `alphafold3_local_interaction_score.ipynb` | Google Colab | Basic | Yes |
| AF3 | `alphafold3_lis_contact_v0.15.ipynb` | Local Jupyter | Advanced (cLIS/cLIA) | Yes |
| Mixed | `integrated_local_interaction_score_20250514.ipynb` | Local Jupyter | Yes | Yes |

Sources: [README.md:54-61]()

## Key Metrics and Scoring Framework

The AFM-LIS system implements a comprehensive scoring framework that transforms raw AlphaFold confidence metrics into interpretable interaction scores for PPI prediction.

### Primary Metrics

- **LIS (Local Interaction Score)**: Mean transformed PAE values at interaction interfaces, normalized to 0-1 scale where higher values indicate stronger predicted interactions
- **LIA (Local Interaction Area)**: Count of amino acid contacts below the PAE cutoff threshold, representing the size of the interaction interface
- **cLIS/cLIA (Contact LIS/LIA)**: Distance-filtered versions that consider only contacts within the specified distance cutoff (default 8Å)
- **iLIS (Integrated LIS)**: Geometric mean of LIS and cLIS, calculated as `sqrt(LIS × cLIS)` for comprehensive interaction assessment

### PPI Prediction Thresholds

The system employs established thresholds derived from validated protein datasets for binary PPI prediction:

**Positive PPI Prediction** requires **either** condition:
- **Best LIS** ≥ 0.203 **AND** **Best LIA** ≥ 3432
- **Average LIS** ≥ 0.073 **AND** **Average LIA** ≥ 1610

These thresholds are configurable through the threshold data files and may require adjustment for specific protein types or experimental contexts.

Sources: [README.md:21-29](), [README.md:70-75]()

## System Dependencies and Requirements

The AFM-LIS system requires a Python environment with scientific computing libraries for data processing, structural analysis, and multiprocessing support.

### Core Dependencies

| Package | Tested Version | Purpose |
|---------|---------------|---------|
| Python | 3.6.7+ | Runtime environment |
| NumPy | 1.19.4+ | Numerical computing for matrix operations |
| Pandas | 1.1.4+ | Data manipulation and DataFrame operations |
| Biopython | 1.78+ | PDB structure parsing and analysis |
| openpyxl | 3.0.5+ | Excel file generation and export |

### System Requirements

- **Multiprocessing support**: Required for parallel processing of large datasets
- **Jupyter Notebook**: For interactive analysis and visualization
- **Memory**: Sufficient RAM for PAE matrix operations (depends on protein complex size)

Sources: [README.md:44-52]()

## File Organization and Entry Points

The system organizes processing capabilities across multiple specialized notebooks and utilities, each serving specific analysis workflows and AlphaFold versions.

### Primary Processing Entry Points

- [`alphafold_interaction_scores_github_20240209.ipynb`](): Main processor for ColabFold outputs with comprehensive LIS/LIA analysis
- [`alphafold3_lis_contact_v0.15.ipynb`](): Advanced AF3 processor with contact analysis for multi-subunit complexes
- [`alphafold3_local_interaction_score.ipynb`](): Google Colab-compatible AF3 processor with visualization capabilities
- [`lis_analysis_colabfold.py`](): Command-line utility for automated ColabFold processing
- [`integrated_local_interaction_score_20250514.ipynb`](): Unified pipeline for comprehensive interaction analysis

### Configuration and Data Files

- [`thresholds_data_yfh_keep_iLIS.xlsx`](): Current optimal thresholds for PPI prediction
- [`old/metrics_optimal_threshold.xlsx`](): Legacy threshold configurations for backward compatibility

The system expects input files following the naming convention with protein names separated by `___` (triple underscore) for proper parsing and analysis.

Sources: [README.md:58-61](), [README.md:81-85]()

---