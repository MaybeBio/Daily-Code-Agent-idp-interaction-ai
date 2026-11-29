# Integrated Processing Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb)

</details>



## Purpose and Scope

The Integrated Processing Pipeline provides a comprehensive, automated system for large-scale protein-protein interaction analysis using AlphaFold predictions. This pipeline combines functionality from all other processing pipelines (for AlphaFold2 ColabFold [2.1](#2.1), AlphaFold2 Original [2.2](#2.2), and AlphaFold3 [2.3](#2.3)) into a unified, parallelized workflow capable of processing hundreds or thousands of protein structure predictions simultaneously.

Unlike the specialized pipelines that focus on specific AlphaFold versions, this integrated pipeline is designed for production-scale analysis with automated batch processing, incremental result aggregation, and sophisticated scoring systems. For basic binary interaction analysis, see [Basic Binary Interaction Analysis](#5.1). For batch processing techniques, see [Batch Processing and Automation](#5.3).

## System Architecture

The Integrated Processing Pipeline is implemented primarily in `integrated_local_interaction_score_20250514.ipynb` and provides a complete end-to-end workflow from raw AlphaFold outputs to publication-ready results.

```mermaid
graph TB
    subgraph "Input Layer"
        INPUT_DIRS["Input Directories<br/>colabfold_output/"]
        PDB_FILES["PDB Files<br/>protein1___protein2_unrelaxed_rank_*.pdb"]
        JSON_FILES["JSON Files<br/>protein1___protein2_scores_rank_*.json"]
        THRESH_FILE["Threshold File<br/>Excel format"]
    end
    
    subgraph "Core Processing Engine"
        MAIN_PROC["process_interaction_results()"]
        STRUCT_MAP["create_structure_interaction_map()"]
        PAE_LOAD["load_pae_data()"]
        AREA_CALC["calculate_interaction_areas()"]
        PLDDT_CALC["calculate_pLDDT_scores()"]
        PAE_CALC["calculate_pae_values()"]
    end
    
    subgraph "Parallel Processing Layer"
        FOLDER_PROC["process_files_in_folder()"]
        PARALLEL_EX["ProcessPoolExecutor"]
        BATCH_PROC["process_interaction_results_if_needed()"]
    end
    
    subgraph "Aggregation and Analysis"
        TSV_COMBINE["combine_tsv_files_incrementally()"]
        FILE_SEARCH["find_files()"]
        THRESHOLD_APPLY["calculate_score()"]
        ILIS_CALC["iLIS Calculation<br/>sqrt(LIS × cLIS)"]
    end
    
    subgraph "Output Generation"
        TSV_OUT["Individual TSV Files<br/>per protein pair"]
        COMBINED_CSV["Combined CSV Files<br/>*_lis_all_ranks.csv"]
        SUMMARY_CSV["Summary CSV<br/>*_summary.csv"]
        EXCEL_OUT["Detailed Excel<br/>*_combined.xlsx"]
    end
    
    INPUT_DIRS --> FOLDER_PROC
    PDB_FILES --> STRUCT_MAP
    JSON_FILES --> PAE_LOAD
    
    FOLDER_PROC --> PARALLEL_EX
    PARALLEL_EX --> BATCH_PROC
    BATCH_PROC --> MAIN_PROC
    
    MAIN_PROC --> STRUCT_MAP
    MAIN_PROC --> PAE_LOAD
    MAIN_PROC --> AREA_CALC
    MAIN_PROC --> PLDDT_CALC
    MAIN_PROC --> PAE_CALC
    
    MAIN_PROC --> TSV_OUT
    TSV_OUT --> TSV_COMBINE
    TSV_COMBINE --> COMBINED_CSV
    
    COMBINED_CSV --> FILE_SEARCH
    FILE_SEARCH --> THRESHOLD_APPLY
    THRESH_FILE --> THRESHOLD_APPLY
    THRESHOLD_APPLY --> ILIS_CALC
    ILIS_CALC --> SUMMARY_CSV
    ILIS_CALC --> EXCEL_OUT
```

**Sources:** [integrated_local_interaction_score_20250514.ipynb:1-917]()

## Core Processing Functions

The pipeline is built around a hierarchy of processing functions that handle different aspects of the analysis workflow.

```mermaid
graph TD
    subgraph "Main Processing Flow"
        MAIN["process_interaction_results()"]
        MAIN_NEEDED["process_interaction_results_if_needed()"]
        FOLDER["process_files_in_folder()"]
    end
    
    subgraph "Structure Analysis"
        STRUCT["create_structure_interaction_map()<br/>Line 20-57"]
        PLDDT_GET["get_pLDDT_scores()<br/>Line 59-69"]
        PLDDT_CALC["calculate_pLDDT_scores()<br/>Line 71-123"]
    end
    
    subgraph "PAE Processing"
        PAE_LOAD["load_pae_data()<br/>Line 125-143"]
        AREA_CALC["calculate_interaction_areas()<br/>Line 146-167"]
        AREA_COMP["comparing_interaction_area()<br/>Line 170-177"]
        PAE_VALUES["calculate_pae_values()<br/>Line 179-188"]
        PAE_INV["calculate_inversed_pae()<br/>Line 190-197"]
    end
    
    subgraph "Residue Analysis"
        RES_IDX["calculate_residue_indices()<br/>Line 199-204"]
        RES_COUNT["calculate_residue_counts()<br/>Line 206-219"]
    end
    
    subgraph "Parallel Processing"
        PROC_POOL["ProcessPoolExecutor<br/>Line 419-424"]
        FUTURES["as_completed()<br/>Line 421-424"]
    end
    
    FOLDER --> PROC_POOL
    PROC_POOL --> MAIN_NEEDED
    MAIN_NEEDED --> MAIN
    
    MAIN --> STRUCT
    MAIN --> PAE_LOAD
    MAIN --> AREA_CALC
    MAIN --> PLDDT_CALC
    
    PAE_LOAD --> AREA_CALC
    AREA_CALC --> AREA_COMP
    AREA_CALC --> PAE_VALUES
    PAE_VALUES --> PAE_INV
    AREA_CALC --> RES_IDX
    RES_IDX --> RES_COUNT
    
    STRUCT --> PLDDT_CALC
    PLDDT_GET --> PLDDT_CALC
```

**Sources:** [integrated_local_interaction_score_20250514.ipynb:20-219](), [integrated_local_interaction_score_20250514.ipynb:366-424]()

## Data Processing Workflow

The integrated pipeline processes protein structure predictions through several coordinated stages, each building upon the previous results.

### Structure Interaction Mapping

The `create_structure_interaction_map()` function analyzes PDB files to identify residue-residue contacts based on spatial proximity:

| Parameter | Default Value | Purpose |
|-----------|---------------|---------|
| `distance_cutoff` | 8 Å | Maximum distance for residue interaction |
| PDB parsing | BioPython PDBParser | Structure file processing |
| Atom selection | CB atoms (CA for glycine) | Representative atom per residue |

The function returns an interaction map matrix and protein chain lengths for downstream analysis.

**Sources:** [integrated_local_interaction_score_20250514.ipynb:20-57]()

### PAE Data Integration

The `load_pae_data()` function extracts confidence metrics from AlphaFold JSON files:

| Metric | Description | Usage |
|--------|-------------|-------|
| `plddt` | Per-residue confidence | Interface confidence calculation |
| `ptm` | Template modeling confidence | Overall structure quality |
| `iptm` | Interface template modeling | Interface-specific confidence |
| `pae` | Predicted Aligned Error matrix | LIS calculation basis |

**Sources:** [integrated_local_interaction_score_20250514.ipynb:125-143]()

### Parallel Processing Architecture

The pipeline implements sophisticated parallel processing to handle large datasets efficiently:

```mermaid
graph LR
    subgraph "Directory Structure"
        BASE["base_path/<br/>colabfold_output/"]
        FOLDER1["folder_1/"]
        FOLDER2["folder_2/"]
        FOLDERN["folder_n/"]
    end
    
    subgraph "Parallel Execution"
        EXECUTOR["ProcessPoolExecutor"]
        WORKER1["Worker Process 1"]
        WORKER2["Worker Process 2"]
        WORKERN["Worker Process N"]
    end
    
    subgraph "File Processing"
        PDB1["*.pdb files<br/>with _rank_00*"]
        JSON1["corresponding<br/>*.json files"]
        TSV1["output<br/>*_lis.tsv"]
    end
    
    BASE --> FOLDER1
    BASE --> FOLDER2
    BASE --> FOLDERN
    
    FOLDER1 --> EXECUTOR
    FOLDER2 --> EXECUTOR
    FOLDERN --> EXECUTOR
    
    EXECUTOR --> WORKER1
    EXECUTOR --> WORKER2
    EXECUTOR --> WORKERN
    
    WORKER1 --> PDB1
    WORKER1 --> JSON1
    WORKER1 --> TSV1
    
    WORKER2 --> PDB1
    WORKER2 --> JSON1
    WORKER2 --> TSV1
    
    WORKERN --> PDB1
    WORKERN --> JSON1
    WORKERN --> TSV1
```

**Sources:** [integrated_local_interaction_score_20250514.ipynb:364-424](), [integrated_local_interaction_score_20250514.ipynb:419-424]()

## Incremental Result Aggregation

The `combine_tsv_files_incrementally()` function implements sophisticated result aggregation that avoids reprocessing existing data:

### Incremental Processing Logic

1. **Existing File Detection**: Checks for previously combined results
2. **Source Tracking**: Maintains `source_file` column to track processed files
3. **Selective Processing**: Only processes new TSV files not in existing combined data
4. **Data Concatenation**: Merges new results with existing data

| Feature | Implementation | Benefit |
|---------|----------------|---------|
| File tracking | `source_file` column | Prevents duplicate processing |
| Selective loading | Set-based file comparison | Reduced processing time |
| Incremental updates | Pandas concatenation | Memory efficient |

**Sources:** [integrated_local_interaction_score_20250514.ipynb:428-469]()

## Threshold Application and Scoring

The integrated pipeline incorporates sophisticated scoring based on established thresholds derived from yeast-fly-human PPI benchmarks.

### Threshold Configuration

The pipeline reads threshold data from Excel files containing validated cutoffs:

| Metric | Threshold@0.10 | Threshold@0.05 | Threshold@0.01 | Purpose |
|--------|----------------|----------------|----------------|---------|
| iLIS | 0.223 | 0.465 | 0.716 | Integrated confidence |
| LIS | 0.168 | 0.257 | 0.439 | Domain-based confidence |
| cLIS | 0.298 | 0.464 | 0.716 | Contact-based confidence |
| ipTM | 0.48 | 0.59 | 0.72 | Interface quality |
| Confidence | 0.494 | 0.576 | 0.684 | Overall structure quality |

### Integrated LIS (iLIS) Calculation

The pipeline calculates iLIS using the geometric mean formula:

**iLIS = √(LIS × cLIS)**

This integrated score combines domain-based (`LIS`) and contact-based (`cLIS`) confidence measures to provide a more robust interaction prediction.

**Sources:** [integrated_local_interaction_score_20250514.ipynb:690-695](), [integrated_local_interaction_score_20250514.ipynb:703-733](), [integrated_local_interaction_score_20250514.ipynb:828-838]()

## Output Generation

The pipeline generates multiple output formats optimized for different use cases:

### Output File Types

| File Type | Content | Purpose |
|-----------|---------|---------|
| Individual TSV | Single protein pair analysis | Detailed examination |
| Combined CSV | All ranks for multiple pairs | Comparative analysis |
| Summary CSV | Key metrics and scores | Quick screening |
| Detailed Excel | Full results with metadata | Publication and sharing |

### Excel Output Structure

The Excel output includes multiple sheets:
- **Data**: Complete analysis results with all calculated metrics
- **README**: Column definitions and benchmark thresholds
- **Formatting**: Wrapped headers and optimized column widths

**Sources:** [integrated_local_interaction_score_20250514.ipynb:855-890]()

## Configuration Parameters

The integrated pipeline provides several configurable parameters for customization:

| Parameter | Default | Location | Purpose |
|-----------|---------|----------|---------|
| `pae_cutoff` | 12 | Line 526 | PAE threshold for interaction definition |
| `distance_cutoff` | 8 | Line 527 | Spatial distance for contact analysis |
| `base_path` | "colabfold_output" | Line 529 | Input directory path |
| `output_base` | "analysis_pae_12" | Line 530 | Output directory naming |

### Directory Structure Requirements

The pipeline expects a specific input directory organization:

```
colabfold_output/
├── experiment_1/
│   ├── protein1___protein2_unrelaxed_rank_001_alphafold2_ptm.pdb
│   ├── protein1___protein2_scores_rank_001_alphafold2_ptm.json
│   └── ...
├── experiment_2/
└── ...
```

**Sources:** [integrated_local_interaction_score_20250514.ipynb:525-531](), [integrated_local_interaction_score_20250514.ipynb:482-490]()

---