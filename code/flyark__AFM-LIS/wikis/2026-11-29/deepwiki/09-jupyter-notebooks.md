# Jupyter Notebooks

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb)
- [alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb)
- [old/alphafold_interaction_scores_github_20240209.ipynb](old/alphafold_interaction_scores_github_20240209.ipynb)

</details>



## Purpose and Scope

This document provides comprehensive documentation of the Jupyter notebooks that form the core user interface of the AFM-LIS system. These notebooks enable interactive analysis of AlphaFold structure predictions to calculate Local Interaction Scores (LIS), Local Interaction Areas (LIA), and related protein-protein interaction metrics.

For information about the underlying calculation methods and algorithms, see [Metrics and Analysis](#4). For command-line utilities and programmatic access, see [Python Utilities](#3.2).

## Notebook Categories

The AFM-LIS system includes several categories of Jupyter notebooks, each designed for specific AlphaFold versions and execution environments:

```mermaid
graph TB
    subgraph "AlphaFold2/ColabFold"
        AF2_CF["alphafold_interaction_scores_github_20240209.ipynb"]
        AF2_OG["alphafold_interaction_scores_for_alphafold-multimer"]
    end
    
    subgraph "AlphaFold3"
        AF3_MAIN["alphafold3_local_interaction_score.ipynb"]
        AF3_CONTACT["alphafold3_lis_contact_v0.15.ipynb"]
    end
    
    subgraph "Integrated Processing"
        INTEGRATED["integrated_local_interaction_score_20250514.ipynb"]
    end
    
    subgraph "Execution Environments"
        COLAB["Google Colab<br/>Cloud Execution"]
        LOCAL["Local Jupyter<br/>Desktop Environment"]
    end
    
    AF3_MAIN --> COLAB
    AF3_CONTACT --> LOCAL
    AF2_CF --> LOCAL
    AF2_OG --> LOCAL
    INTEGRATED --> LOCAL
```

Sources: [alphafold3_local_interaction_score.ipynb:1-50](), [alphafold3_local_interaction_score_v0.15.ipynb:1-50](), [old/alphafold_interaction_scores_github_20240209.ipynb:1-50]()

## Primary Notebooks

### AlphaFold3 Main Processor

The `alphafold3_local_interaction_score.ipynb` notebook serves as the primary interface for AlphaFold3 structure analysis. It is designed for Google Colab execution and provides comprehensive visualization and analysis capabilities.

#### Core Functions

```mermaid
graph LR
    INPUT["AF3 JSON + CIF Files"] --> TRANSFORM["transform_pae_matrix()"]
    TRANSFORM --> LIS_CALC["calculate_mean_lis()"]
    TRANSFORM --> CONTACT["calculate_contact_map()"]
    CONTACT --> COMBINED["Combined cLIS Analysis"]
    LIS_CALC --> PLOT["afm3_plot()"]
    COMBINED --> PLOT
    PLOT --> OUTPUT["6-Panel Visualization"]
    
    JSON_GEN["generate_json_paths()"] --> BATCH["afm3_plot_average()"]
    BATCH --> DF["afm3_plot_average_to_df()"]
    DF --> CSV["CSV Results"]
```

Sources: [alphafold3_local_interaction_score.ipynb:176-235](), [alphafold3_local_interaction_score.ipynb:275-412]()

#### Key Parameters

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `pae_cutoff` | 12.0 | PAE threshold for interaction detection |
| `distance_cutoff` | 8.0 | Contact distance threshold in Angstroms |
| `number_of_models` | 5 | Number of AF3 models to process |
| `result_save` | "True" | Enable CSV output generation |

Sources: [alphafold3_local_interaction_score.ipynb:1002-1004]()

### AlphaFold3 Contact Analysis (v0.15)

The `alphafold3_lis_contact_v0.15.ipynb` notebook focuses on contact-based analysis for multi-subunit complexes, optimized for local execution.

#### Analysis Workflow

```mermaid
sequenceDiagram
    participant USER as "User"
    participant NB as "Notebook"
    participant CIF as "CIF Parser"
    participant CALC as "LIS Calculator"
    participant VIZ as "Visualizer"
    
    USER->>NB: Upload AF3 ZIP file
    NB->>NB: Extract and organize files
    NB->>CIF: calculate_contact_map()
    CIF-->>NB: Contact matrix
    NB->>CALC: transform_pae_matrix()
    CALC-->>NB: LIS matrix
    NB->>CALC: calculate_mean_lis()
    CALC-->>NB: cLIS matrix
    NB->>VIZ: afm3_plot()
    VIZ-->>USER: 6-panel visualization
    NB->>NB: afm3_plot_average_to_df()
    NB-->>USER: CSV results
```

Sources: [alphafold3_local_interaction_score_v0.15.ipynb:245-377](), [alphafold3_local_interaction_score_v0.15.ipynb:576-721]()

### AlphaFold2 ColabFold Processor

The legacy `alphafold_interaction_scores_github_20240209.ipynb` notebook handles ColabFold-generated AlphaFold2 outputs with parallel processing capabilities.

#### Processing Architecture

```mermaid
graph TB
    subgraph "Input Processing"
        PDB["PDB Files"] --> PARSE["PDB.PDBParser()"]
        JSON["JSON Files"] --> LOAD["json.load()"]
    end
    
    subgraph "Core Calculation"
        PARSE --> CALC["calculate_pae()"]
        LOAD --> CALC
        CALC --> SCALE["reverse_and_scale_matrix()"]
        SCALE --> METRICS["LIS/LIA Calculation"]
    end
    
    subgraph "Batch Processing"
        METRICS --> SINGLE["process_pdb_files()"]
        SINGLE --> PARALLEL["process_pdb_files_parallel()"]
        PARALLEL --> POOL["multiprocessing.Pool"]
    end
    
    subgraph "Output Generation"
        POOL --> DF["pandas.DataFrame"]
        DF --> CSV["CSV Export"]
        DF --> EXCEL["Excel Export"]
    end
```

Sources: [old/alphafold_interaction_scores_github_20240209.ipynb:22-235](), [old/alphafold_interaction_scores_github_20240209.ipynb:332-344]()

## Input/Output Specifications

### AlphaFold3 Input Format

AlphaFold3 notebooks expect specific file naming conventions and structures:

```mermaid
graph LR
    subgraph "Required Files"
        JSON1["model_id_full_data_0.json<br/>model_id_full_data_1.json<br/>..."]
        CIF1["model_id_model_0.cif<br/>model_id_model_1.cif<br/>..."]
        CONF["model_id_summary_confidences_0.json<br/>model_id_summary_confidences_1.json<br/>..."]
    end
    
    subgraph "Data Structure"
        JSON1 --> PAE["pae matrix"]
        JSON1 --> CHAINS["token_chain_ids"]
        CONF --> IPTM["chain_pair_iptm"]
        CIF1 --> ATOMS["Atomic coordinates"]
    end
```

Sources: [alphafold3_local_interaction_score.ipynb:276-292](), [alphafold3_local_interaction_score.ipynb:388-393]()

### AlphaFold2 Input Format

AlphaFold2/ColabFold notebooks use a different naming convention:

```mermaid
graph LR
    subgraph "File Naming"
        PDB["protein1___protein2_unrelaxed_rank_001_alphafold2_ptm_model_1.pdb"]
        JSON_AF2["protein1___protein2_scores_rank_001_alphafold2_ptm_model_1.json"]
    end
    
    subgraph "Parsing Logic"
        PDB --> SPLIT1["Split on '___'"]
        SPLIT1 --> PROT1["protein_1 = protein1"]
        SPLIT1 --> PROT2["protein_2 = protein2"]
        JSON_AF2 --> METRICS_AF2["pae, plddt, ptm, iptm"]
    end
```

Sources: [old/alphafold_interaction_scores_github_20240209.ipynb:34-49]()

### Output Data Schema

All notebooks generate standardized output with consistent column naming:

| Column | AF2 Notebooks | AF3 Notebooks | Description |
|--------|---------------|---------------|-------------|
| `folder_name` | ❌ | ✅ | Source directory identifier |
| `model_number` | `Rank` | ✅ | Model ranking/numbering |
| `protein_1` | `Protein_1` | ✅ | First protein identifier |
| `protein_2` | `Protein_2` | ✅ | Second protein identifier |
| `LIS` | `Local_Score_i_avg` | ✅ | Local Interaction Score |
| `LIA` | `Local_Area_i_avg` | ✅ | Local Interaction Area |
| `cLIS` | ❌ | ✅ | Contact-filtered LIS |
| `cLIA` | ❌ | ✅ | Contact-filtered LIA |
| `iLIS` | ❌ | ✅ | Integrated LIS (√(LIS×cLIS)) |
| `iptm` | `ipTM` | ✅ | Interface predicted TM-score |

Sources: [alphafold3_local_interaction_score.ipynb:707-721](), [old/alphafold_interaction_scores_github_20240209.ipynb:175-215]()

## Execution Patterns

### Interactive Analysis Workflow

The notebooks follow a consistent execution pattern for interactive analysis:

```mermaid
sequenceDiagram
    participant U as "User"
    participant NB as "Notebook"
    participant FS as "File System"
    participant CALC as "Calculator"
    participant VIZ as "Visualizer"
    
    U->>NB: Mount Google Drive / Set paths
    U->>NB: Install dependencies
    NB->>FS: Load function definitions
    U->>FS: Upload structure files
    U->>NB: Set analysis parameters
    NB->>CALC: Process individual models
    CALC->>VIZ: Generate visualizations
    VIZ-->>U: Display results
    NB->>CALC: Average across models
    CALC-->>U: Final statistics
    NB->>FS: Save CSV results
```

Sources: [alphafold3_local_interaction_score.ipynb:87-111](), [alphafold3_local_interaction_score.ipynb:997-1017]()

### Batch Processing Configuration

For large-scale analysis, notebooks support batch processing with configurable parameters:

```mermaid
graph TB
    subgraph "Configuration"
        BASE["base_path = '/content/alphafold3'"]
        CUTOFF["pae_cutoff = 12"]
        DIST["distance_cutoff = 8"]
        MODELS["number_of_models = 5"]
    end
    
    subgraph "Processing Loop"
        SUBDIRS["get_subdirectories()"] --> PATHS["generate_json_paths()"]
        PATHS --> INDIVIDUAL["afm3_plot()"]
        INDIVIDUAL --> AVERAGE["afm3_plot_average()"]
        AVERAGE --> EXPORT["afm3_plot_average_to_df()"]
    end
    
    CUTOFF --> INDIVIDUAL
    DIST --> INDIVIDUAL
    MODELS --> PATHS
```

Sources: [alphafold3_local_interaction_score.ipynb:432-445](), [alphafold3_local_interaction_score.ipynb:1007-1014]()

## Visualization Capabilities

### Six-Panel Analysis Display

AlphaFold3 notebooks generate comprehensive six-panel visualizations:

```mermaid
graph TB
    subgraph "Visualization Panels"
        PANEL1["PAE Matrix<br/>Raw Error Values"]
        PANEL2["LIA Map<br/>Interaction Areas"]
        PANEL3["cLIA Map<br/>Contact-filtered Areas"]
        PANEL4["LIS Heatmap<br/>Subunit Interactions"]
        PANEL5["iLIS Heatmap<br/>Integrated Scores"]
        PANEL6["ipTM Heatmap<br/>Confidence Metrics"]
    end
    
    subgraph "Data Sources"
        PAE_MAT["pae_matrix"] --> PANEL1
        TRANSFORM["transform_pae_matrix()"] --> PANEL2
        CONTACT["calculate_contact_map()"] --> PANEL3
        MEAN_LIS["calculate_mean_lis()"] --> PANEL4
        ILIS["sqrt(LIS × cLIS)"] --> PANEL5
        IPTM_DATA["chain_pair_iptm"] --> PANEL6
    end
```

Sources: [alphafold3_local_interaction_score.ipynb:294-412]()

## Version Compatibility

The notebook ecosystem has evolved to support different AlphaFold versions with backward compatibility considerations:

| Notebook | AlphaFold Version | Python Dependencies | Execution Environment |
|----------|-------------------|---------------------|----------------------|
| `alphafold3_local_interaction_score.ipynb` | AF3 | `biopython`, `scipy` | Google Colab |
| `alphafold3_lis_contact_v0.15.ipynb` | AF3 | `biopython`, `scipy` | Local Jupyter |
| `alphafold_interaction_scores_github_20240209.ipynb` | AF2/ColabFold | `biopython`, `multiprocessing` | Local Jupyter |

Sources: [alphafold3_local_interaction_score.ipynb:127-152](), [alphafold3_local_interaction_score_v0.15.ipynb:127-144](), [old/alphafold_interaction_scores_github_20240209.ipynb:10-20]()

---