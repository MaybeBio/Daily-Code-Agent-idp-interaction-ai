# Batch Processing and Automation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb)
- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



This page covers techniques for processing large datasets and automating analysis workflows in the AFM-LIS system. The system provides both command-line utilities and notebook-based batch processing capabilities with parallel execution support.

For basic interaction analysis workflows, see [Basic Binary Interaction Analysis](#5.1). For multi-subunit complex analysis, see [Multi-subunit Complex Analysis](#5.2).

## Command-Line Batch Processing

### Single File Processing

The `lis_analysis_colabfold.py` utility provides command-line access for processing individual PDB/JSON pairs:

```bash
python lis_analysis_colabfold.py input.pdb input.json -o output_folder -p 12.0 -d 8.0
```

**Parameters:**
- `pdb_file`: Path to the PDB file
- `json_file`: Path to the corresponding JSON file
- `-o, --output_folder`: Output directory (default: `lis_output`)
- `-p, --pae_cutoff`: PAE cutoff value (default: 12.0)
- `-d, --distance_cutoff`: Distance cutoff for contacts (default: 8.0)

```mermaid
flowchart LR
    A[PDB_File] --> D["lis_analysis_colabfold.py"]
    B[JSON_File] --> D
    C[Parameters] --> D
    D --> E["colabfold_lis_analysis_to_df()"]
    E --> F[CSV_Output]
    
    subgraph "Core Functions"
        G["get_structure()"]
        H["parse_pdb_chains_from_structure()"]
        I["read_colabfold_json()"]
        J["transform_pae_matrix()"]
        K["calculate_contact_map_from_structure()"]
        L["calculate_mean_lis()"]
    end
    
    E -.-> G
    E -.-> H
    E -.-> I
    E -.-> J
    E -.-> K
    E -.-> L
```

Sources: [lis_analysis_colabfold.py:287-312]()

### Core Processing Function

The `colabfold_lis_analysis_to_df` function handles the main processing pipeline:

| Function | Purpose | Input | Output |
|----------|---------|-------|--------|
| `get_structure()` | Parse PDB structure | PDB file path | BioPython Structure |
| `parse_pdb_chains_from_structure()` | Extract chain information | Structure object | Chain order, lengths |
| `read_colabfold_json()` | Load ColabFold metrics | JSON file path | PAE, pTM, ipTM, pLDDT |
| `transform_pae_matrix()` | Convert PAE to LIS | PAE matrix, cutoff | LIS transformation |
| `calculate_contact_map_from_structure()` | Generate contact map | Structure, distance cutoff | Contact matrix |
| `calculate_mean_lis()` | Compute chain-pair metrics | Transformed map, chain lengths | Mean LIS matrix |

Sources: [lis_analysis_colabfold.py:120-283]()

## Parallel Batch Processing

### Integrated Processing Pipeline

The integrated notebook provides advanced batch processing with parallel execution using `ProcessPoolExecutor`:

```mermaid
flowchart TD
    A["Base Directory"] --> B["get_subdirectories()"]
    B --> C["Folder List"]
    C --> D["process_files_in_folder()"]
    
    subgraph "Parallel Processing"
        D --> E["ProcessPoolExecutor"]
        E --> F["process_interaction_results_if_needed()"]
        F --> G["process_interaction_results()"]
        G --> H["TSV Output"]
    end
    
    H --> I["combine_tsv_files_incrementally()"]
    I --> J["Combined CSV"]
    
    subgraph "Core Analysis Functions"
        K["create_structure_interaction_map()"]
        L["load_pae_data()"]
        M["calculate_interaction_areas()"]
        N["calculate_inversed_pae()"]
        O["calculate_residue_counts()"]
    end
    
    G -.-> K
    G -.-> L
    G -.-> M
    G -.-> N
    G -.-> O
```

Sources: [integrated_local_interaction_score_20250514.ipynb:364-425]()

### Directory Structure Processing

The system automatically processes hierarchical directory structures:

**Expected Input Structure:**
```
colabfold_output/
├── screen_1/
│   ├── protein1___protein2_unrelaxed_rank_001_model_1.pdb
│   ├── protein1___protein2_scores_rank_001_model_1.json
│   └── ...
├── screen_2/
└── screen_3/
```

**Generated Output Structure:**
```
analysis_pae_12/
├── screen_1/
│   ├── protein1___protein2_rank_001_lis.tsv
│   └── ...
└── analysis_pae_12_all_ranks/
    ├── screen_1_lis_all_ranks.csv
    └── screen_2_lis_all_ranks.csv
```

Sources: [integrated_local_interaction_score_20250514.ipynb:525-551]()

### Incremental Processing

The `process_interaction_results_if_needed` function implements incremental processing to avoid recomputing existing results:

| Feature | Implementation | Benefit |
|---------|----------------|---------|
| **File Existence Check** | `os.path.exists(output_file)` | Skip completed analyses |
| **Automatic Resume** | Process only missing files | Handle interrupted runs |
| **Progress Tracking** | Per-folder completion | Monitor large batch jobs |

Sources: [integrated_local_interaction_score_20250514.ipynb:366-408]()

## Automated Result Aggregation

### TSV Combination Pipeline

The `combine_tsv_files_incrementally` function aggregates individual TSV results:

```mermaid
flowchart LR
    A["Input Directory"] --> B["List TSV Files"]
    B --> C{"Check Existing\nCombined File"}
    C -->|Exists| D["Load Existing Data"]
    C -->|New| E["Initialize Empty"]
    
    D --> F["Identify New Files"]
    E --> F
    F --> G["Read New TSVs"]
    G --> H["Concatenate DataFrames"]
    H --> I["Save Combined CSV"]
    
    subgraph "Incremental Logic"
        J["existing_files = set()"]
        K["Track source_file column"]
        L["Skip processed files"]
    end
    
    F -.-> J
    G -.-> K
    H -.-> L
```

Sources: [integrated_local_interaction_score_20250514.ipynb:428-469]()

### File Search and Filtering

The system includes utilities for finding and filtering result files:

```python
def find_files(directory, search_terms):
    file_names = []
    for term in search_terms:
        matching_files = glob.glob(f'{directory}/*{term}*.csv', recursive=True)
        for file in matching_files:
            file_name = os.path.basename(file)
            file_names.append(file_name)
    return file_names
```

Sources: [integrated_local_interaction_score_20250514.ipynb:584-594]()

## Configuration and Parameters

### Processing Parameters

| Parameter | Default | Purpose | Range |
|-----------|---------|---------|-------|
| `pae_cutoff` | 12.0 | PAE threshold for interactions | 8.0-15.0 |
| `distance_cutoff` | 8.0 | Contact distance threshold (Å) | 6.0-10.0 |
| `result_save` | "True" | Enable/disable file output | "True"/"False" |

### Parallel Processing Configuration

The system uses `ProcessPoolExecutor` for CPU-bound tasks:

```python
with ProcessPoolExecutor() as executor:
    futures = [executor.submit(process_interaction_results_if_needed, 
                              str(pdb_file), str(json_file), 
                              str(output_path), pae_cutoff, distance_cutoff) 
               for pdb_file in pdb_files]
```

Sources: [integrated_local_interaction_score_20250514.ipynb:419-424]()

## Data Processing and Thresholds

### Threshold Application

The system applies predefined thresholds from Excel files for PPI prediction:

```mermaid
flowchart TD
    A["df_threshold_yfh.xlsx"] --> B["Load Threshold Data"]
    B --> C["Extract Metric Thresholds"]
    C --> D{"For Each Metric"}
    
    D --> E["iLIS Thresholds"]
    D --> F["LIS Thresholds"]  
    D --> G["cLIS Thresholds"]
    D --> H["ipTM Thresholds"]
    D --> I["Confidence Thresholds"]
    
    subgraph "Threshold Levels"
        J["Threshold@0.10"]
        K["Threshold@0.05"]
        L["Threshold@0.01"]
    end
    
    E --> J
    F --> K
    G --> L
    H --> J
    I --> K
    
    M["calculate_score()"] --> N["Aggregate Score"]
```

Sources: [integrated_local_interaction_score_20250514.ipynb:697-733]()

### Score Calculation

The automated scoring system evaluates predictions based on multiple thresholds:

```python
def calculate_score(row, thresholds):
    score = 0
    for metric in thresholds:
        value = row[metric]
        if value >= thresholds[metric]['Threshold@0.01']:
            score += 1
        elif value >= thresholds[metric]['Threshold@0.05']:
            score += 1
        elif value >= thresholds[metric]['Threshold@0.10']:
            score += 1
    return score
```

Sources: [integrated_local_interaction_score_20250514.ipynb:719-729]()

## Output Generation

### Excel Report Generation

The system generates comprehensive Excel reports with multiple sheets:

| Sheet | Content | Purpose |
|-------|---------|---------|
| **Data** | Complete analysis results | Primary dataset |
| **README** | Column descriptions and benchmarks | Documentation |
| **Formatting** | Wrapped headers, optimal widths | Readability |

### Column Mapping and Cleaning

The system includes extensive column renaming and data cleaning:

```mermaid
flowchart LR
    A["Raw Column Names"] --> B["column_mapping dict"]
    B --> C["Renamed Columns"]
    C --> D["List Column Processing"]
    D --> E["extract_numbers()"]
    E --> F["process_list_column()"]
    F --> G["Clean Excel Output"]
    
    subgraph "Data Cleaning"
        H["Remove brackets"]
        I["Extract coordinates"]
        J["Sort and combine"]
        K["Comma separation"]
    end
    
    E -.-> H
    F -.-> I
    F -.-> J
    F -.-> K
```

Sources: [integrated_local_interaction_score_20250514.ipynb:641-686](), [integrated_local_interaction_score_20250514.ipynb:777-815]()

## Performance Considerations

### Memory Management

- **Incremental Processing**: Avoids loading all data simultaneously
- **File-based Storage**: Uses TSV/CSV for intermediate results
- **Selective Loading**: Processes only new/changed files

### Parallel Execution

- **CPU Utilization**: Leverages multiple cores via `ProcessPoolExecutor`
- **I/O Optimization**: Batch file operations where possible
- **Progress Monitoring**: Tracks completion status per folder

Sources: [integrated_local_interaction_score_20250514.ipynb:419-425](), [integrated_local_interaction_score_20250514.ipynb:538-551]()

---