# Python Utilities

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



This page documents the command-line utilities and programmatic Python interfaces available in the AFM-LIS system. These utilities provide programmatic access to the core LIS calculation algorithms and enable batch processing of AlphaFold structure predictions.

The primary utility is `lis_analysis_colabfold.py`, which serves as a standalone command-line interface for processing ColabFold outputs. For interactive Jupyter notebook workflows, see [Jupyter Notebooks](#3.1). For detailed methodology on the calculations performed, see [LIS and LIA Calculation](#4.1) and [Contact Analysis (cLIS/cLIA)](#4.2).

## Command-Line Interface

### lis_analysis_colabfold.py Script

The `lis_analysis_colabfold.py` script provides a complete command-line interface for processing ColabFold PDB and JSON file pairs. This utility implements the full LIS calculation pipeline including contact analysis and integrated scoring.

**Basic Usage:**
```bash
python lis_analysis_colabfold.py input.pdb input_scores.json -o output_folder
```

**Command-Line Arguments:**

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `pdb_file` | Required | - | Path to the ColabFold PDB structure file |
| `json_file` | Required | - | Path to the ColabFold JSON scores file |
| `-o, --output_folder` | Optional | `lis_output` | Output directory for results |
| `-p, --pae_cutoff` | Float | `12.0` | PAE threshold for interaction detection |
| `-d, --distance_cutoff` | Float | `8.0` | Distance threshold for contact analysis |

#### Command-Line Processing Flow

```mermaid
graph TB
    CLI["main()"] --> PARSE["argparse.ArgumentParser"]
    PARSE --> VALIDATE["Validate Arguments"]
    VALIDATE --> MKDIR["os.makedirs(output_folder)"]
    MKDIR --> PROCESS["colabfold_lis_analysis_to_df()"]
    
    PROCESS --> PDB_PARSE["get_structure(pdb_file)"]
    PROCESS --> JSON_READ["read_colabfold_json(json_file)"]
    
    PDB_PARSE --> CHAINS["parse_pdb_chains_from_structure()"]
    JSON_READ --> PAE_DATA["PAE Matrix + Confidence Scores"]
    
    CHAINS --> CONTACT["calculate_contact_map_from_structure()"]
    PAE_DATA --> TRANSFORM["transform_pae_matrix()"]
    
    CONTACT --> CLIA["cLIA Map Generation"]
    TRANSFORM --> LIA["LIA Map Generation"]
    
    LIA --> CALC_LIS["calculate_mean_lis()"]
    CLIA --> CALC_CLIS["calculate_mean_lis() for cLIS"]
    
    CALC_LIS --> INTEGRATE["iLIS = sqrt(LIS × cLIS)"]
    CALC_CLIS --> INTEGRATE
    
    INTEGRATE --> GROUP["Chain Pair Grouping & Symmetry"]
    GROUP --> OUTPUT["CSV Output Generation"]
    
    OUTPUT --> SAVE["df_final.to_csv()"]
```

Sources: [lis_analysis_colabfold.py:287-312]()

## Core Processing Functions

### Structure and Data Parsing

The utility implements several key parsing functions that form the foundation of the analysis pipeline:

#### PDB Structure Parsing

```mermaid
graph LR
    PDB_FILE["PDB File"] --> PARSER["PDBParser(QUIET=True)"]
    PARSER --> STRUCTURE["Bio.PDB Structure Object"]
    
    STRUCTURE --> CHAINS["parse_pdb_chains_from_structure()"]
    CHAINS --> CHAIN_ORDER["chain_order: ['A', 'B', 'C', ...]"]
    CHAINS --> CHAIN_LENGTHS["chain_lengths: [150, 200, 180, ...]"]
    
    STRUCTURE --> CONTACT_CALC["calculate_contact_map_from_structure()"]
    CONTACT_CALC --> CB_COORDS["CB/CA Coordinate Extraction"]
    CB_COORDS --> DIST_MATRIX["scipy.spatial.distance.pdist()"]
    DIST_MATRIX --> CONTACT_MAP["Contact Map (distance < 8Å)"]
```

The `get_structure()` function uses BioPython's PDBParser to create structure objects, while `parse_pdb_chains_from_structure()` extracts chain information without filtering water residues.

Sources: [lis_analysis_colabfold.py:13-35]()

#### JSON Data Extraction

The `read_colabfold_json()` function processes ColabFold output files containing confidence metrics:

| JSON Field | Data Type | Purpose |
|------------|-----------|---------|
| `pae` | N×N array | Predicted Aligned Error matrix |
| `ptm` | Float | Protein Template Modeling confidence |
| `iptm` | Float | Interface Predicted Template Modeling |
| `plddt` | Array | Per-residue confidence scores |

The function includes `np.nan_to_num()` preprocessing to handle missing values in the PAE matrix.

Sources: [lis_analysis_colabfold.py:40-62]()

### Metric Calculation Pipeline

#### PAE Transformation and LIS Computation

```mermaid
graph TB
    PAE_MATRIX["PAE Matrix (N×N)"] --> CUTOFF_CHECK["PAE < pae_cutoff?"]
    CUTOFF_CHECK -->|Yes| TRANSFORM["LIS = 1 - (PAE/cutoff)"]
    CUTOFF_CHECK -->|No| ZERO["LIS = 0"]
    
    TRANSFORM --> LIA_MAP["LIA Map (Binary: LIS > 0)"]
    ZERO --> LIA_MAP
    
    CONTACT_MAP["Contact Map (distance < 8Å)"] --> FILTER["Filter by Contact"]
    LIA_MAP --> FILTER
    TRANSFORM --> FILTER
    
    FILTER --> CLIA_MAP["cLIA Map (LIS > 0 AND Contact)"]
    
    LIA_MAP --> BLOCK_LIS["calculate_mean_lis() for LIS"]
    CLIA_MAP --> BLOCK_CLIS["calculate_mean_lis() for cLIS"]
    
    BLOCK_LIS --> CHAIN_LIS["Chain-pair LIS Values"]
    BLOCK_CLIS --> CHAIN_CLIS["Chain-pair cLIS Values"]
    
    CHAIN_LIS --> ILIS["iLIS = sqrt(LIS × cLIS)"]
    CHAIN_CLIS --> ILIS
```

The `transform_pae_matrix()` function converts PAE values using the formula: `LIS = 1 - (PAE/cutoff)` for values below the cutoff threshold.

Sources: [lis_analysis_colabfold.py:67-74](), [lis_analysis_colabfold.py:99-115]()

#### Contact Map Generation

The contact analysis uses CB (beta carbon) atoms as reference points, falling back to CA (alpha carbon) for glycine residues:

```python
# Coordinate selection logic (simplified)
for residue in chain:
    if residue.has_id('CB'):
        coords.append(residue['CB'].coord)
    elif residue.has_id('CA'):
        coords.append(residue['CA'].coord)
```

Distance calculations use `scipy.spatial.distance.pdist()` to generate the full distance matrix, which is then thresholded to create binary contact maps.

Sources: [lis_analysis_colabfold.py:79-94]()

## Output Data Structure

### Generated Metrics

The analysis generates comprehensive metrics for each chain pair:

| Metric | Type | Description | Calculation Method |
|--------|------|-------------|-------------------|
| `LIS` | Float | Local Interaction Score | Mean of transformed PAE values |
| `cLIS` | Float | Contact-filtered LIS | Mean LIS within contact distance |
| `iLIS` | Float | Integrated LIS | `sqrt(LIS × cLIS)` |
| `LIA` | Integer | Local Interaction Area | Count of LIS > 0 positions |
| `cLIA` | Integer | Contact LIA | Count of contact-filtered interactions |
| `LIR` | Integer | Local Interaction Residues | Unique residues in interactions |
| `cLIR` | Integer | Contact LIR | Unique residues in contact interactions |

### Chain Pair Symmetry Handling

The utility implements automatic symmetry averaging for chain pairs to avoid double-counting (i,j) and (j,i) interactions:

```mermaid
graph LR
    RAW_PAIRS["Raw Chain Pairs<br/>(1,2), (2,1), (1,3), (3,1)"] --> SORT["tuple(sorted())"]
    SORT --> GROUPED_PAIRS["Grouped Pairs<br/>(1,2), (1,3)"]
    
    GROUPED_PAIRS --> AGG_NUMERIC["Mean Aggregation<br/>LIS, cLIS, iLIS, etc."]
    GROUPED_PAIRS --> AGG_LISTS["Union Aggregation<br/>LIR_indices_A/B"]
    
    AGG_NUMERIC --> FINAL_DF["Final DataFrame"]
    AGG_LISTS --> FINAL_DF
```

The grouping operation uses pandas `groupby()` with custom aggregation functions for list columns that perform set unions of residue indices.

Sources: [lis_analysis_colabfold.py:242-259]()

### File Naming and Metadata Extraction

The script automatically extracts metadata from ColabFold filenames:

| Metadata Field | Extraction Pattern | Example |
|---------------|-------------------|---------|
| `file_name` | Before `_unrelaxed_` | `complex_1` |
| `rank` | After `_rank_` | `1, 2, 3...` |
| `model` | After `model_` | `1, 2, 3...` |

Output files follow the naming convention:
```
{file_name}_rank_00{rank}_model_{model}_lis_analysis.csv
```

Sources: [lis_analysis_colabfold.py:140-156](), [lis_analysis_colabfold.py:277-282]()

## Error Handling and Validation

### Structure-Data Consistency Checks

The utility includes validation to ensure PAE matrix dimensions match the parsed protein structure:

```python
if pae_matrix.shape[0] != total_res:
    print(f"[Warning] PAE shape {pae_matrix.shape} != total residues {total_res} for {pdb_file}")
```

### Missing Data Handling

- JSON parsing includes fallback values: `data.get('pae', [])`
- NaN values in PAE matrices are converted to zeros: `np.nan_to_num(pae)`
- Empty coordinate arrays result in zero-dimensional contact maps

Sources: [lis_analysis_colabfold.py:172-173](), [lis_analysis_colabfold.py:51-52](), [lis_analysis_colabfold.py:88-89]()

## Integration with Processing Pipelines

This command-line utility serves as the programmatic backend for the ColabFold processing pipeline documented in [AlphaFold2 ColabFold Pipeline](#2.1). The same core functions are utilized by the Jupyter notebooks for interactive analysis workflows.

The utility is specifically designed for ColabFold outputs and complements the other processing pipelines for AlphaFold2 original ([AlphaFold2 Original Pipeline](#2.2)) and AlphaFold3 ([AlphaFold3 Pipeline](#2.3)).

Sources: [lis_analysis_colabfold.py:1-313]()

---