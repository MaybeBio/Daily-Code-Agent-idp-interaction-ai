# Core Concepts and Terminology

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



This document defines the fundamental concepts, terminology, and algorithmic foundations used throughout the AFM-LIS system. It establishes the mathematical and computational framework for protein-protein interaction analysis based on AlphaFold predictions.

For specific processing workflows and implementation details, see [Processing Pipelines](#2). For detailed calculation methodologies, see [Metrics and Analysis](#4).

## Fundamental Data Types

The AFM-LIS system operates on structured data extracted from AlphaFold predictions, processing both structural and confidence information to generate interaction predictions.

### Input Data Sources

| Data Type | Source | Content | Usage |
|-----------|--------|---------|-------|
| **PDB Files** | AlphaFold2/3, ColabFold | 3D protein structure coordinates | Distance calculations, contact analysis |
| **JSON Files** | AlphaFold2/3, ColabFold | PAE matrices, confidence scores | Primary scoring input |
| **PAE Matrix** | JSON `pae` field | N×N predicted aligned error values | Core interaction scoring |
| **Confidence Scores** | JSON `ptm`, `iptm`, `plddt` | Global and local confidence metrics | Quality assessment |

**Sources:** [README.md:1-99](), [lis_analysis_colabfold.py:40-62]()

### Core Algorithmic Framework

The system transforms raw AlphaFold outputs through a multi-stage pipeline to generate interpretable interaction scores:

```mermaid
flowchart TD
    subgraph input["Input Data Processing"]
        pae_raw["PAE Matrix (NxN)"]
        pdb_struct["PDB Structure"]
        json_conf["JSON Confidence Data"]
    end
    
    subgraph transform["PAE Transformation"]
        pae_cutoff["PAE Cutoff Filter<br/>(default: 12.0)"]
        lis_transform["transform_pae_matrix()<br/>LIS = 1 - (PAE/cutoff)"]
    end
    
    subgraph contact["Contact Analysis"]
        dist_calc["calculate_contact_map_from_structure()"]
        dist_cutoff["Distance Cutoff<br/>(default: 8.0Å)"]
        contact_map["Contact Map (binary)"]
    end
    
    subgraph scoring["Scoring Calculations"]
        lia_calc["LIA: Count(LIS > 0)"]
        lis_calc["LIS: Mean(non-zero values)"]
        clia_calc["cLIA: Count(LIS > 0 & Contact)"]
        clis_calc["cLIS: Mean(LIS & Contact)"]
        ilis_calc["iLIS: sqrt(LIS × cLIS)"]
    end
    
    pae_raw --> pae_cutoff
    pae_cutoff --> lis_transform
    pdb_struct --> dist_calc
    dist_calc --> dist_cutoff
    dist_cutoff --> contact_map
    
    lis_transform --> lia_calc
    lis_transform --> lis_calc
    lis_transform --> clia_calc
    lis_transform --> clis_calc
    contact_map --> clia_calc
    contact_map --> clis_calc
    
    lis_calc --> ilis_calc
    clis_calc --> ilis_calc
```

**Sources:** [README.md:11-12](), [lis_analysis_colabfold.py:67-74](), [lis_analysis_colabfold.py:79-94]()

## Primary Scoring Metrics

### Local Interaction Score (LIS)

LIS quantifies interaction confidence by inverting PAE values within the interaction interface. The transformation formula is:

```
LIS = 1 - (PAE / PAE_cutoff)  for PAE < PAE_cutoff
LIS = 0                       for PAE ≥ PAE_cutoff
```

Implementation: [lis_analysis_colabfold.py:67-74]()

### Local Interaction Area (LIA)

LIA measures the extent of interaction by counting positions where transformed PAE values exceed zero:

```
LIA = Count(LIS_transformed > 0)
```

Implementation: [lis_analysis_colabfold.py:200]()

### Contact-based Metrics (cLIS/cLIA)

Contact-based variants incorporate structural distance constraints to focus on physically meaningful interactions:

- **cLIS**: LIS values filtered by structural proximity (default: 8Å distance cutoff)
- **cLIA**: LIA values filtered by structural proximity

Implementation: [lis_analysis_colabfold.py:180-185]()

### Integrated Local Interaction Score (iLIS)

iLIS combines sequence-based (LIS) and structure-based (cLIS) scoring through geometric mean:

```
iLIS = √(LIS × cLIS)
```

Implementation: [lis_analysis_colabfold.py:213]()

**Sources:** [README.md:21-29](), [lis_analysis_colabfold.py:184-186]()

## Code Entity Mapping

The following diagram maps conceptual terms to their specific implementations in the codebase:

```mermaid
graph TB
    subgraph concepts["Conceptual Layer"]
        PAE_CONCEPT["PAE<br/>(Predicted Aligned Error)"]
        LIS_CONCEPT["LIS<br/>(Local Interaction Score)"]
        LIA_CONCEPT["LIA<br/>(Local Interaction Area)"]
        CLIS_CONCEPT["cLIS<br/>(Contact LIS)"]
        ILIS_CONCEPT["iLIS<br/>(Integrated LIS)"]
    end
    
    subgraph functions["Function Layer"]
        read_json["read_colabfold_json()"]
        transform_pae["transform_pae_matrix()"]
        calc_contact["calculate_contact_map_from_structure()"]
        calc_mean_lis["calculate_mean_lis()"]
        main_analysis["colabfold_lis_analysis_to_df()"]
    end
    
    subgraph variables["Variable Layer"]
        pae_matrix["pae_matrix"]
        transformed_pae["transformed_pae"]
        lia_map["lia_map"]
        contact_map["contact_map"]
        clia_map["clia_map"]
        mean_lis["mean_lis"]
        mean_clis["mean_clis"]
        iLIS_matrix["iLIS_matrix"]
    end
    
    subgraph outputs["Output Fields"]
        LIA_val["'LIA': LIA_val"]
        LIS_val["'LIS': LIS_val"]
        cLIA_val["'cLIA': cLIA_val"]
        cLIS_val["'cLIS': cLIS_val"]
        iLIS_val["'iLIS': iLIS_val"]
    end
    
    PAE_CONCEPT --> read_json
    PAE_CONCEPT --> pae_matrix
    
    LIS_CONCEPT --> transform_pae
    LIS_CONCEPT --> transformed_pae
    LIS_CONCEPT --> LIS_val
    
    LIA_CONCEPT --> lia_map
    LIA_CONCEPT --> LIA_val
    
    CLIS_CONCEPT --> calc_contact
    CLIS_CONCEPT --> clia_map
    CLIS_CONCEPT --> cLIS_val
    
    ILIS_CONCEPT --> iLIS_matrix
    ILIS_CONCEPT --> iLIS_val
    
    read_json --> transform_pae
    transform_pae --> calc_mean_lis
    calc_contact --> main_analysis
    calc_mean_lis --> main_analysis
```

**Sources:** [lis_analysis_colabfold.py:120-283]()

## Threshold-Based PPI Prediction

The system employs empirically-derived thresholds for binary classification of protein-protein interactions:

### Decision Logic

A **positive PPI** is predicted when **either** condition is satisfied:

| Metric Type | LIS Threshold | LIA Threshold | Logic |
|-------------|---------------|---------------|-------|
| **Best** values | ≥ 0.203 | ≥ 3432 | AND |
| **Average** values | ≥ 0.073 | ≥ 1610 | AND |

### Confidence Scoring

Additional confidence metrics complement the primary LIS/LIA scores:

```
Confidence = 0.8 × ipTM + 0.2 × pTM
```

Implementation: [lis_analysis_colabfold.py:169]()

**Sources:** [README.md:21-29](), [lis_analysis_colabfold.py:169]()

## Chain-Level Analysis Framework

The system processes multi-chain protein complexes by analyzing all pairwise chain interactions:

### Chain Identification

Chain structures are parsed from PDB files to determine subunit boundaries:

```mermaid
graph LR
    subgraph parsing["PDB Parsing"]
        pdb_input["PDB File"]
        get_structure["get_structure()"]
        parse_chains["parse_pdb_chains_from_structure()"]
    end
    
    subgraph chain_data["Chain Data"]
        chain_order["chain_order: ['A', 'B', 'C']"]
        chain_lengths["chain_lengths: [150, 200, 175]"]
        cum_lengths["cum_lengths: [150, 350, 525]"]
    end
    
    subgraph matrix_ops["Matrix Operations"]
        starts["starts: [0, 150, 350]"]
        submatrix["sub_lia = lia_map[si:ei, sj:ej]"]
        metrics["LIA_val, LIS_val, cLIA_val, cLIS_val"]
    end
    
    pdb_input --> get_structure
    get_structure --> parse_chains
    parse_chains --> chain_order
    parse_chains --> chain_lengths
    chain_lengths --> cum_lengths
    cum_lengths --> starts
    starts --> submatrix
    submatrix --> metrics
```

**Sources:** [lis_analysis_colabfold.py:13-35](), [lis_analysis_colabfold.py:188-214]()

## Specialized Terminology

### LIR (Local Interaction Residues)

Count of unique residue indices participating in interactions:

```
LIR = len(unique_row_indices) + len(unique_col_indices)
```

Implementation: [lis_analysis_colabfold.py:201-203]()

### Symmetry Handling

The system handles symmetric chain pairs `(i,j)` and `(j,i)` by:
1. Creating `chain_pair` tuples with sorted indices
2. Averaging metrics across symmetric pairs
3. Combining residue index lists via union operations

Implementation: [lis_analysis_colabfold.py:242-259]()

### File Naming Conventions

The system expects specific naming patterns for automated processing:

- **ColabFold**: `proteinA___proteinB_unrelaxed_rank_001_model_1.pdb`
- **Rank extraction**: `_rank_(\d+)_`
- **Model extraction**: `model_(\d+)_`

Implementation: [lis_analysis_colabfold.py:140-156]()

**Sources:** [README.md:81](), [lis_analysis_colabfold.py:140-156]()

---