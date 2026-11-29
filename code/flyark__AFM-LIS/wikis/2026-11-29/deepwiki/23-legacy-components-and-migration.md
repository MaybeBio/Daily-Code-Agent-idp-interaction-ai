# Legacy Components and Migration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [old/alphafold3_local_interaction_score.ipynb](old/alphafold3_local_interaction_score.ipynb)
- [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb](old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb)
- [old/metrics_optimal_threshold.xlsx](old/metrics_optimal_threshold.xlsx)

</details>



This document provides comprehensive information about legacy components within the AFM-LIS system and guidance for migrating from older versions to current implementations. It covers deprecated notebooks, outdated threshold configurations, and version-specific functionality that has been superseded by newer components.

For information about current active processing pipelines, see [Processing Pipelines](#2). For details about the latest system components and their usage, see [Core Components](#3).

## Legacy System Overview

The AFM-LIS system has evolved significantly since its initial implementation, transitioning through multiple versions with substantial architectural changes. Legacy components primarily exist in the `old/` directory and represent earlier approaches to interaction score calculation and data processing.

### Legacy Component Categories

| Category | Description | Current Status |
|----------|-------------|----------------|
| **Early Notebooks** | Version 0.1 implementations | Deprecated |
| **Threshold Files** | Historical optimization data | Superseded |
| **AF3 Prototypes** | Initial AlphaFold3 implementations | Migrated to main system |
| **Processing Scripts** | Single-version processors | Replaced by unified pipelines |

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:1-310](), [old/metrics_optimal_threshold.xlsx:1-64]()

## Version Evolution and Migration Path

The following diagram shows the evolution timeline and migration paths between different system versions:

### System Evolution Timeline

```mermaid
timeline
    title AFM-LIS System Evolution Timeline
    
    section Early Development
        Version 0.1     : AlphaFold-Multimer Basic Processing
                       : Single notebook implementation
                       : Fixed thresholds (LIS: 0.203, LIA: 3432)
        
    section Multi-Version Support  
        Version 0.11-0.12 : AlphaFold3 Initial Support
                         : Contact analysis introduction
                         : Separate AF2/AF3 pipelines
        
        Version 0.14-0.15 : Enhanced Contact Analysis
                         : cLIS/cLIA methodology
                         : Multi-subunit complex support
                         
    section Current System
        Version 0.31    : Unified AlphaFold-Multimer Support
                       : Integrated processing pipeline
                       : Comprehensive threshold optimization
        
        Latest (2025)   : Cross-platform compatibility
                       : Batch processing capabilities
                       : Advanced visualization features
```

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:225-235]()

## Legacy Components Inventory

### Deprecated Notebooks

The following diagram maps legacy notebook components to their current equivalents:

```mermaid
graph TB
    subgraph "Legacy Components (old/)"
        V01["alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb"]
        AF3OLD["alphafold3_local_interaction_score.ipynb"]
        THRESHOLDS["metrics_optimal_threshold.xlsx"]
    end
    
    subgraph "Current Active Components"
        CF_MAIN["alphafold_interaction_scores_github_20240209.ipynb"]
        AF2_MAIN["alphafold_interaction_scores_for_alphafold-multimer"]
        AF3_CURRENT["alphafold3_local_interaction_score.ipynb"]
        AF3_CONTACT["alphafold3_lis_contact_v0.15.ipynb"]
        INTEGRATED["integrated_local_interaction_score_20250514.ipynb"]
        THRESH_CURRENT["thresholds_data_yfh_keep_iLIS.xlsx"]
    end
    
    subgraph "Migration Paths"
        V01 -.->|"Replaced by"| AF2_MAIN
        V01 -.->|"Enhanced in"| CF_MAIN
        AF3OLD -.->|"Evolved to"| AF3_CURRENT
        AF3OLD -.->|"Contact analysis"| AF3_CONTACT
        THRESHOLDS -.->|"Updated data"| THRESH_CURRENT
        AF2_MAIN -.->|"Integrated into"| INTEGRATED
        CF_MAIN -.->|"Integrated into"| INTEGRATED
    end
    
    classDef legacy fill:#f9f9f9,stroke:#999,stroke-dasharray: 5 5
    classDef current fill:#e1f5fe,stroke:#01579b
    classDef migration stroke:#ff6f00,stroke-width:2px
    
    class V01,AF3OLD,THRESHOLDS legacy
    class CF_MAIN,AF2_MAIN,AF3_CURRENT,AF3_CONTACT,INTEGRATED,THRESH_CURRENT current
```

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:1-310](), [old/alphafold3_local_interaction_score.ipynb:1-2]()

### Legacy Processing Functions

#### Version 0.1 Core Functions

The original implementation contained several key functions that have been refactored in current versions:

| Legacy Function | Location | Current Equivalent | Migration Notes |
|----------------|----------|-------------------|-----------------|
| `reverse_and_scale_matrix()` | [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:16-33]() | Enhanced in current notebooks | PAE scaling methodology unchanged |
| `process_alphafold_output()` | [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:36-222]() | Split across multiple specialized functions | Modularized for better maintainability |

#### Legacy Threshold Configuration

The original system used hardcoded threshold values that have since been optimized:

```python
# Legacy thresholds from v0.1
pae_cutoff = 12          # Unchanged in current system
lis_threshold = 0.203    # Now configurable via threshold files
lia_threshold = 3432.0   # Updated based on validation studies
```

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:105-106](), [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:250-251]()

### Legacy File Structure Analysis

```mermaid
graph TD
    subgraph "Legacy File Processing Pattern"
        INPUT1["pae_model_X_multimer_v3_pred_Y.json"]
        INPUT2["unrelaxed_model_X_multimer_v3_pred_Y.pdb"]
        INPUT3["result_model_X_multimer_v3_pred_Y.pkl"]
        
        PROC1["process_alphafold_output()"]
        
        OUTPUT1["DataFrame with LIS/LIA scores"]
        OUTPUT2["Excel file with multiple sheets"]
    end
    
    subgraph "Current Multi-Format Support"
        MODERN_INPUT1["ColabFold outputs"]
        MODERN_INPUT2["AlphaFold2 original"]
        MODERN_INPUT3["AlphaFold3 formats"]
        
        MODERN_PROC["Specialized processors per format"]
        
        MODERN_OUTPUT["Unified output format"]
    end
    
    INPUT1 --> PROC1
    INPUT2 --> PROC1
    INPUT3 --> PROC1
    PROC1 --> OUTPUT1
    PROC1 --> OUTPUT2
    
    MODERN_INPUT1 --> MODERN_PROC
    MODERN_INPUT2 --> MODERN_PROC
    MODERN_INPUT3 --> MODERN_PROC
    MODERN_PROC --> MODERN_OUTPUT
    
    classDef legacy fill:#f9f9f9,stroke:#999
    classDef modern fill:#e8f5e8,stroke:#2e7d32
    
    class INPUT1,INPUT2,INPUT3,PROC1,OUTPUT1,OUTPUT2 legacy
    class MODERN_INPUT1,MODERN_INPUT2,MODERN_INPUT3,MODERN_PROC,MODERN_OUTPUT modern
```

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:62-88]()

## Migration Guidelines

### From Version 0.1 to Current System

#### 1. Notebook Migration

| Migration Task | Legacy Approach | Current Approach |
|----------------|----------------|------------------|
| **Data Loading** | Single `process_alphafold_output()` function | Format-specific processors |
| **Threshold Management** | Hardcoded values | External configuration files |
| **Output Generation** | Single Excel file | Multiple output formats with visualization |
| **Error Handling** | Basic validation | Comprehensive input validation |

#### 2. Parameter Migration Map

```python
# Legacy parameters (v0.1)
pae_cutoff = 12.0          # → Unchanged
lis_threshold = 0.203      # → Use thresholds_data_yfh_keep_iLIS.xlsx
lia_threshold = 3432.0     # → Use thresholds_data_yfh_keep_iLIS.xlsx
Protein_1 = "A"           # → Now configurable per analysis
Protein_2 = "B"           # → Now configurable per analysis
```

#### 3. Function Signature Changes

The legacy `process_alphafold_output()` function has been replaced by specialized processors:

- **ColabFold data**: Use notebooks targeting ColabFold outputs
- **AlphaFold2 original**: Use dedicated AlphaFold-Multimer processors  
- **AlphaFold3 data**: Use AF3-specific notebooks with contact analysis

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:36-48](), [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:244-252]()

### Threshold File Migration

The legacy `metrics_optimal_threshold.xlsx` contained validation metrics that informed current threshold selections:

#### Legacy Metrics (Historical Reference)

| Metric | Legacy Threshold | Current Implementation |
|--------|-----------------|----------------------|
| Average LIS | 0.0734 | Dynamic optimization via `thresholds_data_yfh_keep_iLIS.xlsx` |
| Best LIS | 0.203 | Retained as reference value |
| Average LIA | 1610.4 | Updated through validation studies |
| Best LIA | 3432 | Retained as reference value |

**Sources:** [old/metrics_optimal_threshold.xlsx:1-64](), [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:225-232]()

## Deprecated Features and Replacements

### Removed Functionality

1. **Fixed Model/Recycle Iteration**: Legacy system assumed 5 models × 5 recycles
   - **Replacement**: Dynamic detection of available output files
   
2. **Single Chain Analysis**: Original focus on two-protein interactions
   - **Replacement**: Multi-subunit complex analysis with contact-based metrics

3. **Hardcoded File Patterns**: Expected specific naming conventions
   - **Replacement**: Flexible file pattern matching across different AlphaFold versions

### Compatibility Notes

#### Breaking Changes from v0.1

- Function signatures have changed significantly
- Output DataFrame structure has been enhanced with additional columns
- Threshold management moved from code to configuration files
- Error handling and input validation substantially improved

#### Backward Compatibility

Current notebooks maintain compatibility with v0.1 output formats where possible, but **direct code reuse from legacy notebooks is not recommended** due to:

- Updated dependencies and library versions
- Enhanced error handling requirements  
- Improved calculation methodologies
- Expanded output format support

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:50-60]()

## Migration Checklist

### Pre-Migration Assessment

- [ ] Identify which legacy components are currently in use
- [ ] Document custom modifications to legacy notebooks
- [ ] Backup existing results and configuration files
- [ ] Review current threshold requirements

### Migration Steps

1. **Replace Legacy Notebooks**
   - [ ] Migrate from `old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb` to current processors
   - [ ] Update file path references and input formats
   - [ ] Test with sample datasets

2. **Update Threshold Configuration**
   - [ ] Replace hardcoded thresholds with configuration files
   - [ ] Validate threshold values against current optimization data
   - [ ] Update analysis parameters as needed

3. **Verify Output Compatibility** 
   - [ ] Compare legacy vs current output formats
   - [ ] Update downstream analysis scripts if necessary
   - [ ] Validate calculation consistency

### Post-Migration Validation

- [ ] Run parallel analyses with legacy and current systems
- [ ] Compare LIS/LIA calculation results
- [ ] Verify threshold application consistency
- [ ] Document any differences in results or methodology

**Sources:** [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:219-222](), [old/alphafold_interaction_scores_for alphafold-multimer data_v0.1.ipynb:261-284]()