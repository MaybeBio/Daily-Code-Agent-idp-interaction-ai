# Version History and Evolution

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [old/alphafold3_lis_contact_v0.14.ipynb](old/alphafold3_lis_contact_v0.14.ipynb)
- [old/alphafold3_lis_contact_v0.15.ipynb](old/alphafold3_lis_contact_v0.15.ipynb)
- [old/alphafold3_lis_v0.11.ipynb](old/alphafold3_lis_v0.11.ipynb)
- [old/alphafold3_lis_v0.12.ipynb](old/alphafold3_lis_v0.12.ipynb)

</details>



## Purpose and Scope

This document tracks the evolutionary development of the AFM-LIS (AlphaFold-Multimer Local Interaction Score) system through its various versions, major architectural changes, and platform adaptations. It provides a chronological view of how the system has adapted to support different AlphaFold versions (AF2 ColabFold, AF2 Original, AF3) and evolved its core analysis capabilities.

For information about current active components and their usage, see [Core Components](#3). For legacy component migration guidance, see [Legacy Components and Migration](#6.2).

## System Evolution Timeline

The AFM-LIS system has evolved through several major phases, each responding to new AlphaFold releases and methodological improvements:

### Development Timeline

```mermaid
timeline
    title "AFM-LIS System Evolution"
    
    section Early Development
        Initial AF2 Support : Basic LIS/LIA calculation
                            : ColabFold integration
        
    section v0.11-v0.12 Era
        2024-Q1 : alphafold3_lis_v0.11.ipynb
                : alphafold3_lis_v0.12.ipynb
                : Initial AF3 compatibility
        
    section Contact Analysis
        2024-Q2 : alphafold3_lis_contact_v0.14.ipynb
                : alphafold3_lis_contact_v0.15.ipynb
                : cLIS/cLIA methodology
        
    section Production Release
        2024-02-09 : alphafold_interaction_scores_github_20240209.ipynb
                   : Stable AF2 ColabFold pipeline
        
    section Integration Era
        2025-05-14 : integrated_local_interaction_score_20250514.ipynb
                   : Unified processing pipeline
```

Sources: [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2](), [old/alphafold3_lis_contact_v0.14.ipynb:1-2](), [old/alphafold3_lis_contact_v0.15.ipynb:1-2]()

## Version Progression and Key Changes

### AlphaFold3 Analysis Evolution

The AlphaFold3 support evolved through several distinct versions, each adding significant capabilities:

| Version | File | Key Features | Status |
|---------|------|-------------|---------|
| v0.11 | `old/alphafold3_lis_v0.11.ipynb` | Initial AF3 support, basic LIS calculation | Legacy |
| v0.12 | `old/alphafold3_lis_v0.12.ipynb` | Enhanced processing, improved error handling | Legacy |
| v0.14 | `old/alphafold3_lis_contact_v0.14.ipynb` | Contact analysis introduction (cLIS/cLIA) | Legacy |
| v0.15 | `old/alphafold3_lis_contact_v0.15.ipynb` | Refined contact methodology | Legacy |
| Current | `alphafold3_lis_contact_v0.15.ipynb` | Active contact analysis implementation | Active |

Sources: [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2](), [old/alphafold3_lis_contact_v0.14.ipynb:1-2](), [old/alphafold3_lis_contact_v0.15.ipynb:1-2]()

### Platform and Processing Evolution

```mermaid
graph TD
    subgraph "Legacy Versions (old/)"
        V011["alphafold3_lis_v0.11.ipynb"]
        V012["alphafold3_lis_v0.12.ipynb"]
        V014["alphafold3_lis_contact_v0.14.ipynb"]
        V015_OLD["alphafold3_lis_contact_v0.15.ipynb"]
    end
    
    subgraph "Current Active System"
        AF2_CF["alphafold_interaction_scores_github_20240209.ipynb"]
        AF2_OG["alphafold_interaction_scores_for_alphafold-multimer"]
        AF3_MAIN["alphafold3_local_interaction_score.ipynb"]
        AF3_CONTACT["alphafold3_lis_contact_v0.15.ipynb"]
        PY_UTIL["lis_analysis_colabfold.py"]
        INTEGRATED["integrated_local_interaction_score_20250514.ipynb"]
    end
    
    V011 --> V012
    V012 --> V014
    V014 --> V015_OLD
    V015_OLD --> AF3_CONTACT
    
    V011 -.-> AF3_MAIN
    V012 -.-> AF3_MAIN
    
    AF2_CF --> PY_UTIL
    AF2_CF --> INTEGRATED
    AF2_OG --> INTEGRATED
    AF3_CONTACT --> INTEGRATED
```

Sources: [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2](), [old/alphafold3_lis_contact_v0.14.ipynb:1-2](), [old/alphafold3_lis_contact_v0.15.ipynb:1-2]()

## Major Architectural Milestones

### Milestone 1: Multi-Platform Support
The system evolved from supporting only AlphaFold2 ColabFold to supporting multiple AlphaFold variants:
- `alphafold_interaction_scores_github_20240209.ipynb` - AF2 ColabFold processing
- `alphafold_interaction_scores_for_alphafold-multimer` - AF2 Original support
- `alphafold3_local_interaction_score.ipynb` - AF3 main processing

### Milestone 2: Contact Analysis Introduction
The introduction of contact-based analysis marked a significant methodological advancement:
- Evolution from basic LIS/LIA to cLIS/cLIA methodology
- Distance-based filtering for multi-subunit complexes
- Enhanced accuracy for complex protein interactions

### Milestone 3: CLI and Automation Support
Development of programmatic access through:
- `lis_analysis_colabfold.py` - Command-line processing utility
- Batch processing capabilities
- Integration with automated workflows

### Milestone 4: Unified Integration Pipeline
The `integrated_local_interaction_score_20250514.ipynb` represents the culmination of system evolution:
- Unified processing for all AlphaFold versions
- Parallel processing capabilities
- Comprehensive analysis pipeline

## Current System Architecture vs Legacy

### Active Components Mapping

```mermaid
graph TB
    subgraph "Input Processing"
        AF2_CF_INPUT["AF2 ColabFold Files"]
        AF2_OG_INPUT["AF2 Original Files"] 
        AF3_INPUT["AF3 Files"]
    end
    
    subgraph "Active Processors"
        CF_PROC["alphafold_interaction_scores_github_20240209.ipynb"]
        OG_PROC["alphafold_interaction_scores_for_alphafold-multimer"]
        AF3_PROC["alphafold3_local_interaction_score.ipynb"]
        AF3_CONTACT_PROC["alphafold3_lis_contact_v0.15.ipynb"]
        CLI_PROC["lis_analysis_colabfold.py"]
        UNIFIED_PROC["integrated_local_interaction_score_20250514.ipynb"]
    end
    
    subgraph "Legacy Archive (old/)"
        LEGACY_V011["alphafold3_lis_v0.11.ipynb"]
        LEGACY_V012["alphafold3_lis_v0.12.ipynb"] 
        LEGACY_V014["alphafold3_lis_contact_v0.14.ipynb"]
        LEGACY_V015["alphafold3_lis_contact_v0.15.ipynb"]
    end
    
    AF2_CF_INPUT --> CF_PROC
    AF2_CF_INPUT --> CLI_PROC
    AF2_OG_INPUT --> OG_PROC
    AF3_INPUT --> AF3_PROC
    AF3_INPUT --> AF3_CONTACT_PROC
    
    CF_PROC --> UNIFIED_PROC
    OG_PROC --> UNIFIED_PROC
    AF3_CONTACT_PROC --> UNIFIED_PROC
    
    LEGACY_V011 -.-> AF3_PROC
    LEGACY_V012 -.-> AF3_PROC
    LEGACY_V014 -.-> AF3_CONTACT_PROC
    LEGACY_V015 -.-> AF3_CONTACT_PROC
    
    classDef active fill:#e8f5e8,stroke:#2e7d2e
    classDef legacy fill:#f5f5f5,stroke:#888888,stroke-dasharray:5 5
    
    class CF_PROC,OG_PROC,AF3_PROC,AF3_CONTACT_PROC,CLI_PROC,UNIFIED_PROC active
    class LEGACY_V011,LEGACY_V012,LEGACY_V014,LEGACY_V015 legacy
```

Sources: [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2](), [old/alphafold3_lis_contact_v0.14.ipynb:1-2](), [old/alphafold3_lis_contact_v0.15.ipynb:1-2]()

## Version Compatibility Matrix

| Feature | v0.11 | v0.12 | v0.14 | v0.15 | Current |
|---------|-------|-------|-------|-------|---------|
| Basic LIS/LIA | ✓ | ✓ | ✓ | ✓ | ✓ |
| AF3 Support | ✓ | ✓ | ✓ | ✓ | ✓ |
| Contact Analysis (cLIS) | ✗ | ✗ | ✓ | ✓ | ✓ |
| Multi-subunit Complex | ✗ | ✗ | ✓ | ✓ | ✓ |
| Distance Filtering | ✗ | ✗ | ✓ | ✓ | ✓ |
| Integrated Pipeline | ✗ | ✗ | ✗ | ✗ | ✓ |
| CLI Support | ✗ | ✗ | ✗ | ✗ | ✓ |

## Migration Path from Legacy Versions

Users working with legacy versions should migrate according to this priority:

1. **From v0.11/v0.12**: Migrate to `alphafold3_local_interaction_score.ipynb` for basic AF3 analysis
2. **From v0.14/v0.15**: Migrate to current `alphafold3_lis_contact_v0.15.ipynb` for contact analysis
3. **For comprehensive analysis**: Use `integrated_local_interaction_score_20250514.ipynb`

### Key Changes Requiring Attention

- **Configuration parameters**: Threshold values may differ between versions
- **Output format**: CSV structure has evolved across versions
- **Dependencies**: Newer versions may require updated Python packages
- **Processing time**: Current versions include optimizations not present in legacy code

Sources: [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2](), [old/alphafold3_lis_contact_v0.14.ipynb:1-2](), [old/alphafold3_lis_contact_v0.15.ipynb:1-2]()

---