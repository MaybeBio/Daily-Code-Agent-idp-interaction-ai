# Development and Legacy

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [old/alphafold3_lis_v0.11.ipynb](old/alphafold3_lis_v0.11.ipynb)
- [old/alphafold3_lis_v0.12.ipynb](old/alphafold3_lis_v0.12.ipynb)

</details>



This page provides an overview of the AFM-LIS system's development history, legacy components, and the evolution of its architecture. It covers the progression from early AlphaFold2 implementations to current AlphaFold3 support, highlighting deprecated components and development artifacts preserved in the codebase.

For detailed version-by-version changes and timeline information, see [Version History and Evolution](#6.1). For specific guidance on migrating from legacy components to current implementations, see [Legacy Components and Migration](#6.2).

## Development Evolution Overview

The AFM-LIS system has undergone significant evolution from its initial AlphaFold2-focused implementation to comprehensive support for AlphaFold3 and advanced contact analysis. The development progression reflects both algorithmic improvements and adaptation to new AlphaFold versions.

### System Architecture Evolution

```mermaid
graph TB
    subgraph "Legacy Components (old/)"
        AF3_v011["alphafold3_lis_v0.11.ipynb"]
        AF3_v012["alphafold3_lis_v0.12.ipynb"]
        LEGACY_THRESH["metrics_optimal_threshold.xlsx"]
        OTHER_LEGACY["Other deprecated notebooks<br/>and utilities"]
    end
    
    subgraph "Current Active System"
        subgraph "AlphaFold2 Processors"
            AF2_CF["alphafold_interaction_scores_github_20240209.ipynb"]
            AF2_OG["alphafold_interaction_scores_for_alphafold-multimer.ipynb"]
            CLI_UTIL["lis_analysis_colabfold.py"]
        end
        
        subgraph "AlphaFold3 Processors"
            AF3_MAIN["alphafold3_local_interaction_score.ipynb"]
            AF3_CONTACT["alphafold3_lis_contact_v0.15.ipynb"]
        end
        
        subgraph "Integration Pipeline"
            INTEGRATED["integrated_local_interaction_score_20250514.ipynb"]
            CURRENT_THRESH["thresholds_data_yfh_keep_iLIS.xlsx"]
        end
    end
    
    subgraph "Development Artifacts"
        README["README.md<br/>System Documentation"]
        CONFIG_FILES["Configuration Files<br/>Threshold Data"]
    end
    
    AF3_v011 -.->|"Evolved to"| AF3_MAIN
    AF3_v012 -.->|"Evolved to"| AF3_CONTACT
    LEGACY_THRESH -.->|"Replaced by"| CURRENT_THRESH
    
    OTHER_LEGACY -.->|"Consolidated into"| INTEGRATED
    
    README --- AF2_CF
    README --- AF3_MAIN
    CONFIG_FILES --- CURRENT_THRESH
```

**Sources:** [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2]()

### Development Timeline and Version Progression

The system development can be characterized by distinct phases focusing on different AlphaFold versions and analytical capabilities:

```mermaid
gitgraph
    commit id: "Initial AF2 Implementation"
    
    branch af2_development
    checkout af2_development
    commit id: "ColabFold Support"
    commit id: "CLI Utilities"
    commit id: "Original AF2 Support"
    
    checkout main
    merge af2_development
    commit id: "AF2 Production Ready"
    
    branch af3_experimental
    checkout af3_experimental
    commit id: "AF3 v0.11: Initial"
    commit id: "AF3 v0.12: Improvements"
    commit id: "AF3 v0.13-0.14: Contact Analysis"
    commit id: "AF3 v0.15: Current Contact"
    
    checkout main
    merge af3_experimental
    commit id: "AF3 Integration"
    
    branch integration_pipeline
    checkout integration_pipeline
    commit id: "Unified Processing"
    commit id: "Threshold Optimization"
    
    checkout main
    merge integration_pipeline
    commit id: "Current System (2025)"
```

**Sources:** [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2]()

## Legacy Component Architecture

The `old/` directory serves as a repository for development artifacts and deprecated components that provide insight into the system's evolution. These components are preserved for reference but are no longer actively maintained.

### Legacy File Structure and Purpose

| Component | Version | Purpose | Current Replacement |
|-----------|---------|---------|-------------------|
| `alphafold3_lis_v0.11.ipynb` | v0.11 | Early AF3 implementation | `alphafold3_local_interaction_score.ipynb` |
| `alphafold3_lis_v0.12.ipynb` | v0.12 | AF3 with improved scoring | `alphafold3_lis_contact_v0.15.ipynb` |
| `metrics_optimal_threshold.xlsx` | Legacy | Old threshold data | `thresholds_data_yfh_keep_iLIS.xlsx` |

### Component Relationship Mapping

```mermaid
graph LR
    subgraph "Legacy Implementation Pattern"
        LEGACY_INPUT["PDB + JSON Files"]
        LEGACY_v011["alphafold3_lis_v0.11.ipynb<br/>Basic LIS Calculation"]
        LEGACY_v012["alphafold3_lis_v0.12.ipynb<br/>Enhanced Scoring"]
        LEGACY_OUTPUT["Basic CSV Output"]
        
        LEGACY_INPUT --> LEGACY_v011
        LEGACY_INPUT --> LEGACY_v012
        LEGACY_v011 --> LEGACY_OUTPUT
        LEGACY_v012 --> LEGACY_OUTPUT
    end
    
    subgraph "Current Implementation Pattern"
        CURRENT_INPUT["PDB + JSON Files"]
        CURRENT_MAIN["alphafold3_local_interaction_score.ipynb<br/>Production LIS"]
        CURRENT_CONTACT["alphafold3_lis_contact_v0.15.ipynb<br/>Contact Analysis + cLIS"]
        CURRENT_INTEGRATED["integrated_local_interaction_score_20250514.ipynb<br/>Unified Pipeline"]
        CURRENT_OUTPUT["Comprehensive Reports<br/>CSV + Excel + Visualizations"]
        
        CURRENT_INPUT --> CURRENT_MAIN
        CURRENT_INPUT --> CURRENT_CONTACT
        CURRENT_MAIN --> CURRENT_INTEGRATED
        CURRENT_CONTACT --> CURRENT_INTEGRATED
        CURRENT_INTEGRATED --> CURRENT_OUTPUT
    end
    
    LEGACY_v011 -.->|"Evolved to"| CURRENT_MAIN
    LEGACY_v012 -.->|"Evolved to"| CURRENT_CONTACT
    LEGACY_OUTPUT -.->|"Enhanced to"| CURRENT_OUTPUT
```

**Sources:** [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2]()

## Development Methodology and Versioning

The AFM-LIS system follows a development pattern where experimental features are prototyped in versioned notebooks before being integrated into production components. This approach is evident in the AlphaFold3 development cycle.

### Version Numbering Convention

- **v0.1x**: Early experimental implementations (preserved in `old/`)
- **Production versions**: Dated releases (e.g., `20240209`, `20250514`)
- **Feature branches**: Named by functionality (e.g., `contact`, `integrated`)

### Development Artifact Categories

1. **Experimental Notebooks**: Version-controlled implementations for testing new algorithms
2. **Configuration Evolution**: Threshold files and parameter optimization data
3. **Integration Checkpoints**: Consolidated implementations combining multiple approaches
4. **Documentation Artifacts**: README files and inline documentation evolution

## Current Development Status

The system currently maintains active development across multiple fronts:

- **AlphaFold2 Support**: Mature, stable implementations for both ColabFold and original outputs
- **AlphaFold3 Integration**: Active development with contact analysis (cLIS/cLIA) capabilities
- **Unified Pipeline**: Integration efforts combining all processing approaches
- **Threshold Optimization**: Ongoing refinement of PPI prediction parameters

The legacy components serve as both historical reference and potential source material for understanding algorithmic evolution and design decisions that shaped the current system architecture.

**Sources:** [old/alphafold3_lis_v0.11.ipynb:1-2](), [old/alphafold3_lis_v0.12.ipynb:1-2]()

---