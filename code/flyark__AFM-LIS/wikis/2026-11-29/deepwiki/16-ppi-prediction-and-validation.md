# PPI Prediction and Validation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [old/metrics_optimal_threshold.xlsx](old/metrics_optimal_threshold.xlsx)
- [thresholds_data_yfh_keep_iLIS.xlsx](thresholds_data_yfh_keep_iLIS.xlsx)

</details>



## Purpose and Scope

This document covers the protein-protein interaction (PPI) prediction methodology used by the AFM-LIS system, including threshold-based decision criteria, validation metrics, and interpretation guidelines for binary interaction predictions. For detailed information about LIS/LIA calculation methods, see [LIS and LIA Calculation](#4.1). For contact-based analysis methods, see [Contact Analysis (cLIS/cLIA)](#4.2). For integrated scoring approaches, see [Integrated Scoring (iLIS)](#4.3).

## Prediction Decision Logic

The AFM-LIS system uses a dual-threshold approach to predict positive protein-protein interactions based on Local Interaction Score (LIS) and Local Interaction Area (LIA) metrics.

### Threshold-Based Classification

```mermaid
graph TD
    A["Input: LIS/LIA Scores"] --> B{"Calculate Best & Average Values"}
    B --> C["Best LIS"]
    B --> D["Best LIA"] 
    B --> E["Average LIS"]
    B --> F["Average LIA"]
    
    C --> G{"Best LIS ≥ 0.203?"}
    D --> H{"Best LIA ≥ 3432?"}
    G --> I{"AND"}
    H --> I
    I -->|Yes| J["Condition 1: PASS"]
    I -->|No| K["Condition 1: FAIL"]
    
    E --> L{"Average LIS ≥ 0.073?"}
    F --> M{"Average LIA ≥ 1610?"}
    L --> N{"AND"}
    M --> N
    N -->|Yes| O["Condition 2: PASS"]
    N -->|No| P["Condition 2: FAIL"]
    
    J --> Q{"Either Condition PASS?"}
    O --> Q
    K --> R["Both Conditions FAIL"]
    P --> R
    
    Q -->|Yes| S["Positive PPI Prediction"]
    R --> T["Negative PPI Prediction"]
```

**PPI Prediction Logic**: A positive PPI is predicted if **either** of the following conditions is met:
- **Best LIS** ≥ 0.203 **AND** **Best LIA** ≥ 3432, **OR**
- **Average LIS** ≥ 0.073 **AND** **Average LIA** ≥ 1610

Sources: [README.md:25-27]()

## Threshold Configuration and Implementation

The system implements threshold-based predictions across multiple processing notebooks, with configuration data stored in Excel files.

```mermaid
graph LR
    A["thresholds_data_yfh_keep_iLIS.xlsx"] --> B["Threshold Configuration"]
    C["old/metrics_optimal_threshold.xlsx"] --> B
    
    B --> D["alphafold_interaction_scores_github_20240209.ipynb"]
    B --> E["alphafold_interaction_scores_for_alphafold-multimer_data_v0.X.ipynb"]
    B --> F["alphafold3_local_interaction_score.ipynb"]
    B --> G["alphafold3_lis_contact_v0.15.ipynb"]
    
    D --> H["ColabFold PPI Predictions"]
    E --> I["AF2-Multimer PPI Predictions"]
    F --> J["AF3 PPI Predictions"]
    G --> K["AF3 Contact PPI Predictions"]
    
    H --> L["Binary Classification Output"]
    I --> L
    J --> L
    K --> L
```

### Threshold Values and Origins

| Metric Type | Threshold Value | Dataset Origin | Reference |
|-------------|----------------|----------------|-----------|
| Best LIS | ≥ 0.203 | Fly & Human proteins | Tang et al. (2023) |
| Best LIA | ≥ 3432 | Fly & Human proteins | Tang et al. (2023) |
| Average LIS | ≥ 0.073 | Fly & Human proteins | Braun et al. (2009) |
| Average LIA | ≥ 1610 | Fly & Human proteins | Braun et al. (2009) |

Sources: [README.md:23-29](), [thresholds_data_yfh_keep_iLIS.xlsx](), [old/metrics_optimal_threshold.xlsx]()

## Validation Framework

### Reference Datasets

The prediction thresholds were derived and validated using established protein interaction datasets:

```mermaid
graph TB
    A["Reference Dataset Sources"] --> B["Fly Dataset"]
    A --> C["Human Dataset"]
    
    B --> D["Tang et al. (2023)"]
    C --> E["Braun et al. (2009)"]
    
    D --> F["Threshold Optimization"]
    E --> F
    
    F --> G["Best Thresholds"]
    F --> H["Average Thresholds"]
    
    G --> I["LIS ≥ 0.203 & LIA ≥ 3432"]
    H --> J["LIS ≥ 0.073 & LIA ≥ 1610"]
    
    I --> K["Validated Prediction Criteria"]
    J --> K
```

### Performance Characteristics

The dual-threshold approach provides flexibility in prediction sensitivity:

- **Best Threshold Criteria**: Higher specificity for confident predictions
- **Average Threshold Criteria**: Higher sensitivity for marginal interactions
- **Either-OR Logic**: Balanced approach capturing both high-confidence and broader interaction space

Sources: [README.md:28-29]()

## Implementation Across Processing Pipelines

### AlphaFold Version Support

```mermaid
graph LR
    A["PPI Prediction Logic"] --> B["AF2 ColabFold Pipeline"]
    A --> C["AF2 Original Pipeline"] 
    A --> D["AF3 Pipeline"]
    A --> E["AF3 Contact Pipeline"]
    
    B --> F["alphafold_interaction_scores_github_20240209.ipynb"]
    C --> G["alphafold_interaction_scores_for_alphafold-multimer_data_v0.X.ipynb"]
    D --> H["alphafold3_local_interaction_score.ipynb"]
    E --> I["alphafold3_lis_contact_v0.15.ipynb"]
    
    F --> J["CSV/Excel Output"]
    G --> J
    H --> J
    I --> J
    
    J --> K["Binary PPI Predictions"]
```

### Multi-subunit Complex Considerations

For protein complexes with more than 2 subunits, the system recommends using contact-based analysis (cLIS) to identify specific interacting partners, while both LIS and cLIS work effectively for binary interactions.

Sources: [README.md:4]()

## Interpretation Guidelines

### Positive PPI Indicators

1. **High-confidence predictions**: Both threshold conditions met
2. **Structural flexibility considerations**: Decent LIS with low ipTM may still indicate positive PPI
3. **Complex-specific analysis**: Use cLIS for multi-subunit complexes

### Validation Recommendations

```mermaid
graph TD
    A["AFM-LIS PPI Prediction"] --> B{"Prediction Result"}
    B -->|Positive| C["Experimental Validation Recommended"]
    B -->|Negative| D["Consider Alternative Methods"]
    
    C --> E["Biochemical Assays"]
    C --> F["Cell-based Validation"]
    C --> G["Structural Validation"]
    
    E --> H["Confirm/Refute Prediction"]
    F --> H
    G --> H
    
    D --> I["Re-examine Thresholds"]
    D --> J["Alternative Prediction Methods"]
```

### Threshold Customization

The system acknowledges that threshold values may need adjustment for different PPI types or experimental contexts:

- **Dataset-specific optimization**: Thresholds derived from fly/human datasets may not be optimal for other organisms
- **Interaction type considerations**: Different PPI classes may require customized thresholds
- **Experimental validation essential**: Computational predictions should be confirmed experimentally

Sources: [README.md:29]()

## Output Formats and Metrics

### Prediction Output Structure

The system generates comprehensive reports containing:

- **Binary classification**: Positive/Negative PPI prediction
- **Supporting metrics**: LIS, LIA, ipTM, pTM values
- **Confidence indicators**: Best vs. average score comparisons
- **Visualization outputs**: PAE heatmaps, LIS visualizations

### File Formats

| Output Type | Format | Content |
|-------------|--------|---------|
| Tabular Results | CSV | Numeric scores and predictions |
| Comprehensive Reports | Excel | Multi-sheet analysis with metadata |
| Visualizations | PNG/SVG | Heatmaps and interaction maps |

Sources: [README.md:74-75]()

## Limitations and Considerations

### Known Limitations

1. **Organism specificity**: Thresholds optimized for fly/human datasets
2. **Structural accuracy independence**: Predictions can be valuable even with lower structural accuracy
3. **Complex size dependency**: Multi-subunit complexes require specialized analysis approaches

### Best Practices

- Always perform experimental validation of computational predictions
- Consider using contact-based analysis for multi-subunit complexes
- Evaluate threshold appropriateness for specific research contexts
- Document prediction criteria and validation approaches

Sources: [README.md:7](), [README.md:29](), [README.md:4]()

---