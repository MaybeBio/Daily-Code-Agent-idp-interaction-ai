# Multi-subunit Complex Analysis

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb)

</details>



## Purpose and Scope

This document covers advanced workflows for analyzing protein complexes containing multiple subunits (more than 2 proteins) using the AFM-LIS system. Multi-subunit complex analysis requires specialized approaches compared to binary interactions, particularly the use of contact-based metrics (cLIS/cLIA) to accurately identify interacting partners within larger protein assemblies.

For basic two-protein interaction analysis, see [Basic Binary Interaction Analysis](#5.1). For automated processing of large datasets, see [Batch Processing and Automation](#5.3).

## Multi-subunit Analysis Overview

Multi-subunit protein complexes present unique challenges for interaction prediction due to the complexity of distinguishing true interacting interfaces from spatial proximity artifacts. The AFM-LIS system addresses this through contact-based analysis that restricts calculations to residues within specific distance thresholds.

```mermaid
graph TD
    subgraph "Input Complex"
        A["Multi-subunit PDB"] --> B["PAE Matrix Extraction"]
        A --> C["Structure Parsing"]
    end
    
    subgraph "Contact Detection"
        B --> D["Distance Matrix Calculation"]
        C --> D
        D --> E["Contact Interface Identification"]
        E --> F["Distance Threshold Filtering<br/>(default: 8Å)"]
    end
    
    subgraph "Interaction Scoring"
        F --> G["cLIA Calculation<br/>(Contact Local Interaction Area)"]
        F --> H["cLIS Calculation<br/>(Contact Local Interaction Score)"]
        B --> I["PAE Threshold Filtering<br/>(default: 12)"]
        I --> G
        I --> H
    end
    
    subgraph "Integration"
        G --> J["iLIS Calculation<br/>sqrt(LIS × cLIS)"]
        H --> J
        J --> K["Pairwise Interaction Matrix"]
    end
    
    K --> L["Interaction Predictions<br/>Per Subunit Pair"]
```

**Multi-subunit Complex Analysis Workflow**

Sources: [README.md:4](), [README.md:19]()

## Contact-based Analysis (cLIS/cLIA)

The contact-based approach is essential for multi-subunit complexes because it distinguishes genuine interaction interfaces from artifacts arising from protein proximity within the same complex. The system implements two distance-restricted metrics:

### Contact Local Interaction Area (cLIA)
- Counts residue pairs within the distance threshold that also meet the PAE cutoff
- Provides a measure of interface size restricted to actual contacts
- More stringent than standard LIA for crowded protein environments

### Contact Local Interaction Score (cLIS) 
- Calculates mean inverted PAE values for contacting residues only
- Eliminates scoring bias from non-contacting but proximal residues
- Critical for accurate partner identification in multi-subunit assemblies

```mermaid
graph LR
    subgraph "Standard Metrics"
        A["LIA<br/>(All PAE < 12)"] 
        B["LIS<br/>(Mean PAE^-1)"]
    end
    
    subgraph "Contact Metrics"
        C["cLIA<br/>(PAE < 12 AND dist < 8Å)"]
        D["cLIS<br/>(Mean PAE^-1 for contacts)"]
    end
    
    subgraph "Integration"
        B --> E["iLIS = sqrt(LIS × cLIS)"]
        D --> E
    end
    
    subgraph "Applications"
        A --> F["Binary Interactions"]
        B --> F
        C --> G["Multi-subunit Complexes"]
        D --> G
        E --> G
    end
    
    F --> H["Either approach suitable"]
    G --> I["cLIS/cLIA recommended"]
```

**Standard vs Contact-based Metrics for Different Complex Types**

Sources: [README.md:4](), [README.md:19]()

## AlphaFold3 Multi-subunit Workflow

The primary tool for multi-subunit analysis is the AlphaFold3-specific notebook that implements contact analysis capabilities. The workflow supports both local execution and Google Colab environments.

### Local Analysis Workflow

The recommended approach uses `alphafold3_lis_contact_v0.15.ipynb` for comprehensive multi-subunit analysis:

```mermaid
graph TD
    subgraph "Preparation"
        A["AlphaFold3 Output<br/>(PDB + JSON)"] --> B["alphafold3_lis_contact_v0.15.ipynb"]
        C["Parameter Configuration<br/>PAE cutoff: 12<br/>Distance cutoff: 8Å"] --> B
    end
    
    subgraph "Processing Steps"
        B --> D["load_af3_data()"]
        D --> E["calculate_contact_matrix()"]
        E --> F["compute_lis_contact()"]
        F --> G["generate_interaction_heatmaps()"]
        G --> H["calculate_integrated_lis()"]
    end
    
    subgraph "Analysis Products"
        H --> I["PAE Heatmap"]
        H --> J["LIA/LIS Maps"] 
        H --> K["Contact LIA/cLIS Maps"]
        H --> L["ipTM Heatmap"]
        H --> M["CSV Results Export"]
    end
    
    subgraph "Interpretation"
        M --> N["Pairwise Interaction Scores"]
        N --> O["Partner Identification"]
        O --> P["Complex Assembly Mapping"]
    end
```

**Local Multi-subunit Analysis Pipeline Using alphafold3_lis_contact_v0.15.ipynb**

Sources: [README.md:56](), [README.md:19]()

### Google Colab Workflow

For users preferring cloud execution, `alphafold3_local_interaction_score.ipynb` provides Colab-compatible multi-subunit analysis:

```mermaid
graph TD
    subgraph "Colab Environment"
        A["Google Colab Session"] --> B["alphafold3_local_interaction_score.ipynb"]
        C["AF3 Files Upload"] --> B
    end
    
    subgraph "Cloud Processing"
        B --> D["Data Loading & Parsing"]
        D --> E["Contact Analysis"]
        E --> F["Visualization Generation"]
        F --> G["Results Export"]
    end
    
    subgraph "Output Management"
        G --> H["Download CSV Results"]
        G --> I["Save Visualization PNG"]
        G --> J["Export Configuration"]
    end
```

**Google Colab Multi-subunit Analysis Workflow**

Sources: [README.md:19](), [README.md:56]()

## Parameter Configuration for Multi-subunit Analysis

Multi-subunit complexes require careful parameter tuning to balance sensitivity and specificity. The system provides adjustable thresholds for both PAE and structural distance cutoffs.

| Parameter | Default Value | Purpose | Multi-subunit Considerations |
|-----------|---------------|---------|------------------------------|
| PAE Cutoff | 12 | Filter low-confidence predictions | May need lowering (8-10) for weak interfaces |
| Distance Cutoff | 8Å | Define contact interfaces | Critical for eliminating proximity artifacts |
| Confidence Threshold | 0.8×ipTM + 0.2×pTM | Overall structure quality | Should be higher for multi-subunit (>0.7) |

### Advanced Parameter Optimization

```mermaid
graph LR
    subgraph "Complex Characteristics"
        A["High Confidence<br/>Tight Interfaces"] --> B["PAE: 8-10<br/>Distance: 6-7Å"]
        C["Flexible Complexes<br/>Dynamic Interfaces"] --> D["PAE: 12-15<br/>Distance: 8-10Å"]
        E["Large Assemblies<br/>Weak Interactions"] --> F["PAE: 10-12<br/>Distance: 8-12Å"]
    end
    
    subgraph "Validation Strategy"
        B --> G["Strict Filtering<br/>High Precision"]
        D --> H["Balanced Approach<br/>Standard Settings"]  
        F --> I["Sensitive Detection<br/>Lower Stringency"]
    end
```

**Parameter Selection Strategy Based on Complex Characteristics**

Sources: [README.md:19]()

## Interpreting Multi-subunit Results

Multi-subunit analysis generates pairwise interaction matrices that require systematic interpretation to identify true interaction partners and assembly architecture.

### Result Structure Analysis

The output includes comprehensive scoring for all possible subunit pairs:

```mermaid
graph TD
    subgraph "Result Components"
        A["Pairwise Score Matrix"] --> B["cLIS Values"]
        A --> C["cLIA Values"] 
        A --> D["iLIS Values"]
        A --> E["Contact Counts"]
    end
    
    subgraph "Interpretation Logic"
        B --> F["Interface Quality Assessment"]
        C --> G["Interface Size Evaluation"]
        D --> H["Integrated Confidence Score"]
        E --> I["Contact Validation"]
    end
    
    subgraph "Decision Framework"
        F --> J{"cLIS > threshold?"}
        G --> K{"cLIA > threshold?"}
        H --> L{"iLIS > threshold?"}
        
        J --> M["Positive Interaction"]
        K --> M
        L --> M
        
        J --> N["Negative Interaction"]
        K --> N
        L --> N
    end
```

**Multi-subunit Result Interpretation Decision Tree**

Sources: [README.md:25-27]()

### Complex Assembly Reconstruction

Multi-subunit results enable reconstruction of the overall complex architecture by analyzing the interaction network:

| Analysis Type | Method | Application |
|---------------|--------|-------------|
| Hub Identification | Identify subunits with multiple high-scoring partners | Central scaffold proteins |
| Chain Assembly | Order subunits by interaction strength | Linear complex organization |
| Cluster Detection | Group strongly interacting subunit sets | Modular complex architecture |
| Interface Ranking | Sort interactions by combined scores | Prioritize experimental validation |

## Advanced Multi-subunit Techniques

### Hierarchical Interaction Analysis

For very large complexes (>5 subunits), hierarchical analysis can reveal multi-level organization:

```mermaid
graph TD
    subgraph "Level 1: Primary Interactions"
        A["Subunit A"] --> B["Subunit B"]
        A --> C["Subunit C"]
        D["Subunit D"] --> E["Subunit E"]
    end
    
    subgraph "Level 2: Secondary Contacts" 
        B --> F["Weak Interface"]
        C --> F
        F --> D
    end
    
    subgraph "Level 3: Tertiary Organization"
        G["Module 1<br/>(A-B-C)"] --> H["Assembly Interface"]
        I["Module 2<br/>(D-E)"] --> H
    end
    
    A -.-> G
    B -.-> G  
    C -.-> G
    D -.-> I
    E -.-> I
```

**Hierarchical Analysis of Large Multi-subunit Complexes**

### Comparative Multi-subunit Analysis

When analyzing related complexes or assembly variants, comparative analysis reveals assembly differences:

```mermaid
graph LR
    subgraph "Complex Variant 1"
        A1["Subunit A"] --> B1["Subunit B"]
        A1 --> C1["Subunit C"]
        B1 --> D1["Subunit D"]
    end
    
    subgraph "Complex Variant 2"
        A2["Subunit A"] --> B2["Subunit B"] 
        A2 --> C2["Subunit C"]
        C2 --> E2["Subunit E"]
    end
    
    subgraph "Comparison Analysis"
        F["Shared Interfaces<br/>(A-B, A-C)"] 
        G["Variable Interfaces<br/>(B-D vs C-E)"]
        H["Assembly Differences<br/>(Linear vs Branched)"]
    end
    
    A1 -.-> F
    A2 -.-> F
    B1 -.-> G
    E2 -.-> G
    D1 -.-> H
    E2 -.-> H
```

**Comparative Multi-subunit Complex Analysis**

Sources: [README.md:15-17]()

---