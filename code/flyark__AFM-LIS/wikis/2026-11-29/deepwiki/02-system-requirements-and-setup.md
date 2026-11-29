# System Requirements and Setup

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)

</details>



This document covers the technical requirements, dependencies, and installation procedures for the AFM-LIS (AlphaFold-Multimer Local Interaction Score) system. It provides step-by-step instructions for setting up the environment and configuring the system for protein-protein interaction analysis.

For detailed usage workflows and examples, see [Usage Examples and Workflows](#5). For information about the core processing pipelines, see [Processing Pipelines](#2).

## System Requirements

The AFM-LIS system requires specific Python versions and computational resources depending on the analysis type and scale of operations.

### Software Requirements

| Component | Minimum Version | Tested Version | Required For |
|-----------|----------------|----------------|---------------|
| Python | 3.6+ | 3.6.7 | All operations |
| NumPy | 1.19+ | 1.19.4 | Matrix operations, PAE processing |
| Pandas | 1.1+ | 1.1.4 | Data frame operations, results export |
| Biopython | 1.78+ | 1.78 | PDB file parsing, structure analysis |
| openpyxl | 3.0+ | 3.0.5 | Excel output generation |
| Jupyter Notebook | Latest | - | Interactive analysis |

### Platform Requirements

```mermaid
graph TB
    subgraph "Execution Environments"
        LOCAL["Local Machine<br/>- Jupyter Notebooks<br/>- Python Scripts<br/>- Full feature access"]
        COLAB["Google Colab<br/>- Cloud execution<br/>- Limited local files<br/>- AF3 notebooks"]
        CLI["Command Line<br/>- Batch processing<br/>- lis_analysis_colabfold.py<br/>- Automated workflows"]
    end
    
    subgraph "System Resources"
        CPU["CPU Requirements<br/>- Multiprocessing support<br/>- Fork capability<br/>- 2+ cores recommended"]
        MEMORY["Memory Requirements<br/>- 4GB+ RAM minimum<br/>- 8GB+ for large datasets<br/>- Scales with complex size"]
        STORAGE["Storage Requirements<br/>- Input: PDB + JSON files<br/>- Output: CSV + Excel results<br/>- Temporary processing space"]
    end
    
    LOCAL --> CPU
    LOCAL --> MEMORY
    LOCAL --> STORAGE
    
    COLAB --> MEMORY
    CLI --> CPU
    CLI --> STORAGE
```

**Sources:** [README.md:44-52]()

### Hardware Specifications

- **CPU**: Multi-core processor with fork support for parallel processing
- **Memory**: Minimum 4GB RAM, 8GB+ recommended for large protein complexes
- **Storage**: Variable based on dataset size, typically 1-10GB per analysis batch
- **Network**: Required for Google Colab execution and dependency downloads

## Installation Procedures

The installation process varies depending on the intended execution environment and AlphaFold version being processed.

### Environment Setup Flow

```mermaid
flowchart TD
    START["Start Installation"] --> CHOOSE_ENV{"Choose Environment"}
    
    CHOOSE_ENV -->|Local| LOCAL_SETUP["Local Environment Setup"]
    CHOOSE_ENV -->|Cloud| COLAB_SETUP["Google Colab Setup"]
    
    LOCAL_SETUP --> INSTALL_DEPS["Install Python Dependencies<br/>pip install numpy pandas biopython openpyxl"]
    INSTALL_DEPS --> DOWNLOAD_NB["Download Jupyter Notebooks"]
    DOWNLOAD_NB --> CONFIG_PATHS["Configure Input/Output Paths"]
    
    COLAB_SETUP --> COLAB_DEPS["Install Dependencies in Colab<br/>!pip install commands"]
    COLAB_DEPS --> UPLOAD_FILES["Upload Input Files"]
    
    CONFIG_PATHS --> VERIFY["Verify Installation"]
    UPLOAD_FILES --> VERIFY
    
    VERIFY --> SUCCESS["Ready for Analysis"]
```

**Sources:** [README.md:54-68]()

### Local Installation Steps

1. **Clone or Download Repository**
   ```bash
   git clone https://github.com/flyark/AFM-LIS.git
   cd AFM-LIS
   ```

2. **Install Python Dependencies**
   ```bash
   pip install numpy==1.19.4 pandas==1.1.4 biopython==1.78 openpyxl==3.0.5 jupyter
   ```

3. **Verify Multiprocessing Support**
   ```python
   import multiprocessing
   print(f"CPU count: {multiprocessing.cpu_count()}")
   print(f"Fork available: {hasattr(multiprocessing, 'set_start_method')}")
   ```

### Component-Specific Setup

Different AlphaFold versions require specific notebook configurations:

```mermaid
graph LR
    subgraph "AlphaFold2 ColabFold"
        AF2_CF["alphafold_interaction_scores<br/>_github_20240209.ipynb"]
        PY_UTIL["lis_analysis_colabfold.py<br/>CLI utility"]
    end
    
    subgraph "AlphaFold2 Original"
        AF2_OG["alphafold_interaction_scores<br/>_for_alphafold-multimer<br/>data_v0.X.ipynb"]
    end
    
    subgraph "AlphaFold3"
        AF3_LOCAL["alphafold3_lis_contact<br/>_v0.15.ipynb<br/>Local execution"]
        AF3_COLAB["alphafold3_local_interaction<br/>_score.ipynb<br/>Colab execution"]
    end
    
    subgraph "Setup Requirements"
        PATH_CONFIG["Path Configuration<br/>base_path, saving_base_path"]
        THRESHOLD_CONFIG["Threshold Configuration<br/>PAE cutoff: 12<br/>Distance cutoff: 8"]
        FILE_FORMAT["File Format Requirements<br/>protein1___protein2.pdb<br/>protein1___protein2.json"]
    end
    
    AF2_CF --> PATH_CONFIG
    AF2_OG --> PATH_CONFIG
    AF3_LOCAL --> PATH_CONFIG
    AF3_COLAB --> THRESHOLD_CONFIG
    
    PATH_CONFIG --> FILE_FORMAT
    THRESHOLD_CONFIG --> FILE_FORMAT
```

**Sources:** [README.md:56-61]()

## Configuration Parameters

### Path Configuration

The system requires specific path configurations for input and output directories:

| Variable | Purpose | Example |
|----------|---------|---------|
| `base_path` | Input directory containing PDB/JSON files | `/data/alphafold_outputs/` |
| `saving_base_path` | Output directory for results | `/results/lis_analysis/` |

### Threshold Configuration

Default processing parameters can be customized:

| Parameter | Default Value | Description |
|-----------|---------------|-------------|
| PAE Cutoff | 12 | Maximum PAE value for interaction consideration |
| Distance Cutoff | 8 Å | Maximum atomic distance for contact analysis |
| PPI Prediction Thresholds | See [PPI Prediction and Validation](#4.4) | LIS/LIA cutoffs for positive predictions |

**Sources:** [README.md:19]()

### File Naming Requirements

The system expects specific file naming conventions:

```mermaid
graph LR
    subgraph "Input File Requirements"
        PDB_FILE["protein1___protein2.pdb<br/>Structure coordinates"]
        JSON_FILE["protein1___protein2.json<br/>PAE, pTM, ipTM, pLDDT data"]
    end
    
    subgraph "Naming Convention"
        SEPARATOR["Triple underscore separator<br/>'___'<br/>Separates protein names"]
        EXTENSION["File extensions<br/>.pdb for structures<br/>.json for confidence data"]
    end
    
    PDB_FILE --> SEPARATOR
    JSON_FILE --> SEPARATOR
    SEPARATOR --> EXTENSION
    
    subgraph "Alternative Separators"
        CUSTOM["Custom separators require<br/>code modification in notebook"]
    end
    
    SEPARATOR -.-> CUSTOM
```

**Sources:** [README.md:81]()

## Verification and Testing

### Installation Verification

1. **Test Notebook Launch**
   ```bash
   jupyter notebook alphafold_interaction_scores_github_20240209.ipynb
   ```

2. **Verify Dependencies**
   ```python
   import numpy, pandas, Bio, openpyxl, multiprocessing
   print("All dependencies loaded successfully")
   ```

3. **Test with Sample Data**
   - Use small test PDB/JSON file pairs
   - Verify output CSV/Excel generation
   - Check calculation results against expected values

### Common Setup Issues

| Issue | Symptoms | Solution |
|-------|----------|----------|
| Multiprocessing errors | Fork-related failures | Use `multiprocessing.set_start_method('spawn')` |
| File naming issues | Processing failures | Ensure `___` separator in filenames |
| Memory limitations | Kernel crashes | Reduce batch size or increase system RAM |
| Path configuration | File not found errors | Verify absolute paths in notebook configuration |

**Sources:** [README.md:87]()

## Platform-Specific Considerations

### Google Colab Setup

For cloud-based analysis using Google Colab:

1. **Access Notebook**: Open `alphafold3_local_interaction_score.ipynb` in Colab
2. **Install Dependencies**: Use `!pip install` commands in Colab cells
3. **Upload Files**: Use Colab's file upload interface for input data
4. **Configure Parameters**: Adjust PAE and distance cutoffs as needed
5. **Download Results**: Export CSV results after processing completion

### Local Jupyter Setup

For local analysis with full functionality:

1. **Environment Isolation**: Consider using virtual environments
2. **Resource Monitoring**: Monitor CPU/memory usage during processing
3. **Batch Processing**: Use multiprocessing for large datasets
4. **Result Management**: Organize outputs in structured directories

**Sources:** [README.md:56]()

This setup provides the foundation for protein-protein interaction analysis using the AFM-LIS system across different AlphaFold versions and execution environments.

---