# Multiple Sequence Alignment (MSA) Generation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [dataprep/make_msas.sh](dataprep/make_msas.sh)
- [dataprep/mmseqs_query.py](dataprep/mmseqs_query.py)
- [dataprep/mmseqs_search.py](dataprep/mmseqs_search.py)
- [dataprep/mmseqs_search_helper.py](dataprep/mmseqs_search_helper.py)

</details>



This document describes the Multiple Sequence Alignment (MSA) generation system used in PepTron's data preparation pipeline. MSAs provide evolutionary context for protein sequences, which is used during data preprocessing and input pipeline construction, though not directly during model training.

For information about how MSA data is integrated into the processed datasets, see [PDB Dataset Processing](#4.1) and [IDRome-o Dataset Processing](#4.2). For the database setup required for local MSA generation, see [Database Setup and Management](#4.4).

## Overview

PepTron requires MSAs for all protein sequences in both training and validation datasets. The system supports two methods for MSA generation:

1. **Remote generation** via the ColabFold API (suitable for smaller datasets or initial setup)
2. **Local generation** using MMseqs2 with downloaded databases (required for large-scale processing)

Both methods produce alignments in A3M format, stored in a consistent directory structure that integrates with PepTron's data loading pipeline.

**Sources:** [README.md:79-107](), [dataprep/mmseqs_query.py:1-294](), [dataprep/make_msas.sh:1-49]()

## MSA Generation Methods Comparison

| Method | Script | Database Required | Use Case | Limitations |
|--------|--------|-------------------|----------|-------------|
| Remote API | `mmseqs_query.py` | None | Small datasets, quick setup | Rate limits, network dependency |
| Local Search | `mmseqs_search_helper.py` | UniRef30 + ColabDB | Large-scale production | ~2.7TB disk space, setup overhead |
| GPU-Accelerated | `make_msas.sh` | UniRef30 (padded) | High-throughput processing | Requires MMseqs2 GPU support |

**Sources:** [README.md:87-89](), [dataprep/mmseqs_query.py:1-10](), [dataprep/mmseqs_search_helper.py:1-10](), [dataprep/make_msas.sh:1-12]()

## MSA Generation Workflow

```mermaid
graph TD
    Input["Input CSV File<br/>(name, seqres)"]
    
    Decision{"Generation<br/>Method?"}
    
    subgraph "Remote Generation"
        API["mmseqs_query.py"]
        ColabFold["ColabFold API<br/>api.colabfold.com"]
        RemoteDB["Remote Databases<br/>UniRef + BFD + Mgnify"]
    end
    
    subgraph "Local Generation"
        Helper["mmseqs_search_helper.py"]
        MMseqs["mmseqs_search.py"]
        LocalDB["Local Databases<br/>UniRef30 + ColabDB"]
    end
    
    subgraph "GPU-Accelerated"
        ShellScript["make_msas.sh"]
        PaddedDB["Padded UniRef30<br/>uniref30_2302_db_padded"]
        GPUMMseqs["MMseqs2 GPU Search"]
    end
    
    Output["MSA Directory<br/>{name}/a3m/{name}.a3m"]
    
    Input --> Decision
    Decision -->|"Small Dataset"| API
    Decision -->|"Large Dataset"| Helper
    Decision -->|"High Throughput"| ShellScript
    
    API --> ColabFold
    ColabFold --> RemoteDB
    RemoteDB --> Output
    
    Helper --> MMseqs
    MMseqs --> LocalDB
    LocalDB --> Output
    
    ShellScript --> PaddedDB
    PaddedDB --> GPUMMseqs
    GPUMMseqs --> Output
    
    style Input fill:#f9f9f9
    style Output fill:#f9f9f9
    style Decision fill:#fff3cd
```

**Sources:** [README.md:87-89](), [dataprep/mmseqs_query.py:21-283](), [dataprep/mmseqs_search_helper.py:1-30](), [dataprep/make_msas.sh:1-49]()

## Remote MSA Generation (ColabFold API)

### Usage

The `mmseqs_query.py` script queries the ColabFold public API to generate MSAs without requiring local database installation.

```bash
python -m dataprep.mmseqs_query \
    --split [CSV_FILE] \
    --outdir [OUTPUT_DIR]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--split` | str | Required | Path to CSV file with `name` and `seqres` columns |
| `--outdir` | str | `./alignment_dir` | Output directory for MSA files |

**Sources:** [dataprep/mmseqs_query.py:3-7](), [README.md:88]()

### API Request Flow

```mermaid
sequenceDiagram
    participant Script as mmseqs_query.py
    participant API as ColabFold API
    participant Databases as Remote DBs
    
    Script->>Script: Read CSV file
    Script->>Script: Extract sequences
    
    loop For each sequence
        Script->>API: POST /ticket/msa
        API-->>Script: Job ID
        
        loop Poll until complete
            Script->>API: GET /ticket/{ID}
            API-->>Script: Status (PENDING/RUNNING/COMPLETE)
        end
        
        Script->>API: GET /result/download/{ID}
        API->>Databases: Query UniRef + BFD + Mgnify
        Databases-->>API: Alignments
        API-->>Script: tar.gz archive
        
        Script->>Script: Extract .a3m files
        Script->>Script: Save to output directory
    end
```

**Sources:** [dataprep/mmseqs_query.py:21-283]()

### Implementation Details

The remote generation process is implemented in the `run_mmseqs2()` function [dataprep/mmseqs_query.py:21-283](). Key steps:

1. **Submission**: Sequences are submitted to the ColabFold API endpoint [dataprep/mmseqs_query.py:33-63]()
2. **Polling**: Status is checked periodically with exponential backoff [dataprep/mmseqs_query.py:65-87]()
3. **Download**: Results are retrieved as tar.gz archives [dataprep/mmseqs_query.py:89-106]()
4. **Extraction**: A3M files are extracted and organized [dataprep/mmseqs_query.py:195-206]()

The script handles rate limiting, retries, and network errors automatically [dataprep/mmseqs_query.py:39-56]().

**Sources:** [dataprep/mmseqs_query.py:21-283]()

## Local MSA Generation (MMseqs2)

### Prerequisites

Local MSA generation requires:
- MMseqs2 binary compiled from source
- UniRef30 database (~500GB)
- ColabFold environmental database (~2.2TB)

See [Database Setup and Management](#4.4) for download instructions.

**Sources:** [README.md:89]()

### Helper Script Usage

The `mmseqs_search_helper.py` script provides a simplified interface to local MMseqs2 searches:

```bash
python -m dataprep.mmseqs_search_helper \
    --split [CSV_FILE] \
    --db_dir [DATABASE_DIR] \
    --outdir [OUTPUT_DIR]
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--split` | str | Required | Path to CSV with protein sequences |
| `--db_dir` | str | `./dbbase` | Directory containing MMseqs2 databases |
| `--outdir` | str | `./alignment_dir` | Output directory for MSA files |

**Sources:** [dataprep/mmseqs_search_helper.py:1-30]()

### Local Search Process

```mermaid
graph LR
    subgraph "Input Preparation"
        CSV["CSV File"]
        TempFasta["tmp.fasta"]
    end
    
    subgraph "MMseqs2 Pipeline"
        CreateDB["mmseqs createdb"]
        Search["mmseqs search"]
        ExpandAlign["mmseqs expandaln"]
        Align["mmseqs align"]
        FilterResult["mmseqs filterresult"]
        Result2MSA["mmseqs result2msa"]
        Unpack["mmseqs unpackdb"]
    end
    
    subgraph "Post-Processing"
        Organize["Organize into<br/>{name}/a3m/<br/>structure"]
    end
    
    subgraph "Databases"
        UniRef["UniRef30"]
        EnvDB["ColabFold EnvDB"]
    end
    
    CSV --> TempFasta
    TempFasta --> CreateDB
    CreateDB --> Search
    
    Search --> UniRef
    Search --> ExpandAlign
    ExpandAlign --> Align
    Align --> FilterResult
    FilterResult --> Result2MSA
    
    Result2MSA --> EnvDB
    Result2MSA --> Unpack
    Unpack --> Organize
```

**Sources:** [dataprep/mmseqs_search_helper.py:11-30](), [dataprep/mmseqs_search.py:25-146]()

### MMseqs2 Search Parameters

The local search implementation in `mmseqs_search.py` provides extensive configuration options for the search pipeline:

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `s` | 8.0 | Sensitivity (higher = more sensitive, slower) |
| `threads` | 32 | Number of CPU threads |
| `num_iterations` | 3 | Profile search iterations |
| `max_seqs` | 10000 | Maximum sequences per alignment |
| `max_seq_id` | 0.95 | Maximum sequence identity threshold |
| `qsc` | 0.8 | Query sequence coverage threshold (with filter) |
| `db_load_mode` | 2 | Database loading strategy (0=no index, 2=full index) |

**Sources:** [dataprep/mmseqs_search.py:25-146]()

### Search Algorithm Flow

The `mmseqs_search_monomer()` function [dataprep/mmseqs_search.py:25-146]() implements a multi-stage search:

1. **Initial Search**: Query against UniRef30 with iterative profile search [dataprep/mmseqs_search.py:86]()
2. **Expansion**: Expand alignments to find more homologs [dataprep/mmseqs_search.py:87]()
3. **Realignment**: Realign with stricter parameters [dataprep/mmseqs_search.py:90]()
4. **Filtering**: Apply quality filters (qsc, sequence identity) [dataprep/mmseqs_search.py:91-94]()
5. **MSA Generation**: Convert results to A3M format [dataprep/mmseqs_search.py:95-97]()
6. **Environmental Search**: Optional search against metagenomic databases [dataprep/mmseqs_search.py:108-122]()
7. **Merging**: Combine UniRef and environmental results [dataprep/mmseqs_search.py:131]()

**Sources:** [dataprep/mmseqs_search.py:25-146]()

## GPU-Accelerated MSA Generation

### Overview

The `make_msas.sh` script provides GPU-accelerated MSA generation for high-throughput processing. This method is significantly faster than CPU-only searches but requires MMseqs2 compiled with GPU support.

**Sources:** [dataprep/make_msas.sh:1-49]()

### Configuration

Key configuration parameters in `make_msas.sh`:

```bash
QUERIES=splits/IDRome_DB-clustered-train.fasta
DB_PREFIX=uniref30/uniref30_2302_db_padded
THREADS=64
GPUS=1
E_VAL=1e-3
MAX_SEQ_ID=0.95
```

**Sources:** [dataprep/make_msas.sh:6-11]()

### GPU Search Implementation

```mermaid
graph TD
    Fasta["FASTA Input<br/>Multiple Sequences"]
    
    subgraph "Per-Sequence Processing"
        Extract["Extract Single<br/>Sequence"]
        CreateDB["mmseqs createdb<br/>Create Query DB"]
        
        subgraph "GPU Search Stage"
            GPUSearch["mmseqs search<br/>--gpu $GPUS"]
            PaddedDB["Padded UniRef30<br/>Required for GPU"]
        end
        
        Result2MSA["mmseqs result2msa<br/>Convert to A3M"]
        Cleanup["mmseqs rmdb<br/>Clean Temp Files"]
    end
    
    Output["MSA Output<br/>msas_out/{name}/a3m/"]
    
    Fasta --> Extract
    Extract --> CreateDB
    CreateDB --> GPUSearch
    PaddedDB --> GPUSearch
    GPUSearch --> Result2MSA
    Result2MSA --> Output
    Result2MSA --> Cleanup
```

**Sources:** [dataprep/make_msas.sh:15-47]()

### GPU Search Process

The shell script processes each sequence individually [dataprep/make_msas.sh:15-47]():

1. **Database Padding**: Create padded database for GPU compatibility [dataprep/make_msas.sh:2]()
2. **Sequence Extraction**: Read FASTA and extract individual sequences [dataprep/make_msas.sh:15-19]()
3. **Query DB Creation**: Create MMseqs2 query database [dataprep/make_msas.sh:24]()
4. **GPU Search**: Run GPU-accelerated search against padded database [dataprep/make_msas.sh:27-35]()
5. **MSA Conversion**: Convert results to A3M format [dataprep/make_msas.sh:37-43]()
6. **Cleanup**: Remove temporary databases [dataprep/make_msas.sh:45-46]()

The GPU search uses these specific parameters:
- `--threads $THREADS`: CPU threads for I/O operations
- `--gpu $GPUS`: Number of GPUs to use
- `-e $E_VAL`: E-value threshold (1e-3)
- `--max-seq-id $MAX_SEQ_ID`: Maximum sequence identity (0.95)

**Sources:** [dataprep/make_msas.sh:1-49]()

## Output Format and Directory Structure

### Standard Directory Layout

All MSA generation methods produce the same standardized output structure:

```
alignment_dir/
├── {protein_name_1}/
│   └── a3m/
│       └── {protein_name_1}.a3m
├── {protein_name_2}/
│   └── a3m/
│       └── {protein_name_2}.a3m
└── ...
```

This structure is referenced throughout PepTron's data loading pipeline and must be maintained for proper integration.

**Sources:** [README.md:87](), [dataprep/mmseqs_query.py:290-293](), [dataprep/mmseqs_search_helper.py:25-29]()

### A3M Format Specification

MSAs are stored in A3M format (a compressed version of A2M), which includes:
- Query sequence (first entry)
- Aligned homologous sequences
- Gap characters for insertions/deletions
- Lowercase letters for insertions

Example A3M structure:
```
>101 query_name
MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQA
>102 homolog_1
MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQA
>103 homolog_2
MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVqa
```

**Sources:** [dataprep/mmseqs_query.py:253-266]()

## Integration with Data Pipeline

### Adding MSA Information to Datasets

After generating MSAs, they must be indexed in the dataset CSV files using the `add_msa_*_info.py` scripts:

```bash
# For PDB training data
python -m dataprep.add_msa_train_info \
    --openfold_dir [OPENFOLD_DIR]

# For validation data
python -m dataprep.add_msa_val_info
```

These scripts add MSA lookup columns to the CSV files, enabling the data loaders to find the corresponding alignment files during training.

**Sources:** [README.md:92-94](), [README.md:105]()

### MSA Usage in Training Pipeline

```mermaid
graph LR
    subgraph "MSA Generation Phase"
        Sequences["Protein Sequences"]
        MSAGen["MSA Generation<br/>(this document)"]
        MSADir["MSA Directory<br/>{name}/a3m/"]
    end
    
    subgraph "Dataset Indexing"
        AddMSAInfo["add_msa_*_info.py"]
        UpdatedCSV["Updated CSV<br/>with MSA paths"]
    end
    
    subgraph "Training Pipeline"
        DataLoader["Data Loader"]
        MSAProcessing["MSA Processing"]
        ModelInput["Model Input"]
    end
    
    Sequences --> MSAGen
    MSAGen --> MSADir
    MSADir --> AddMSAInfo
    AddMSAInfo --> UpdatedCSV
    
    UpdatedCSV --> DataLoader
    MSADir --> DataLoader
    DataLoader --> MSAProcessing
    MSAProcessing --> ModelInput
```

**Sources:** [README.md:79-107]()

### Dataset-Specific Requirements

| Dataset | Split | MSA Source | Notes |
|---------|-------|------------|-------|
| PDB Training | `pdb_mmcif_msa.csv` | OpenProteinSet | Pre-generated MSAs from OpenProteinSet |
| PDB Validation | `cameo2022_msa.csv` | Generated | Must generate for CAMEO 2022 sequences |
| IDRome-o Training | `IDRome_DB-train-msa.csv` | Generated | Generate for all training sequences |
| IDRome-o Validation | `IDRome_DB-val-msa.csv` | Generated | Generate for all validation sequences |

**Sources:** [README.md:91-94](), [README.md:105-106]()

## Best Practices

### Choosing the Right Method

**Use Remote API when:**
- Dataset has < 1000 sequences
- Quick prototyping or testing
- No local computational resources available

**Use Local Search when:**
- Processing large datasets (> 1000 sequences)
- Batch processing multiple datasets
- Reproducibility is critical
- Network connectivity is unreliable

**Use GPU-Accelerated when:**
- Processing > 10,000 sequences
- Time constraints are strict
- GPU resources are available
- Database is already set up

**Sources:** [README.md:87-89](), [dataprep/make_msas.sh:1-12]()

### Performance Considerations

| Method | Sequences/Hour | Setup Time | Resource Requirements |
|--------|----------------|------------|----------------------|
| Remote API | ~50-100 | Minimal | Network bandwidth |
| Local CPU | ~100-500 | Hours (DB download) | ~3TB disk, 32+ cores |
| Local GPU | ~1000-5000 | Hours (DB download) | ~3TB disk, GPU with 8GB+ VRAM |

**Sources:** [dataprep/mmseqs_query.py:146-148](), [dataprep/make_msas.sh:8-11]()

### Error Handling

The scripts implement robust error handling:

- **API errors**: Automatic retries with exponential backoff [dataprep/mmseqs_query.py:48-56]()
- **Network timeouts**: Configurable timeout with retry logic [dataprep/mmseqs_query.py:44-46]()
- **Rate limiting**: Automatic detection and wait [dataprep/mmseqs_query.py:153-158]()
- **Maintenance windows**: Graceful failure with informative messages [dataprep/mmseqs_query.py:163-164]()

**Sources:** [dataprep/mmseqs_query.py:39-194]()

---