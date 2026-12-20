# PDB Dataset Processing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [dataprep/add_msa_train_info.py](dataprep/add_msa_train_info.py)
- [dataprep/cluster_chains.py](dataprep/cluster_chains.py)
- [dataprep/unpack_mmcif.py](dataprep/unpack_mmcif.py)

</details>



## Purpose and Scope

This document describes the processing pipeline for converting PDB mmCIF files into training-ready data for PepTron. The pipeline downloads structural data from AWS S3, extracts protein chain information, generates feature representations, and creates metadata indexes with MSA mappings. This processed data serves as the structured protein component of PepTron's training data.

For information about processing disordered protein data, see [IDRome-o Dataset Processing](#4.2). For MSA generation procedures, see [Multiple Sequence Alignment (MSA) Generation](#4.3).

---

## Pipeline Overview

The PDB dataset processing pipeline transforms raw mmCIF crystallographic structure files into NPZ feature files suitable for PepTron training. The pipeline consists of six sequential stages that prepare both the structural data and metadata necessary for training.

### PDB Processing Pipeline Flow

```mermaid
graph LR
    S3["AWS S3 Bucket<br/>pdbsnapshots/20230102"]
    Download["Download mmCIF Files<br/>aws s3 sync"]
    Extract["Extract Archives<br/>gunzip *.gz"]
    Unpack["unpack_mmcif.py<br/>Parse & Featurize"]
    AddMSA["add_msa_train_info.py<br/>MSA Mapping"]
    Cluster["cluster_chains.py<br/>Sequence Clustering"]
    ValMSA["Validation MSA<br/>Generation"]
    
    NPZ[("NPZ Files<br/>{pdb_id}_{chain}.npz")]
    CSV1[("pdb_mmcif.csv<br/>Chain Metadata")]
    CSV2[("pdb_mmcif_msa.csv<br/>+ MSA IDs")]
    ClusterFile[("pdb_clusters<br/>40% Similarity")]
    ValCSV[("cameo2022_msa.csv<br/>Validation Set")]
    
    S3 --> Download
    Download --> Extract
    Extract --> Unpack
    Unpack --> NPZ
    Unpack --> CSV1
    CSV1 --> AddMSA
    AddMSA --> CSV2
    CSV2 --> Cluster
    Cluster --> ClusterFile
    CSV2 --> ValMSA
    ValMSA --> ValCSV
```

**Sources:** [README.md:81-94](), [dataprep/unpack_mmcif.py]()

---

## Stage 1: Download mmCIF Files

PepTron uses the PDB snapshot from January 2, 2023 hosted on AWS S3. The mmCIF (macromolecular Crystallographic Information File) format contains atomic coordinates, experimental metadata, and sequence information.

### Download Command

```bash
aws s3 sync --no-sign-request \
  s3://pdbsnapshots/20230102/pub/pdb/data/structures/divided/mmCIF \
  pdb_mmcif
```

### Directory Structure

The downloaded files are organized in a two-letter subdirectory structure:

```
pdb_mmcif/
├── 00/
│   ├── 100d.cif.gz
│   ├── 200d.cif.gz
│   └── ...
├── 01/
│   ├── 101m.cif.gz
│   └── ...
└── ...
```

**Sources:** [README.md:85]()

---

## Stage 2: Extract Compressed Files

After downloading, all gzipped mmCIF files must be extracted:

```bash
find pdb_mmcif -name '*.gz' | xargs gunzip
```

This produces uncompressed `.cif` files in the same directory structure.

**Sources:** [README.md:86]()

---

## Stage 3: Preprocess Chains with unpack_mmcif.py

The `unpack_mmcif.py` script is the core processing component that parses mmCIF files, extracts individual protein chains, computes features, and saves them in NPZ format.

### Processing Architecture

```mermaid
graph TD
    Input["mmCIF Files<br/>pdb_mmcif/{xx}/{pdb_id}.cif"]
    Script["unpack_mmcif.py"]
    Pool["Multiprocessing Pool<br/>args.num_workers"]
    
    subgraph "Per-File Processing"
        Parse["mmcif_parsing.parse()<br/>OpenFold Parser"]
        MMCIFObj["mmcif.mmcif_object<br/>Parsed Structure"]
        ChainLoop["For Each Chain"]
        Pipeline["DataPipeline.process_mmcif()<br/>Feature Extraction"]
    end
    
    NPZOut[("NPZ Files<br/>{outdir}/{xx}/{pdb_id}_{chain}.npz")]
    CSVOut[("pdb_mmcif.csv<br/>name,release_date,seqres,resolution")]
    
    Input --> Script
    Script --> Pool
    Pool --> Parse
    Parse --> MMCIFObj
    MMCIFObj --> ChainLoop
    ChainLoop --> Pipeline
    Pipeline --> NPZOut
    ChainLoop --> CSVOut
```

**Sources:** [dataprep/unpack_mmcif.py:1-73]()

### Command-Line Interface

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `--mmcif_dir` | str | Yes | - | Directory containing downloaded mmCIF files |
| `--outdir` | str | No | `./data` | Output directory for NPZ files |
| `--outcsv` | str | No | `./pdb_mmcif.csv` | Output CSV index file |
| `--num_workers` | int | No | `15` | Number of parallel worker processes |

**Sources:** [dataprep/unpack_mmcif.py:3-8]()

### Execution Example

```bash
python -m dataprep.unpack_mmcif \
  --mmcif_dir /path/to/pdb_mmcif \
  --outdir /path/to/pdb_mmcif_npz \
  --num_workers 32
```

### Processing Logic

The `unpack_mmcif()` function [dataprep/unpack_mmcif.py:38-70]() performs the following for each mmCIF file:

1. **Parse mmCIF**: Uses `mmcif_parsing.parse()` from OpenFold to read structure data
2. **Chain Extraction**: Iterates over `mmcif.chain_to_seqres` to process each chain independently
3. **Metadata Collection**: Extracts `name`, `release_date`, `seqres`, `resolution` for each chain
4. **Feature Generation**: Calls `pipeline.process_mmcif()` to compute structural features
5. **Save NPZ**: Writes features to `{outdir}/{xx}/{pdb_id}_{chain}.npz`
6. **Build Index**: Aggregates metadata into a DataFrame for CSV output

### NPZ File Contents

Each NPZ file contains processed features from the `DataPipeline` class. The exact fields depend on the pipeline configuration but typically include:

- Atomic coordinates
- Sequence information
- Structural features
- Chain metadata

**Sources:** [dataprep/unpack_mmcif.py:62-67]()

### CSV Index Format

The output CSV file `pdb_mmcif.csv` contains one row per chain:

| Column | Type | Description |
|--------|------|-------------|
| `name` | str | Chain identifier `{pdb_id}_{chain}` (index) |
| `release_date` | str | PDB release date |
| `seqres` | str | Amino acid sequence |
| `resolution` | float | Structure resolution in Ångströms |

**Sources:** [dataprep/unpack_mmcif.py:56-61]()

---

## Stage 4: Add MSA Information with add_msa_train_info.py

This script augments the chain metadata with MSA identifiers by matching sequences to the OpenProteinSet MSA database. The resulting CSV enables efficient MSA lookup during training.

### MSA Matching Architecture

```mermaid
graph TD
    OpenFold["OpenProteinSet<br/>openfold_dir/pdb/"]
    CSV1["pdb_mmcif.csv<br/>Input Chains"]
    Script["add_msa_train_info.py"]
    
    subgraph "MSA Query Extraction"
        Scan["Scan MSA Directories"]
        A3M["Read .a3m Files<br/>bfd_uniclust_hits.a3m<br/>mgnify_hits.a3m<br/>uniref90_hits.a3m"]
        Query["Extract Query Sequence<br/>Line 2 of A3M"]
    end
    
    subgraph "Sequence Matching"
        Group["Group by seqres"]
        Match["Match seqres to MSA query"]
        Assign["Assign msa_id"]
    end
    
    CSV2["pdb_mmcif_msa.csv<br/>+ msa_id Column"]
    
    OpenFold --> Scan
    Scan --> A3M
    A3M --> Query
    CSV1 --> Script
    Script --> Group
    Query --> Match
    Group --> Match
    Match --> Assign
    Assign --> CSV2
```

**Sources:** [dataprep/add_msa_train_info.py:1-59]()

### Command-Line Interface

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `--openfold_dir` | str | Yes | - | Path to OpenProteinSet directory |
| `--incsv` | str | No | `pdb_chains.csv` | Input chain metadata CSV |
| `--outcsv` | str | No | `pdb_chains_msa.csv` | Output CSV with MSA IDs |

**Sources:** [dataprep/add_msa_train_info.py:6-10]()

### Execution Example

```bash
python -m dataprep.add_msa_train_info \
  --openfold_dir /path/to/openfold \
  --incsv pdb_mmcif.csv \
  --outcsv pdb_mmcif_msa.csv
```

### Matching Logic

The script implements a sequence-based matching algorithm [dataprep/add_msa_train_info.py:30-54]():

1. **Load MSA Queries**: Read query sequences from OpenProteinSet A3M files
2. **Group Chains**: Group input chains by `seqres` 
3. **Find Candidates**: Filter chains where `name` exists in MSA directory
4. **Verify Match**: Compare `seqres` with MSA query sequence
5. **Assign ID**: Set `msa_id` for matching chains
6. **Handle Duplicates**: Resolve cases where multiple chains match

### A3M File Priority

The script searches for MSA files in priority order [dataprep/add_msa_train_info.py:16-23]():

1. `bfd_uniclust_hits.a3m` (preferred)
2. `mgnify_hits.a3m`
3. `uniref90_hits.a3m`

The first existing file is used for each PDB entry.

**Sources:** [dataprep/add_msa_train_info.py:12-26]()

---

## Stage 5: Cluster Chains with cluster_chains.py

Sequence clustering creates train/validation splits based on similarity, preventing data leakage where similar sequences appear in both sets. The default 40% sequence identity threshold ensures adequate separation.

### Clustering Architecture

```mermaid
graph LR
    CSV["pdb_mmcif_msa.csv"]
    Script["cluster_chains.py"]
    
    subgraph "MMseqs2 Clustering"
        FASTA["Generate FASTA<br/>.in.fasta"]
        MMseqs["mmseqs easy-cluster<br/>--min-seq-id 0.4"]
        TSV["Parse Output<br/>.out_cluster.tsv"]
    end
    
    Clusters["pdb_clusters<br/>Space-separated IDs"]
    
    CSV --> Script
    Script --> FASTA
    FASTA --> MMseqs
    MMseqs --> TSV
    TSV --> Clusters
```

**Sources:** [dataprep/cluster_chains.py:1-39]()

### Command-Line Interface

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `--chains` | str | No | `pdb_mmcif.csv` | Input chain metadata CSV |
| `--out` | str | No | `pdb_clusters` | Output cluster file |
| `--thresh` | float | No | `0.4` | Sequence identity threshold (40%) |
| `--mmseqs_path` | str | No | `mmseqs` | Path to MMseqs2 binary |

**Sources:** [dataprep/cluster_chains.py:3-8]()

### Execution Example

```bash
python -m dataprep.cluster_chains \
  --chains pdb_mmcif_msa.csv \
  --out pdb_clusters \
  --thresh 0.4
```

### Clustering Process

The clustering workflow [dataprep/cluster_chains.py:16-35]():

1. **Read Chains**: Load chain metadata from CSV
2. **Generate FASTA**: Convert sequences to FASTA format with chain names as IDs
3. **Run MMseqs2**: Execute `mmseqs easy-cluster` with alignment mode 1
4. **Parse Results**: Read `.out_cluster.tsv` containing representative-member pairs
5. **Format Output**: Write space-separated cluster members, one cluster per line
6. **Cleanup**: Remove temporary files

### Cluster File Format

The output file contains one line per cluster with space-separated chain names:

```
1abc_A 1def_A 2ghi_B
2jkl_A 3mno_C
...
```

Each line represents a cluster at 40% sequence identity. The first name is the cluster representative.

**Sources:** [dataprep/cluster_chains.py:23-35]()

---

## Stage 6: Validation MSA Generation

The validation set uses proteins from CAMEO 2022 for temporal separation from training data. MSAs must be generated specifically for these validation chains.

### Validation Set Processing

```mermaid
graph LR
    Split["splits/cameo2022.csv<br/>Validation Chains"]
    MSAGen["MSA Generation<br/>See Section 4.3"]
    MSADir["Validation MSA Directory<br/>.a3m files"]
    AddMSA["add_msa_val_info.py<br/>Similar to Train"]
    ValCSV["cameo2022_msa.csv<br/>Validation Index"]
    
    Split --> MSAGen
    MSAGen --> MSADir
    Split --> AddMSA
    MSADir --> AddMSA
    AddMSA --> ValCSV
```

**Sources:** [README.md:94]()

### Validation Configuration

The validation dataset serves two purposes:
1. **Temporal Split**: CAMEO 2022 structures ensure no training data contamination
2. **Performance Monitoring**: Track generalization to recent structures during training

The validation MSA generation follows the same procedures as training data (see [Multiple Sequence Alignment (MSA) Generation](#4.3)) but uses the `splits/cameo2022.csv` chain list.

**Sources:** [README.md:148]()

---

## Output Artifacts

The PDB processing pipeline produces several output artifacts used throughout PepTron training:

### File Structure Overview

```mermaid
graph TD
    Root["Processing Output"]
    
    NPZDir["NPZ Directory<br/>pdb_mmcif_npz/"]
    CSVs["CSV Indexes"]
    Clusters["Cluster File"]
    
    subgraph "NPZ Files"
        NPZSub["Subdirectories<br/>00/, 01/, ..., zz/"]
        NPZFiles["Chain Files<br/>{pdb_id}_{chain}.npz"]
    end
    
    subgraph "CSV Files"
        CSV1["pdb_mmcif.csv<br/>Basic Metadata"]
        CSV2["pdb_mmcif_msa.csv<br/>+ MSA IDs"]
        CSV3["cameo2022_msa.csv<br/>Validation"]
    end
    
    ClusterFile["pdb_clusters<br/>Similarity Groups"]
    
    Root --> NPZDir
    Root --> CSVs
    Root --> Clusters
    
    NPZDir --> NPZSub
    NPZSub --> NPZFiles
    
    CSVs --> CSV1
    CSVs --> CSV2
    CSVs --> CSV3
    
    Clusters --> ClusterFile
```

**Sources:** [dataprep/unpack_mmcif.py:64-67](), [dataprep/add_msa_train_info.py:57](), [dataprep/cluster_chains.py:32-35]()

### Artifact Details

| Artifact | Location | Format | Purpose |
|----------|----------|--------|---------|
| NPZ Files | `{outdir}/{xx}/{pdb_id}_{chain}.npz` | NumPy Archive | Preprocessed structural features |
| Chain Index | `pdb_mmcif.csv` | CSV | Chain metadata (name, date, sequence, resolution) |
| MSA Index | `pdb_mmcif_msa.csv` | CSV | Chain metadata + `msa_id` for MSA lookup |
| Clusters | `pdb_clusters` | Text | Sequence similarity clusters at 40% identity |
| Validation Index | `cameo2022_msa.csv` | CSV | CAMEO 2022 validation chains with MSA IDs |

### Usage in Training

These artifacts are referenced in the training configuration [README.md:141-148]():

```python
"training": {
    "train_data_dir_pdb": "/path/to/pdb_mmcif_npz_dir",
    "val_data_dir_pdb": "/path/to/pdb_mmcif_npz_dir", 
    "train_msa_dir_pdb": "/path/to/pdb_msa_dir",
    "val_msa_dir_pdb": "/path/to/cameo2022_msa_dir",
    "train_chains_pdb": "splits/pdb_chains_msa.csv",
    "valid_chains_pdb": "splits/cameo2022_msa.csv",
    "train_clusters": "/path/to/pdb_clusters",
    "train_cutoff": "2020-05-01",
}
```

**Sources:** [README.md:141-158]()

---

## Configuration and Parameters

### Storage Requirements

The PDB processing pipeline requires substantial storage:

| Component | Approximate Size | Description |
|-----------|-----------------|-------------|
| mmCIF Files (compressed) | ~50 GB | Downloaded from S3 |
| mmCIF Files (uncompressed) | ~180 GB | After extraction |
| NPZ Files | ~200 GB | Processed features |
| MSA Files | Variable | Depends on MSA source |

### Performance Tuning

The `--num_workers` parameter in `unpack_mmcif.py` controls parallelization:

- **Low (1-8)**: Suitable for limited memory systems
- **Medium (16-32)**: Recommended for workstations with 64+ GB RAM
- **High (32+)**: For high-memory servers

Each worker process loads mmCIF files into memory, so monitor RAM usage during processing.

**Sources:** [dataprep/unpack_mmcif.py:24-28]()

### Error Handling

The pipeline includes error handling for common issues:

- **Parse Failures**: Chains that cannot be parsed are skipped with a log message [dataprep/unpack_mmcif.py:48-50]()
- **MSA Mismatches**: Sequences that don't match MSA queries are logged [dataprep/add_msa_train_info.py:46-54]()
- **Missing Files**: The script continues processing if individual files are missing

### Temporal Filtering

The `train_cutoff` parameter enables temporal split of training data:

```python
"train_cutoff": "2020-05-01"
```

This ensures all training structures were released before May 1, 2020, preventing contamination with validation data from CAMEO 2022.

**Sources:** [README.md:157]()

---

## Integration with Training Pipeline

The PDB dataset processing outputs integrate with PepTron's training data loaders. The training configuration uses the processed artifacts to construct mixed datasets combining PDB and IDRome-o data at a 30:70 ratio.

### Data Flow to Training

```mermaid
graph LR
    NPZ["NPZ Files<br/>pdb_mmcif_npz/"]
    CSV["pdb_mmcif_msa.csv"]
    MSA["MSA Directory<br/>OpenProteinSet"]
    Clusters["pdb_clusters"]
    
    subgraph "Training Configuration"
        Paths["Data Paths<br/>train_data_dir_pdb<br/>train_chains_pdb<br/>train_msa_dir_pdb"]
        Mix["Data Mixing<br/>dataset_prob_pdb: 0.3"]
        Split["Cluster Split<br/>train_clusters<br/>train_cutoff"]
    end
    
    Loader["PDB DataLoader<br/>Training Pipeline"]
    
    NPZ --> Paths
    CSV --> Paths
    MSA --> Paths
    Paths --> Loader
    Mix --> Loader
    Clusters --> Split
    Split --> Loader
```

**Sources:** [README.md:141-158]()

For detailed information about the training pipeline and data mixing strategy, see [Data Mixing Strategy](#5.2).

---