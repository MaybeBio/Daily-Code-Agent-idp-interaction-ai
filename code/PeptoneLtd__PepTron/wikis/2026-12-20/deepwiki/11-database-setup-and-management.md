# Database Setup and Management

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [dataprep/uniref30_download.sh](dataprep/uniref30_download.sh)

</details>



## Purpose and Scope

This page documents the setup and management of the external databases required for PepTron training and MSA (Multiple Sequence Alignment) generation. These databases provide the raw biological data that feeds the data preparation pipeline described in [section 4](#4).

For information about processing PDB structures after download, see [PDB Dataset Processing](#4.1). For MSA generation procedures that use these databases, see [MSA Generation](#4.3).

## Overview

PepTron's data preparation pipeline requires four primary databases:

| Database | Purpose | Size (approx.) | Access Method |
|----------|---------|----------------|---------------|
| **UniRef30** | Sequence database for local MSA searches | ~100 GB compressed | HTTP download |
| **ColabFold envdb** | Environmental sequences for MSA enrichment | ~100 GB compressed | HTTP download |
| **PDB mmCIF** | Protein structure files | ~200 GB | AWS S3 or rsync |
| **OpenProteinSet** | Pre-computed MSA alignments for PDB chains | ~1 TB | AWS S3 |

These databases enable two MSA generation strategies:
1. **Local search**: Using downloaded UniRef30 and ColabFold databases with MMseqs2
2. **Remote search**: Querying the ColabFold API server (no database download required)

## Database Architecture

```mermaid
graph TB
    subgraph "MSA Generation Databases"
        UniRef30["UniRef30 Database<br/>(uniref30_2302)"]
        ColabDB["ColabFold envdb<br/>(colabfold_envdb_202108)"]
        PDB100["PDB100 Database<br/>(pdb100_230517)"]
        PDB100Fold["PDB100 Foldseek<br/>(pdb100_a3m)"]
    end
    
    subgraph "Structure Databases"
        PDBMMCIF["PDB mmCIF Files<br/>(pdb/divided/)"]
        PDBObsolete["PDB Obsolete<br/>(pdb/obsolete/)"]
    end
    
    subgraph "Pre-computed MSAs"
        OpenProtein["OpenProteinSet<br/>(AWS S3)"]
    end
    
    subgraph "Processing Tools"
        MMseqs["MMseqs2<br/>(tsv2exprofiledb, createindex)"]
    end
    
    subgraph "Data Preparation Scripts"
        UnpackMMCIF["unpack_mmcif.py"]
        AddMSAInfo["add_msa_train_info.py"]
        MSASearch["mmseqs_search_helper.py"]
    end
    
    UniRef30 --> MMseqs
    ColabDB --> MMseqs
    PDB100 --> MMseqs
    MMseqs --> MSASearch
    
    PDBMMCIF --> UnpackMMCIF
    OpenProtein --> AddMSAInfo
    
    PDB100Fold -.-> MSASearch
    
    style UniRef30 fill:#f9f9f9
    style ColabDB fill:#f9f9f9
    style PDBMMCIF fill:#f9f9f9
    style OpenProtein fill:#f9f9f9
```

**Sources:** [README.md:83-107](), [dataprep/uniref30_download.sh:1-144]()

## UniRef30 Database Setup

### Download and Preparation

The UniRef30 database (`uniref30_2302`) provides the primary sequence database for local MSA generation. The automated setup script handles download and indexing.

```mermaid
graph LR
    Download["Download<br/>uniref30_2302.tar.gz"]
    Extract["Extract Archive"]
    Convert["mmseqs tsv2exprofiledb<br/>(Convert to MMseqs format)"]
    Index["mmseqs createindex<br/>(Build search index)"]
    Ready["UNIREF30_READY<br/>(marker file)"]
    
    Download --> Extract
    Extract --> Convert
    Convert --> Index
    Index --> Ready
```

### Setup Procedure

The `uniref30_download.sh` script automates UniRef30 setup:

| Step | Command | Output |
|------|---------|--------|
| Download | Downloads from `https://wwwuser.gwdg.de/~compbiol/colabfold/` | `uniref30_2302.tar.gz` |
| Extract | `tar xzvf` | `uniref30_2302/` directory |
| Convert | `mmseqs tsv2exprofiledb` | `uniref30_2302_db` (MMseqs format) |
| Index | `mmseqs createindex` | `uniref30_2302_db.idx` files |

```bash
# Run from desired database directory
bash dataprep/uniref30_download.sh /path/to/database/workdir
```

The script creates the following marker files to track completion:
- `DOWNLOADS_READY`: Download phase complete
- `UNIREF30_READY`: Processing complete

**Sources:** [dataprep/uniref30_download.sh:62-115](), [README.md:89]()

### Database Format Conversion

The `mmseqs tsv2exprofiledb` command converts the raw UniRef30 TSV format to an MMseqs-compatible profile database:

```mermaid
graph LR
    TSV["uniref30_2302<br/>(TSV format)"]
    Profile["uniref30_2302_db<br/>(Profile database)"]
    Index["uniref30_2302_db.idx*<br/>(Search indices)"]
    Mapping["uniref30_2302_db.idx_mapping<br/>(ID mapping)"]
    Taxonomy["uniref30_2302_db.idx_taxonomy<br/>(Taxonomy info)"]
    
    TSV --> Profile
    Profile --> Index
    Index --> Mapping
    Index --> Taxonomy
```

The conversion enables efficient sequence searches with optional GPU acceleration via `--gpu 1` flag.

**Sources:** [dataprep/uniref30_download.sh:103-114]()

## ColabFold Environment Database Setup

### Download and Indexing

The ColabFold environmental database (`colabfold_envdb_202108`) supplements UniRef30 with metagenomic sequences:

```bash
# Automated by uniref30_download.sh
downloadFile "https://wwwuser.gwdg.de/~compbiol/colabfold/colabfold_envdb_202108.tar.gz"
tar xzvf colabfold_envdb_202108.tar.gz
mmseqs tsv2exprofiledb "colabfold_envdb_202108" "colabfold_envdb_202108_db"
mmseqs createindex "colabfold_envdb_202108_db" tmp2 --remove-tmp-files 1
```

The script tracks completion with the `COLABDB_READY` marker file.

### Database Structure

| Component | Path | Description |
|-----------|------|-------------|
| Raw data | `colabfold_envdb_202108/` | Original TSV files |
| Profile DB | `colabfold_envdb_202108_db` | MMseqs profile database |
| Index files | `colabfold_envdb_202108_db.idx*` | Search acceleration structures |

**Sources:** [dataprep/uniref30_download.sh:117-125](), [dataprep/uniref30_download.sh:64]()

## PDB Structure Database Setup

### Download Methods

The PDB mmCIF database can be acquired via two methods:

#### Method 1: AWS S3 (Faster Initial Download)

```bash
# Download PDB snapshot
aws s3 sync --no-sign-request \
  s3://pdbsnapshots/20230102/pub/pdb/data/structures/divided/mmCIF \
  pdb_mmcif

# Extract compressed files
find pdb_mmcif -name '*.gz' | xargs gunzip
```

#### Method 2: rsync (Incremental Updates)

The `uniref30_download.sh` script uses rsync for PDB synchronization:

```bash
rsync -rlpt -v -z --delete \
  --port=33444 \
  rsync.wwpdb.org::ftp/data/structures/divided/mmCIF/ \
  pdb/divided
```

**Sources:** [README.md:85-86](), [dataprep/uniref30_download.sh:70-80]()

### Directory Structure

```mermaid
graph TB
    subgraph "PDB Database Layout"
        Root["pdb/"]
        Divided["divided/"]
        Obsolete["obsolete/"]
        
        Root --> Divided
        Root --> Obsolete
        
        Subdir1["ab/"]
        Subdir2["cd/"]
        SubdirN["zz/"]
        
        Divided --> Subdir1
        Divided --> Subdir2
        Divided --> SubdirN
        
        File1["1abc.cif.gz"]
        File2["2cde.cif.gz"]
        
        Subdir1 --> File1
        Subdir2 --> File2
    end
    
    subgraph "Processed Output"
        NPZ["NPZ Files<br/>(chain features)"]
        CSV["pdb_mmcif.csv<br/>(index)"]
    end
    
    File1 -.unpack_mmcif.py.-> NPZ
    File2 -.unpack_mmcif.py.-> NPZ
    NPZ --> CSV
```

The PDB organizes mmCIF files in subdirectories based on the middle two characters of the PDB ID (e.g., `1abc` → `pdb/divided/ab/1abc.cif.gz`).

**Sources:** [dataprep/uniref30_download.sh:71-79]()

### Automated Setup Script

The `uniref30_download.sh` script manages PDB downloads with optional AWS acceleration:

| Variable | Purpose | Default |
|----------|---------|---------|
| `PDB_SERVER` | rsync server address | `rsync.wwpdb.org::ftp` |
| `PDB_PORT` | rsync port | `33444` |
| `PDB_AWS_DOWNLOAD` | Enable S3 initial download | (empty, disabled) |
| `PDB_AWS_SNAPSHOT` | S3 snapshot date | `20240101` |

```bash
# With AWS acceleration
PDB_AWS_DOWNLOAD=1 bash dataprep/uniref30_download.sh /path/to/workdir

# rsync only
bash dataprep/uniref30_download.sh /path/to/workdir
```

Completion is marked by the `PDB_MMCIF_READY` file.

**Sources:** [dataprep/uniref30_download.sh:7-80]()

## OpenProteinSet MSA Database

### Overview

OpenProteinSet provides pre-computed MSAs for PDB training data, eliminating the need to regenerate alignments during data preparation.

### Download Procedure

```bash
# Download from AWS S3 (no sign-in required)
aws s3 sync --no-sign-request \
  s3://openfold/openfold \
  /path/to/openfold_dir
```

### Directory Structure

```mermaid
graph TB
    OpenFold["openfold/"]
    Alignments["alignments/"]
    PDB["pdb/"]
    
    OpenFold --> Alignments
    OpenFold --> PDB
    
    Chain1["1abc_A.a3m"]
    Chain2["2def_B.a3m"]
    ChainN["..."]
    
    Alignments --> Chain1
    Alignments --> Chain2
    Alignments --> ChainN
    
    subgraph "Integration"
        AddMSA["add_msa_train_info.py<br/>--openfold_dir"]
        MCSV["pdb_mmcif_msa.csv<br/>(with MSA paths)"]
    end
    
    Chain1 -.-> AddMSA
    AddMSA --> MCSV
```

### Integration with Data Pipeline

After downloading OpenProteinSet, integrate it using `add_msa_train_info.py`:

```bash
python -m dataprep.add_msa_train_info --openfold_dir /path/to/openfold
```

This updates `pdb_mmcif.csv` to `pdb_mmcif_msa.csv` with MSA file path references.

**Sources:** [README.md:91-92]()

## PDB100 Databases

### PDB100 Sequence Database

The PDB100 database contains representative PDB sequences for additional MSA features:

```bash
# Created by uniref30_download.sh
mmseqs createdb pdb100_230517.fasta.gz pdb100_230517
mmseqs createindex pdb100_230517 tmp3 --remove-tmp-files 1
```

### PDB100 Foldseek Database

Pre-computed PDB100 alignments in A3M format:

```bash
# Extracted by uniref30_download.sh
tar xzvf pdb100_foldseek_230517.tar.gz pdb100_a3m.ffdata pdb100_a3m.ffindex
```

| File | Description |
|------|-------------|
| `pdb100_a3m.ffdata` | Alignment data (binary) |
| `pdb100_a3m.ffindex` | Alignment index |

**Sources:** [dataprep/uniref30_download.sh:127-144](), [dataprep/uniref30_download.sh:65-66]()

## Database Management

### Download Strategy Selection

```mermaid
graph TD
    Start["Database Setup Required"]
    
    LocalOrRemote{"MSA Generation<br/>Strategy?"}
    DiskSpace{"Sufficient Disk<br/>Space (~400GB)?"}
    
    LocalSetup["Download UniRef30<br/>+ ColabDB Locally"]
    RemoteSetup["Use ColabFold<br/>API Server"]
    
    PDBChoice{"PDB Download<br/>Method?"}
    FastSetup["AWS S3<br/>(Faster initial)"]
    IncrementalSetup["rsync<br/>(Incremental updates)"]
    
    Start --> LocalOrRemote
    LocalOrRemote -->|"Local"| DiskSpace
    LocalOrRemote -->|"Remote"| RemoteSetup
    
    DiskSpace -->|"Yes"| LocalSetup
    DiskSpace -->|"No"| RemoteSetup
    
    Start --> PDBChoice
    PDBChoice --> FastSetup
    PDBChoice --> IncrementalSetup
    
    LocalSetup --> RunScript["Run uniref30_download.sh"]
    FastSetup --> DownloadPDB["aws s3 sync + gunzip"]
    IncrementalSetup --> SyncPDB["rsync from wwPDB"]
```

**Sources:** [README.md:88-89](), [dataprep/uniref30_download.sh:33-37]()

### Environment Variables

The `uniref30_download.sh` script accepts configuration via environment variables:

| Variable | Purpose | Default |
|----------|---------|---------|
| `MMSEQS_NO_INDEX` | Skip index creation (saves time/disk) | (empty) |
| `DOWNLOADS_ONLY` | Download files without processing | (empty) |
| `GPU` | Enable GPU acceleration for MMseqs | (empty) |
| `MMSEQS_FORCE_MERGE` | Force database merging | `1` |
| `ARIA_NUM_CONN` | aria2c download connections | `8` |

```bash
# Example: Download only, skip processing
DOWNLOADS_ONLY=1 bash dataprep/uniref30_download.sh /workdir

# Example: Enable GPU acceleration
GPU=1 bash dataprep/uniref30_download.sh /workdir
```

**Sources:** [dataprep/uniref30_download.sh:1-100]()

### Directory Organization

Recommended database layout for PepTron training:

```
/data/
├── databases/
│   ├── uniref30_2302_db           # UniRef30 MMseqs DB
│   ├── colabfold_envdb_202108_db  # ColabFold MMseqs DB
│   ├── pdb100_230517              # PDB100 MMseqs DB
│   ├── pdb100_a3m.ffdata          # PDB100 Foldseek alignments
│   └── pdb100_a3m.ffindex
├── pdb/
│   ├── divided/                    # PDB mmCIF files
│   │   ├── ab/
│   │   ├── cd/
│   │   └── ...
│   └── obsolete/
├── openfold/                       # OpenProteinSet
│   └── alignments/
│       ├── 1abc_A.a3m
│       └── ...
└── processed/
    ├── pdb_mmcif_npz/              # Processed NPZ files
    ├── pdb_mmcif_msa.csv           # PDB index with MSA paths
    └── pdb_clusters                 # Sequence clustering
```

**Sources:** [README.md:140-157]()

### Storage Requirements

| Database | Compressed | Uncompressed | After MMseqs Processing |
|----------|------------|--------------|-------------------------|
| UniRef30 | ~50 GB | ~100 GB | ~150 GB (with index) |
| ColabFold envdb | ~50 GB | ~100 GB | ~150 GB (with index) |
| PDB mmCIF | ~60 GB | ~200 GB | ~200 GB |
| OpenProteinSet | N/A | ~1 TB | ~1 TB |
| **Total** | ~160 GB | ~1.4 TB | ~1.65 TB |

### Verification and Troubleshooting

Check database setup completion using marker files:

```bash
# Verify all databases are ready
ls -la /database/workdir/*_READY

# Expected output:
# DOWNLOADS_READY   - Download phase complete
# UNIREF30_READY    - UniRef30 processing complete  
# COLABDB_READY     - ColabFold processing complete
# PDB_READY         - PDB100 processing complete
# PDB100_READY      - PDB100 Foldseek extraction complete
# PDB_MMCIF_READY   - PDB mmCIF download complete
```

Common issues:

| Issue | Cause | Solution |
|-------|-------|----------|
| Download failures | Network interruption | Script auto-retries with aria2c/curl/wget |
| Insufficient disk space | Large database sizes | Use `DOWNLOADS_ONLY=1` and process incrementally |
| Missing MMseqs GPU support | Old MMseqs version | Update to MMseqs2 release 16+ |
| Index creation timeout | Limited memory | Set `MMSEQS_NO_INDEX=1` to skip indexing |

**Sources:** [dataprep/uniref30_download.sh:62-144](), [dataprep/uniref30_download.sh:95-100]()

## Integration with Data Preparation Pipeline

```mermaid
graph LR
    subgraph "Database Setup (Section 4.4)"
        DB1["UniRef30 Database"]
        DB2["ColabFold Database"]
        DB3["PDB mmCIF"]
        DB4["OpenProteinSet"]
    end
    
    subgraph "Data Processing (Sections 4.1-4.3)"
        Unpack["unpack_mmcif.py<br/>(Section 4.1)"]
        MSAGen["MSA Generation<br/>(Section 4.3)"]
        AddMSA["add_msa_*_info.py<br/>(Section 4.5)"]
    end
    
    subgraph "Training (Section 5)"
        Train["Training Pipeline"]
    end
    
    DB3 --> Unpack
    DB4 --> AddMSA
    
    DB1 --> MSAGen
    DB2 --> MSAGen
    
    Unpack --> AddMSA
    MSAGen --> AddMSA
    AddMSA --> Train
```

Once databases are set up, proceed to:
- [PDB Dataset Processing](#4.1) for structure file processing
- [MSA Generation](#4.3) for alignment generation
- [Dataset Utilities](#4.5) for final data preparation

**Sources:** [README.md:84-107]()

---