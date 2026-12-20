# Data Preparation Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [dataprep/prep_idrome.py](dataprep/prep_idrome.py)
- [dataprep/unpack_mmcif.py](dataprep/unpack_mmcif.py)

</details>



## Purpose and Scope

The Data Preparation Pipeline transforms raw biological data into training-ready formats for PepTron models. This pipeline is a prerequisite for training and must be executed before any model training begins. It processes two primary data sources (PDB and IDRome-o), generates multiple sequence alignments (MSAs), and produces structured outputs including NPZ feature files, CSV metadata indexes, and sequence clustering information.

This document provides an overview of the entire pipeline architecture and execution flow. For detailed information on specific processing stages, see:
- PDB-specific processing: [PDB Dataset Processing](#4.1)
- IDRome-o-specific processing: [IDRome-o Dataset Processing](#4.2)
- MSA generation procedures: [Multiple Sequence Alignment (MSA) Generation](#4.3)
- Database downloads and setup: [Database Setup and Management](#4.4)
- Supporting utilities: [Dataset Utilities](#4.5)

**Sources:** [README.md:77-107]()

---

## Pipeline Architecture

The data preparation system implements a directed acyclic graph (DAG) workflow where multiple independent data sources are processed through parallel pipelines that eventually converge for training data assembly.

### Overall Data Flow

```mermaid
graph TB
    subgraph "Raw Data Sources"
        S3["AWS S3<br/>pdbsnapshots/20230102<br/>mmCIF files"]
        Zenodo["Zenodo Archive<br/>17306061<br/>IDRome-o trajectories"]
        MSAService["MSA Services<br/>ColabFold/MMseqs2"]
    end
    
    subgraph "Processing Scripts"
        UnpackMMCIF["dataprep/unpack_mmcif.py<br/>mmCIF → NPZ + CSV"]
        PrepIDRome["dataprep/prep_idrome.py<br/>XTC trajectories → NPZ"]
        ClusterChains["dataprep/cluster_chains.py<br/>Sequence clustering"]
        AddMSATrain["dataprep/add_msa_train_info.py<br/>MSA path indexing"]
        AddMSAVal["dataprep/add_msa_val_info.py<br/>MSA path indexing"]
        MakeMSAs["dataprep/make_msas.sh<br/>MSA generation"]
    end
    
    subgraph "Intermediate Outputs"
        PDBCSV["pdb_mmcif.csv<br/>Chain metadata"]
        PDBNPZ["NPZ files<br/>Atomic features"]
        IDRomeNPZ["NPZ files<br/>Ensemble features"]
        Clusters["pdb_clusters<br/>40% similarity"]
        MSADir["MSA directory<br/>.a3m files"]
    end
    
    subgraph "Training-Ready Outputs"
        TrainPDB["pdb_mmcif_msa.csv<br/>Training index"]
        ValPDB["cameo2022_msa.csv<br/>Validation index"]
        TrainIDP["IDRome_DB-train-msa.csv<br/>Training index"]
        ValIDP["IDRome_DB-val-msa.csv<br/>Validation index"]
    end
    
    S3 --> UnpackMMCIF
    UnpackMMCIF --> PDBCSV
    UnpackMMCIF --> PDBNPZ
    
    Zenodo --> PrepIDRome
    PrepIDRome --> IDRomeNPZ
    
    PDBCSV --> ClusterChains
    ClusterChains --> Clusters
    
    MSAService --> MakeMSAs
    MakeMSAs --> MSADir
    
    PDBNPZ --> AddMSATrain
    MSADir --> AddMSATrain
    AddMSATrain --> TrainPDB
    
    PDBNPZ --> AddMSAVal
    MSADir --> AddMSAVal
    AddMSAVal --> ValPDB
    
    IDRomeNPZ --> AddMSATrain
    AddMSATrain --> TrainIDP
    
    IDRomeNPZ --> AddMSAVal
    AddMSAVal --> ValIDP
```

**Sources:** [README.md:77-107](), Diagram 2 from high-level architecture

---

## Data Sources and Input Formats

### PDB Dataset Source

The PDB dataset is sourced from AWS S3 using a snapshot dated 2023-01-02:

| Attribute | Value |
|-----------|-------|
| **Source** | `s3://pdbsnapshots/20230102/pub/pdb/data/structures/divided/mmCIF` |
| **Format** | mmCIF (Macromolecular Crystallographic Information File) |
| **Structure** | Gzip-compressed `.cif.gz` files organized in two-letter subdirectories |
| **Access** | Public, no authentication required (`--no-sign-request`) |

**Sources:** [README.md:85]()

### IDRome-o Dataset Source

The IDRome-o dataset contains predicted ensemble structures for intrinsically disordered proteins:

| Attribute | Value |
|-----------|-------|
| **Source** | Zenodo record 17306061 |
| **Format** | MDTraj-compatible trajectories: `.xtc` (trajectory) + `.pdb` (topology) |
| **Splits** | Pre-defined train/val splits in `splits/IDRome_DB-train.csv` and `splits/IDRome_DB-val.csv` |
| **Content** | Ensemble predictions from IDP-o model for IDRome sequences |

**Sources:** [README.md:96-104]()

---

## Processing Stages

### Stage 1: PDB mmCIF Unpacking

The `unpack_mmcif.py` script transforms raw mmCIF files into NPZ feature files suitable for training.

```mermaid
graph LR
    Input["mmCIF files<br/>{pdb_id}.cif"]
    Script["dataprep/unpack_mmcif.py"]
    Pipeline["DataPipeline<br/>data_pipeline.py"]
    MMCIFParsing["mmcif_parsing<br/>openfold.data"]
    
    Output1["NPZ files<br/>{pdb_id}_{chain}.npz"]
    Output2["pdb_mmcif.csv<br/>Metadata index"]
    
    Input --> Script
    Script --> Pipeline
    Script --> MMCIFParsing
    
    Pipeline --> Output1
    Script --> Output2
    
    Output1 -.stored in.-> OutDir["outdir/{xx}/"]
    Output2 -.contains.-> MetaFields["name<br/>release_date<br/>seqres<br/>resolution"]
```

**Key Processing Steps:**
1. Parse mmCIF files using `mmcif_parsing.parse()` from OpenFold
2. Extract per-chain sequence information from `mmcif.chain_to_seqres`
3. Process each chain through `DataPipeline.process_mmcif()` to generate features
4. Save features as compressed NPZ files with naming convention `{pdb_id}_{chain}.npz`
5. Aggregate metadata into a CSV index with fields: `name`, `release_date`, `seqres`, `resolution`

**Command Line Interface:**
- `--mmcif_dir`: Directory containing mmCIF files
- `--outdir`: Output directory for NPZ files (default: `./data`)
- `--outcsv`: Output CSV path (default: `./pdb_mmcif.csv`)
- `--num_workers`: Parallel processing workers (default: 15)

**Sources:** [dataprep/unpack_mmcif.py:1-73]()

### Stage 2: IDRome-o Trajectory Processing

The `prep_idrome.py` script converts molecular dynamics trajectories into the same NPZ format as PDB structures.

```mermaid
graph LR
    Input1["XTC files<br/>{name}.xtc"]
    Input2["PDB topology<br/>{name}.pdb"]
    Script["dataprep/prep_idrome.py"]
    MDTraj["mdtraj.load()"]
    
    TempPDB["Temporary PDB<br/>per frame"]
    Parser["from_pdb_md_string()"]
    Features["make_protein_features()"]
    
    Output["NPZ files<br/>{name}.npz"]
    
    Input1 --> MDTraj
    Input2 --> MDTraj
    MDTraj --> Script
    
    Script --> TempPDB
    TempPDB --> Parser
    Parser --> Features
    Features --> Output
    
    Output -.contains.-> Stack["all_atom_positions<br/>stacked frames"]
```

**Key Processing Steps:**
1. Load trajectory using `mdtraj.load(traj_path, top=top_path)` 
2. For each frame in the trajectory:
   - Save frame as temporary PDB file [dataprep/prep_idrome.py:160-166]()
   - Parse PDB using `from_pdb_md_string()` [dataprep/prep_idrome.py:69-141]()
   - Generate protein features using `make_protein_features()` [dataprep/prep_idrome.py:170]()
   - Extract `all_atom_positions` from features
3. Stack all frame positions into single array
4. Save combined features as compressed NPZ file

**Protein Dataclass Structure:**
The `Protein` dataclass [dataprep/prep_idrome.py:34-67]() contains:
- `atom_positions`: `[num_res, num_atom_type, 3]` Cartesian coordinates
- `aatype`: `[num_res]` amino acid type integers (0-20)
- `atom_mask`: `[num_res, num_atom_type]` presence indicators
- `residue_index`: `[num_res]` PDB residue numbering
- `chain_index`: `[num_res]` chain identifiers
- `b_factors`: `[num_res, num_atom_type]` temperature factors

**Command Line Interface:**
- `--split`: CSV file with names column (e.g., `splits/IDRome_DB-val.csv`)
- `--ensembles_dir`: Directory containing `.pdb` and `.xtc` files
- `--outdir`: Output directory for NPZ files
- `--num_workers`: Parallel processing workers

**Sources:** [dataprep/prep_idrome.py:1-201]()

### Stage 3: Sequence Clustering

The `cluster_chains.py` script generates sequence clustering at 40% similarity for temporal train/validation splitting.

**Purpose:** Ensures validation data doesn't leak into training by clustering sequences and using cluster membership to define splits. The clustering respects temporal boundaries (e.g., `train_cutoff: "2020-05-01"` in config).

**Output:** `pdb_clusters` file containing cluster assignments used during training data loading.

**Sources:** [README.md:93]()

### Stage 4: MSA Path Indexing

The `add_msa_train_info.py` and `add_msa_val_info.py` scripts augment CSV indexes with MSA file paths.

**Function:** These scripts:
1. Read the base CSV index (e.g., `pdb_mmcif.csv`)
2. Locate corresponding MSA files in the MSA directory
3. Add MSA path column to the CSV
4. Output updated CSV (e.g., `pdb_mmcif_msa.csv`)

**Expected MSA Directory Structure:**
```
{alignment_dir}/{name}/a3m/{name}.a3m
```

**Sources:** [README.md:92](), [README.md:104-106]()

---

## Output File Structure

### NPZ Feature Files

NPZ files contain featurized protein structures as numpy arrays. The exact feature set depends on the processing script:

**PDB NPZ Contents:**
- Generated by `DataPipeline.process_mmcif()` [dataprep/unpack_mmcif.py:63]()
- Contains standard protein features from OpenFold data pipeline
- Stored in subdirectories: `{outdir}/{xx}/{pdb_id}_{chain}.npz`

**IDRome-o NPZ Contents:**
- Generated by `make_protein_features()` [dataprep/prep_idrome.py:170]()
- Key field: `all_atom_positions` with shape `[num_frames, num_res, num_atom_type, 3]`
- Contains ensemble information from all trajectory frames
- Stored flat: `{outdir}/{name}.npz`

### CSV Index Files

CSV indexes serve as metadata catalogs and training manifests:

| File | Description | Key Columns |
|------|-------------|-------------|
| `pdb_mmcif.csv` | Raw PDB chain catalog | name, release_date, seqres, resolution |
| `pdb_mmcif_msa.csv` | PDB training index with MSA paths | name, release_date, seqres, resolution, msa_path |
| `cameo2022_msa.csv` | PDB validation index | name, seqres, msa_path |
| `IDRome_DB-train-msa.csv` | IDRome-o training index | name, seqres, msa_path |
| `IDRome_DB-val-msa.csv` | IDRome-o validation index | name, seqres, msa_path |

All indexes use `name` as the primary key linking to NPZ files.

**Sources:** [dataprep/unpack_mmcif.py:35-36](), [README.md:92](), [README.md:106]()

### MSA Files

MSA files are stored in A3M format (compressed FASTA variant):

**Path Convention:** `{msa_dir}/{name}/a3m/{name}.a3m`

**Format:** A3M format with gap characters for alignment representation

**Sources:** [README.md:87]()

---

## Execution Order

The pipeline stages must be executed in dependency order. The following diagram shows the recommended execution sequence:

```mermaid
graph TD
    Start["START"]
    
    PDB1["1. Download PDB mmCIF from S3<br/>aws s3 sync"]
    PDB2["2. Extract gzip files<br/>gunzip *.gz"]
    PDB3["3. Run unpack_mmcif.py<br/>Produces: pdb_mmcif.csv + NPZ"]
    PDB4["4. Download OpenProteinSet<br/>aws s3 sync openfold"]
    PDB5["5. Run cluster_chains.py<br/>Produces: pdb_clusters"]
    
    IDP1["1. Download IDRome-o from Zenodo"]
    IDP2["2. Run prep_idrome.py<br/>for train and val splits<br/>Produces: NPZ files"]
    
    MSA1["1. Setup MSA databases<br/>UniRef30, ColabDB, PDB seqres"]
    MSA2["2. Generate MSAs<br/>make_msas.sh or mmseqs_query"]
    MSA3["3. Run add_msa_train_info.py<br/>Produces: *-msa.csv"]
    MSA4["4. Run add_msa_val_info.py<br/>Produces: *-msa.csv"]
    
    Ready["Training-Ready Dataset"]
    
    Start --> PDB1
    Start --> IDP1
    Start --> MSA1
    
    PDB1 --> PDB2
    PDB2 --> PDB3
    PDB3 --> PDB4
    PDB4 --> PDB5
    
    IDP1 --> IDP2
    
    MSA1 --> MSA2
    
    PDB3 --> MSA3
    IDP2 --> MSA3
    MSA2 --> MSA3
    
    PDB3 --> MSA4
    IDP2 --> MSA4
    MSA2 --> MSA4
    
    MSA3 --> Ready
    MSA4 --> Ready
    PDB5 --> Ready
```

**Critical Dependencies:**
1. `unpack_mmcif.py` must complete before `cluster_chains.py` (requires CSV index)
2. `prep_idrome.py` must complete before MSA indexing (requires NPZ files)
3. MSA generation must complete before MSA indexing (requires `.a3m` files)
4. All stages must complete before training configuration [README.md:119-162]()

**Sources:** [README.md:82-106]()

---

## Parallelization and Performance

Both primary processing scripts support parallel execution:

### Worker Configuration

```python
# unpack_mmcif.py
parser.add_argument('--num_workers', type=int, default=15)
```

```python
# prep_idrome.py  
parser.add_argument('--num_workers', type=int, default=1)
```

**Implementation:**
- Uses Python `multiprocessing.Pool` for parallel processing
- Each worker processes one file/chain independently
- Progress tracking via `tqdm` [dataprep/unpack_mmcif.py:29](), [dataprep/prep_idrome.py:193]()
- Single-threaded mode available for debugging (`num_workers=1`)

**Performance Considerations:**
- PDB processing: I/O-bound (reading mmCIF, writing NPZ)
- IDRome-o processing: CPU-bound (trajectory parsing, frame iteration)
- MSA generation: Network/compute-bound depending on method (ColabFold vs local MMseqs2)

**Sources:** [dataprep/unpack_mmcif.py:7](), [dataprep/prep_idrome.py:26](), [dataprep/unpack_mmcif.py:23-31](), [dataprep/prep_idrome.py:191-196]()

---

## Integration with Training Pipeline

The data preparation outputs directly feed into the training configuration [README.md:119-162](). Key configuration parameters that reference prepared data:

```python
"training": {
    # PDB paths
    "train_data_dir_pdb": "/path/to/pdb_mmcif_npz_dir",
    "val_data_dir_pdb": "/path/to/pdb_mmcif_npz_dir",
    "train_msa_dir_pdb": "/path/to/pdb_msa_dir",
    "val_msa_dir_pdb": "/path/to/cameo2022_msa_dir",
    
    # Chain CSV indexes
    "train_chains_pdb": "splits/pdb_mmcif_msa.csv",
    "valid_chains_pdb": "splits/cameo2022_msa.csv",
    
    # IDRome-o paths
    "train_data_dir_idp": "/path/to/IDRome_train_dir",
    "train_msa_dir_idp": "/path/to/IDRome_train_msa_dir", 
    "train_chains_idp": "splits/IDRome_DB-train-msa.csv",
    
    # Clustering
    "train_clusters": "/path/to/pdb_clusters",
    "train_cutoff": "2020-05-01",
    
    # Data mixing
    "dataset_prob_pdb": 0.3,
    "dataset_prob_idp": 0.7,
}
```

This configuration enables the probabilistic mixing strategy (30% PDB / 70% IDRome-o) and cluster-based temporal validation splitting used during training. For details on training configuration, see [Training Configuration](#5.1) and [Data Mixing Strategy](#5.2).

**Sources:** [README.md:119-162]()

---

## Error Handling and Validation

### Processing Failures

Both processing scripts implement try-catch error handling to skip problematic entries:

```python
# unpack_mmcif.py approach
if mmcif.mmcif_object is None:
    logging.info(f"Could not parse {name}. Skipping...")
    return []
```

```python
# prep_idrome.py approach
except Exception as e:
    logger.error(f'Could not process {name}. Error: {e}. Skipping.')
    pass
```

**Implications:**
- Failed entries are logged but don't halt the pipeline
- Final CSV indexes only contain successfully processed entries
- Downstream training handles missing entries gracefully

**Sources:** [dataprep/unpack_mmcif.py:48-50](), [dataprep/prep_idrome.py:180-182]()

### Data Validation

The `from_pdb_md_string()` function [dataprep/prep_idrome.py:69-141]() performs validation:
- Enforces single-model PDB structures [dataprep/prep_idrome.py:87-89]()
- Rejects insertion codes [dataprep/prep_idrome.py:103-106]()
- Skips residues with insufficient atom coverage [dataprep/prep_idrome.py:119-121]()
- Validates chain count against PDB format limits (max 62 chains) [dataprep/prep_idrome.py:63-66]()

**Sources:** [dataprep/prep_idrome.py:69-141]()

---

## Summary

The Data Preparation Pipeline is a multi-stage system that:
1. Downloads and extracts raw biological data from AWS S3 and Zenodo
2. Transforms mmCIF and trajectory files into standardized NPZ feature files
3. Generates and indexes multiple sequence alignments
4. Produces CSV manifests linking sequences to features and MSAs
5. Creates sequence clustering for temporal validation splitting

All outputs follow standardized naming conventions and directory structures, enabling seamless integration with the training pipeline's data loading system. The pipeline's modular design allows parallel execution and graceful handling of processing failures.

**Sources:** [README.md:77-107](), [dataprep/unpack_mmcif.py:1-73](), [dataprep/prep_idrome.py:1-201]()

---