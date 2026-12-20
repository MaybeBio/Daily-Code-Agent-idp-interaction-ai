# IDRome-o Dataset Processing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [dataprep/add_msa_val_info.py](dataprep/add_msa_val_info.py)
- [dataprep/prep_idrome.py](dataprep/prep_idrome.py)

</details>



## Purpose and Scope

This document describes the processing pipeline for the IDRome-o dataset, which consists of predicted ensemble conformations for intrinsically disordered protein (IDP) sequences. The IDRome-o dataset complements the structured protein data from PDB by providing training examples of proteins with high disorder content.

For information about PDB dataset processing, see [PDB Dataset Processing](#4.1). For details on MSA generation procedures, see [Multiple Sequence Alignment (MSA) Generation](#4.3).

**Sources:** [README.md:96-106]()

---

## Dataset Overview

The IDRome-o dataset contains predicted ensemble trajectories for sequences sourced from the [IDRome database](https://github.com/KULL-Centre/_2023_Tesei_IDRome). These ensembles were generated using the [IDP-o tool](https://github.com/PeptoneLtd/IDP-o), which specializes in modeling intrinsically disordered proteins.

The dataset is split into two subsets:
- **Training split**: `splits/IDRome_DB-train.csv`
- **Validation split**: `splits/IDRome_DB-val.csv`

The full IDRome-o dataset is available for download from [Zenodo](https://zenodo.org/records/17306061).

**Sources:** [README.md:96-99]()

---

## Input Data Format

### Ensemble Files

IDRome-o ensemble predictions are stored as molecular dynamics trajectories with the following structure:

| File Type | Extension | Description |
|-----------|-----------|-------------|
| Topology | `.pdb` | Reference structure defining atom connectivity |
| Trajectory | `.xtc` | Compressed trajectory containing multiple conformations |

Each protein entry consists of a pair of files:
- `{name}.pdb` - Topology file
- `{name}.xtc` - Trajectory file with ensemble conformations

**Sources:** [dataprep/prep_idrome.py:154-158]()

---

## Processing Pipeline

### Pipeline Stages

```mermaid
graph TD
    Input1["IDRome-o Dataset<br/>(Zenodo)"]
    Input2["Split CSVs<br/>splits/IDRome_DB-*.csv"]
    Input3["MSA Directory<br/>.a3m files"]
    
    Stage1["prep_idrome.py<br/>Trajectory Processing"]
    Stage2["add_msa_train_info.py<br/>add_msa_val_info.py<br/>MSA Indexing"]
    Stage3["MSA Generation<br/>ColabFold/MMseqs2"]
    
    Output1["NPZ Files<br/>{outdir}/{name}.npz"]
    Output2["IDRome_DB-train-msa.csv<br/>IDRome_DB-val-msa.csv"]
    Output3["MSA Files<br/>.a3m format"]
    
    Input1 --> Stage1
    Input2 --> Stage1
    Stage1 --> Output1
    
    Output1 --> Stage2
    Input3 --> Stage2
    Stage2 --> Output2
    
    Output2 --> Stage3
    Stage3 --> Output3
```

**Pipeline Execution Steps:**

1. **Download Dataset**: Retrieve IDRome-o trajectories from Zenodo
2. **Process Trajectories**: Convert `.xtc` trajectories to `.npz` format using `prep_idrome.py`
3. **Index MSAs**: Add MSA lookup information using `add_msa_train_info.py` and `add_msa_val_info.py`
4. **Generate MSAs**: Create multiple sequence alignments for all entries

**Sources:** [README.md:100-106]()

---

## Trajectory Processing Script

### prep_idrome.py Command-Line Interface

```mermaid
graph LR
    Args["Command-Line Arguments"]
    
    split["--split<br/>CSV with protein names"]
    ensembles["--ensembles_dir<br/>Directory with .pdb/.xtc"]
    outdir["--outdir<br/>Output directory"]
    workers["--num_workers<br/>Parallel processes"]
    
    Script["prep_idrome.py<br/>Main Processing"]
    
    Args --> split
    Args --> ensembles
    Args --> outdir
    Args --> workers
    
    split --> Script
    ensembles --> Script
    outdir --> Script
    workers --> Script
```

### Command Syntax

```bash
python -m dataprep.prep_idrome \
    --split splits/IDRome_DB-train.csv \
    --ensembles_dir /path/to/IDRome_ensembles \
    --outdir /path/to/output \
    --num_workers 8
```

### Arguments

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--split` | str | `splits/IDRome_DB-val.csv` | CSV file containing protein names |
| `--ensembles_dir` | str | Required | Directory with `.pdb` and `.xtc` files |
| `--outdir` | str | `./IDRome_DB-clustered-val` | Output directory for `.npz` files |
| `--num_workers` | int | 1 | Number of parallel worker processes |

**Sources:** [dataprep/prep_idrome.py:18-27]()

---

## Data Processing Implementation

### Protein Data Structure

The script uses a `Protein` dataclass to represent protein structures with the following fields:

```mermaid
classDiagram
    class Protein {
        +ndarray atom_positions
        +ndarray aatype
        +ndarray atom_mask
        +ndarray residue_index
        +ndarray chain_index
        +ndarray b_factors
        +__post_init__()
    }
    
    class Dimensions {
        atom_positions: [num_res, num_atom_type, 3]
        aatype: [num_res]
        atom_mask: [num_res, num_atom_type]
        residue_index: [num_res]
        chain_index: [num_res]
        b_factors: [num_res, num_atom_type]
    }
    
    Protein --> Dimensions
```

| Field | Shape | Type | Description |
|-------|-------|------|-------------|
| `atom_positions` | `[num_res, num_atom_type, 3]` | float32 | Cartesian coordinates in angstroms |
| `aatype` | `[num_res]` | int32 | Amino acid type (0-20, where 20 is 'X') |
| `atom_mask` | `[num_res, num_atom_type]` | float32 | Binary mask for atom presence (1.0 or 0.0) |
| `residue_index` | `[num_res]` | int32 | PDB residue index (not necessarily continuous) |
| `chain_index` | `[num_res]` | int32 | 0-indexed chain identifier |
| `b_factors` | `[num_res, num_atom_type]` | float32 | Temperature factors in sq. angstroms |

**Sources:** [dataprep/prep_idrome.py:34-67]()

### Processing Workflow

```mermaid
graph TD
    Start["do_job(name)"]
    
    Load["Load Trajectory<br/>mdtraj.load(xtc, top=pdb)"]
    TempFile["Create Temp PDB<br/>tempfile.mkstemp()"]
    
    LoopStart["For each frame i"]
    SavePDB["Save frame to temp<br/>traj[i].save_pdb()"]
    Parse["Parse PDB string<br/>from_pdb_md_string()"]
    Extract["Extract features<br/>make_protein_features()"]
    Stack["Append positions<br/>positions_stacked"]
    LoopEnd["Next frame"]
    
    Combine["Stack all positions<br/>np.stack()"]
    Save["Save NPZ<br/>np.savez_compressed()"]
    Cleanup["Remove temp file<br/>os.unlink()"]
    
    Start --> Load
    Load --> TempFile
    TempFile --> LoopStart
    LoopStart --> SavePDB
    SavePDB --> Parse
    Parse --> Extract
    Extract --> Stack
    Stack --> LoopEnd
    LoopEnd --> LoopStart
    LoopEnd --> Combine
    Combine --> Save
    Save --> Cleanup
```

**Processing Steps:**

1. **Load Trajectory**: Read `.xtc` file with topology from `.pdb` file using MDTraj [dataprep/prep_idrome.py:158]()
2. **Iterate Frames**: Process each conformation in the ensemble [dataprep/prep_idrome.py:165]()
3. **Save to Temp File**: Write frame to temporary PDB file [dataprep/prep_idrome.py:166]()
4. **Parse PDB**: Convert PDB string to `Protein` object using `from_pdb_md_string()` [dataprep/prep_idrome.py:169]()
5. **Extract Features**: Generate OpenFold-compatible features using `make_protein_features()` [dataprep/prep_idrome.py:170]()
6. **Stack Positions**: Accumulate atom positions from all frames [dataprep/prep_idrome.py:171]()
7. **Combine and Save**: Stack all positions and save as compressed NPZ [dataprep/prep_idrome.py:174-177]()

**Sources:** [dataprep/prep_idrome.py:148-183]()

### PDB Parsing Function

The `from_pdb_md_string()` function converts PDB format strings to `Protein` objects:

**Key Features:**
- Parses single-model PDB structures [dataprep/prep_idrome.py:86-90]()
- Converts non-standard residues to 'X' (unknown) [dataprep/prep_idrome.py:107-109]()
- Ignores non-standard atoms [dataprep/prep_idrome.py:114-115]()
- Skips residues with no known atom positions [dataprep/prep_idrome.py:119-121]()
- Maps chain IDs to integer indices [dataprep/prep_idrome.py:130-132]()

**Constraints:**
- Only single-model PDB files are supported [dataprep/prep_idrome.py:87-89]()
- Insertion codes are not supported [dataprep/prep_idrome.py:103-106]()
- Maximum 62 chains (limited by PDB format) [dataprep/prep_idrome.py:30-31]()

**Sources:** [dataprep/prep_idrome.py:69-141]()

---

## Output Format

### NPZ File Structure

Each processed protein produces a compressed NumPy archive (`.npz`) with the following arrays:

| Key | Shape | Description |
|-----|-------|-------------|
| `all_atom_positions` | `[num_frames, num_res, num_atom_type, 3]` | Stacked atom positions from all ensemble members |
| `aatype` | `[num_res]` | Amino acid sequence encoding |
| `atom_mask` | `[num_res, num_atom_type]` | Atom presence mask |
| `residue_index` | `[num_res]` | PDB residue numbering |
| `chain_index` | `[num_res]` | Chain identifiers |
| `b_factors` | `[num_res, num_atom_type]` | Temperature factors |

**Note:** The first dimension of `all_atom_positions` contains all conformations from the ensemble, allowing the model to learn from the distribution of disordered protein structures.

**Sources:** [dataprep/prep_idrome.py:174-177]()

---

## MSA Indexing

### add_msa_val_info.py Workflow

```mermaid
graph TD
    LoadMSA["Load MSA Directory<br/>os.listdir(align_dir)"]
    ExtractQuery["Extract MSA Queries<br/>Parse .a3m files"]
    LoadCSV["Load Input CSV<br/>pd.read_csv()"]
    
    Match["Match Sequences to MSAs<br/>Group by seqres"]
    CheckSeq["Verify sequence match<br/>seqres == msa_query"]
    AddID["Add msa_id column"]
    
    Filter["Filter rows with MSAs<br/>~df.msa_id.isnull()"]
    Save["Save Output CSV<br/>to_csv()"]
    
    LoadMSA --> ExtractQuery
    ExtractQuery --> LoadCSV
    LoadCSV --> Match
    Match --> CheckSeq
    CheckSeq --> AddID
    AddID --> Filter
    Filter --> Save
```

### Command Syntax

```bash
python -m dataprep.add_msa_val_info \
    --align_dir /path/to/msa_directory \
    --incsv IDRome_DB-val.csv \
    --outcsv IDRome_DB-val-msa.csv
```

### Arguments

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `--align_dir` | str | Required | Directory containing MSA files |
| `--incsv` | str | `pdb_chains.csv` | Input CSV with protein information |
| `--outcsv` | str | `pdb_chains_msa.csv` | Output CSV with MSA lookup |

**Sources:** [dataprep/add_msa_val_info.py:6-10]()

### MSA File Structure

The script expects MSA files to be organized as:
```
{align_dir}/{pdb_id}/a3m/{pdb_id}.a3m
```

Each `.a3m` file follows the A3M format:
- First line: Header for query sequence
- Second line: Query sequence [dataprep/add_msa_val_info.py:22-24]()
- Subsequent lines: Aligned sequences

**Sources:** [dataprep/add_msa_val_info.py:16-24]()

### Matching Logic

The script performs sequence-to-MSA matching with the following logic:

1. **Group by Sequence**: Proteins with identical sequences are grouped together [dataprep/add_msa_val_info.py:33]()
2. **Find MSA Files**: Search for MSA files matching protein names [dataprep/add_msa_val_info.py:35-38]()
3. **Verify Sequence Match**: Confirm that the query sequence in the MSA matches the protein sequence [dataprep/add_msa_val_info.py:41-42]()
4. **Handle Multiple Matches**: If multiple MSA files exist for the same sequence, verify each one [dataprep/add_msa_val_info.py:45-52]()
5. **Add MSA ID**: Assign the matching MSA ID to all proteins with that sequence [dataprep/add_msa_val_info.py:42, 49]()

**Output:** Only proteins with successfully matched MSAs are included in the output CSV [dataprep/add_msa_val_info.py:55]()

**Sources:** [dataprep/add_msa_val_info.py:28-56]()

---

## Multiprocessing Support

The trajectory processing supports parallel execution to accelerate large-scale data preparation:

```mermaid
graph LR
    Main["main() function"]
    
    Jobs["Create job list<br/>df.index"]
    
    Pool["Multiprocessing Pool<br/>Pool(num_workers)"]
    Map["p.imap(do_job, jobs)"]
    
    SingleThread["Single-threaded map<br/>map(do_job, jobs)"]
    
    Progress["Progress Bar<br/>tqdm.tqdm()"]
    
    Main --> Jobs
    Jobs --> Pool
    Jobs --> SingleThread
    
    Pool --> Map
    Map --> Progress
    SingleThread --> Progress
```

### Implementation Details

**Multi-worker Mode** (`num_workers > 1`):
- Uses `multiprocessing.Pool` for parallel execution [dataprep/prep_idrome.py:192]()
- Applies `Pool.imap()` for memory-efficient iteration [dataprep/prep_idrome.py:193]()
- Progress tracked with `tqdm` [dataprep/prep_idrome.py:193]()

**Single-worker Mode** (`num_workers = 1`):
- Uses simple `map()` for easier debugging [dataprep/prep_idrome.py:196]()
- No process overhead, better for error tracing

**Sources:** [dataprep/prep_idrome.py:185-200]()

---

## Error Handling

The processing pipeline includes robust error handling to ensure partial failures don't halt the entire batch:

```python
try:
    # Processing logic
    traj = mdtraj.load(traj_path, top=top_path)
    # ... process frames ...
    np.savez_compressed(f"{args.outdir}/{name}.npz", **pdb_feats)
except Exception as e:
    logger.error(f'Could not process {name}. Error: {e}. Skipping.')
    pass
```

**Behavior:**
- Individual protein failures are logged but don't stop the batch [dataprep/prep_idrome.py:181-182]()
- Successfully processed proteins are saved to disk
- Failed proteins are skipped with error messages

**Sources:** [dataprep/prep_idrome.py:180-182]()

---

## Integration with Training Pipeline

The processed IDRome-o data integrates into the training pipeline through the configuration system:

| Configuration Key | Description |
|------------------|-------------|
| `train_data_dir_idp` | Directory containing processed IDRome NPZ files |
| `train_msa_dir_idp` | Directory containing MSA files for IDRome sequences |
| `train_chains_idp` | CSV file: `splits/IDRome_DB-train-msa.csv` |
| `dataset_prob_idp` | Sampling probability (default: 0.7 for 70% IDP data) |

The mixed training strategy samples from IDRome-o with 70% probability and PDB with 30% probability, allowing the model to learn from both structured and disordered protein conformations.

For complete training configuration details, see [Training Configuration](#5.1).

**Sources:** [README.md:149-156]()

---