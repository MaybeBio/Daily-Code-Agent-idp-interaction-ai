# Dataset Utilities

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dataprep/npz_to_pdb.py](dataprep/npz_to_pdb.py)
- [dataprep/preprocess.py](dataprep/preprocess.py)
- [dataprep/split.py](dataprep/split.py)

</details>



## Purpose and Scope

This page documents helper scripts and utilities for data manipulation, format conversion, and dataset organization within the PepTron data preparation pipeline. These utilities support the processed outputs from PDB processing ([4.1](#4.1)), IDRome-o processing ([4.2](#4.2)), and MSA generation ([4.3](#4.3)) by providing tools for:

- Converting between NPZ and PDB file formats
- Splitting datasets into train/validation/test sets
- Reorganizing file structures for training pipelines

For information about the primary data processing workflows, see the respective dataset processing pages ([4.1](#4.1), [4.2](#4.2)). For training data configuration, see [5.2](#5.2).

---

## Utility Scripts Overview

The dataset utilities consist of three primary scripts located in the `dataprep/` directory:

| Script | Purpose | Key Function |
|--------|---------|--------------|
| `npz_to_pdb.py` | Format conversion | Convert NPZ structure files to standard PDB format |
| `split.py` | Dataset organization | Split NPZ files into train/val/test directories based on ID lists |
| `preprocess.py` | File reorganization | Random train/valid split of CIF files |

```mermaid
graph TD
    subgraph "Format Conversion"
        NPZ["NPZ Files<br/>(all_atom_positions,<br/>all_atom_mask, aatype)"]
        NPZtoPDB["npz_to_pdb()"]
        PDB["PDB Files<br/>(standard format)"]
    end
    
    subgraph "Dataset Splitting"
        NPZPool["Pool of NPZ Files"]
        ValIDs["val_split_file<br/>(ID list)"]
        TestIDs["test_split_file<br/>(ID list)"]
        SplitFunc["split_dataset()"]
        TrainDir["train/ directory"]
        ValDir["val/ directory"]
        TestDir["test/ directory"]
    end
    
    subgraph "File Reorganization"
        CIFPool["CIF Files<br/>(nested structure)"]
        Reorg["reorganize_files()"]
        TrainCIF["train/ CIF files"]
        ValidCIF["valid/ CIF files"]
    end
    
    NPZ --> NPZtoPDB
    NPZtoPDB --> PDB
    
    NPZPool --> SplitFunc
    ValIDs --> SplitFunc
    TestIDs --> SplitFunc
    SplitFunc --> TrainDir
    SplitFunc --> ValDir
    SplitFunc --> TestDir
    
    CIFPool --> Reorg
    Reorg --> TrainCIF
    Reorg --> ValidCIF
```

**Sources:** [dataprep/npz_to_pdb.py:1-172](), [dataprep/split.py:1-109](), [dataprep/preprocess.py:1-50]()

---

## Format Conversion: NPZ to PDB

### Purpose

The `npz_to_pdb.py` script converts protein structure data from the NPZ format (used internally by PepTron for efficient I/O) to standard PDB format for visualization and analysis with external tools.

### NPZ Structure Requirements

The script expects NPZ files with the following keys:

| Key | Shape | Description |
|-----|-------|-------------|
| `all_atom_positions` | `(N, 37, 3)` | Cartesian coordinates for all atoms |
| `all_atom_mask` | `(N, 37)` | Binary mask indicating atom presence |
| `aatype` or `sequence` | `(N, 21)` or `(N,)` | Residue type information (one-hot or indices) |
| `residue_index` | `(N,)` | Optional: residue numbering |
| `domain_name` | `(1,)` | Optional: structure identifier |
| `resolution` | `(1,)` | Optional: experimental resolution |

Where `N` is the number of residues and `37` represents the maximum number of atoms per residue in the standard representation.

### Atom Type Mapping

The converter uses predefined atom type mappings defined at [dataprep/npz_to_pdb.py:11-20]():

```mermaid
graph LR
    subgraph "ATOM_TYPES Indices"
        I0["0-3:<br/>Backbone"]
        I1["4-10:<br/>Common side chain"]
        I2["11-34:<br/>Extended side chain"]
        I3["35-36:<br/>Terminal/special"]
    end
    
    subgraph "PDB Atom Names"
        BB["N, CA, C, O"]
        SC1["CB, CG, CG1, CG2,<br/>OG, OG1, SG"]
        SC2["CD*, ND*, OD*, CE*,<br/>NE*, OE*, CZ*, NZ"]
        Term["OXT, SE"]
    end
    
    I0 --> BB
    I1 --> SC1
    I2 --> SC2
    I3 --> Term
```

**Sources:** [dataprep/npz_to_pdb.py:11-20]()

### Residue Type Resolution

The script supports two methods for determining residue types:

1. **One-hot encoded `aatype`**: [dataprep/npz_to_pdb.py:86-91]()
   - Uses `get_restypes_from_aatype()` function [dataprep/npz_to_pdb.py:44-46]()
   - Converts 21-dimensional one-hot vectors to three-letter codes via `RESTYPES` [dataprep/npz_to_pdb.py:24-30]()

2. **Direct `sequence` string**: [dataprep/npz_to_pdb.py:92-95]()
   - Uses `get_restypes_from_sequence()` function [dataprep/npz_to_pdb.py:48-50]()
   - Converts one-letter codes to three-letter codes via `ONE_TO_THREE` mapping [dataprep/npz_to_pdb.py:42]()

```mermaid
graph TD
    NPZFile["NPZ File"]
    CheckAAType{"'aatype' present?"}
    CheckSeq{"'sequence' present?"}
    OneHot["One-hot encoded<br/>(N, 21)"]
    Indices["Direct indices<br/>(N,)"]
    SeqStr["Sequence string"]
    
    GetFromAAType["get_restypes_from_aatype()"]
    GetFromSeq["get_restypes_from_sequence()"]
    
    RESTYPES["RESTYPES list<br/>(20 amino acids + UNK)"]
    OneToThree["ONE_TO_THREE dict<br/>(1-letter → 3-letter)"]
    
    ThreeLetterCodes["Three-letter residue codes"]
    
    NPZFile --> CheckAAType
    CheckAAType -->|Yes| OneHot
    CheckAAType -->|Yes| Indices
    CheckAAType -->|No| CheckSeq
    CheckSeq -->|Yes| SeqStr
    CheckSeq -->|No| Error["ValueError"]
    
    OneHot --> GetFromAAType
    Indices --> GetFromAAType
    GetFromAAType --> RESTYPES
    RESTYPES --> ThreeLetterCodes
    
    SeqStr --> GetFromSeq
    GetFromSeq --> OneToThree
    OneToThree --> ThreeLetterCodes
```

**Sources:** [dataprep/npz_to_pdb.py:44-50](), [dataprep/npz_to_pdb.py:86-97]()

### Conversion Function

The main conversion is performed by the `npz_to_pdb()` function [dataprep/npz_to_pdb.py:52-156]():

**Function Signature:**
```python
def npz_to_pdb(npz_path, output_path=None, chain_id="A")
```

**Parameters:**
- `npz_path`: Path to input NPZ file
- `output_path`: Optional output PDB path (defaults to input path with `.pdb` extension)
- `chain_id`: Chain identifier for PDB file (default: `"A"`)

**Conversion Process:**

1. **Load NPZ data** [dataprep/npz_to_pdb.py:75-76]()
2. **Extract atom positions and masks** [dataprep/npz_to_pdb.py:82-83]()
3. **Determine residue types** [dataprep/npz_to_pdb.py:86-97]()
4. **Generate or extract residue indices** [dataprep/npz_to_pdb.py:100-103]()
5. **Write PDB header** [dataprep/npz_to_pdb.py:107-117]()
6. **Write ATOM records** [dataprep/npz_to_pdb.py:119-150]()
   - Iterate through residues and atoms
   - Skip masked atoms (where `all_atom_mask[i, j] < 0.5`)
   - Format coordinates and atom names according to PDB specification
7. **Write END marker** [dataprep/npz_to_pdb.py:152-153]()

**Command-line Usage:**

```bash
python dataprep/npz_to_pdb.py <npz_file> [--output OUTPUT] [--chain CHAIN]
```

**Sources:** [dataprep/npz_to_pdb.py:52-172]()

---

## Dataset Splitting

### Split Script Overview

The `split.py` script [dataprep/split.py:1-109]() provides functionality to split a pool of NPZ structure files into train, validation, and test sets based on predefined ID lists. This is the primary method for creating structured dataset splits with explicit control over which structures go into each partition.

### Split Function

The core function is `split_dataset()` [dataprep/split.py:16-90]():

**Function Signature:**
```python
def split_dataset(
    target_dir: Path,
    output_dir: Path,
    val_split_file: Optional[Path] = None,
    test_split_file: Optional[Path] = None,
) -> tuple[list[str], list[str], list[str]]
```

**Parameters:**
- `target_dir`: Directory containing source NPZ files
- `output_dir`: Destination directory (will create `train/`, `val/`, `test/` subdirectories)
- `val_split_file`: Optional file containing validation set IDs (one per line)
- `test_split_file`: Optional file containing test set IDs (one per line)

**Returns:** Tuple of `(train_records, val_records, test_records)` containing the IDs assigned to each split

```mermaid
graph TD
    TargetDir["target_dir/<br/>*.npz files"]
    ValFile["val_split_file<br/>(text file with IDs)"]
    TestFile["test_split_file<br/>(text file with IDs)"]
    
    LoadIDs["load_ids_from_file()"]
    
    ValSet["val_ids set"]
    TestSet["test_ids set"]
    
    CheckOverlap{"IDs overlap?"}
    Warning["Print warning"]
    
    IterateFiles["Iterate NPZ files"]
    CheckTest{"ID in test_ids?"}
    CheckVal{"ID in val_ids?"}
    
    CopyTest["Copy to test/"]
    CopyVal["Copy to val/"]
    CopyTrain["Copy to train/"]
    
    Summary["Print split summary"]
    
    ValFile --> LoadIDs
    TestFile --> LoadIDs
    LoadIDs --> ValSet
    LoadIDs --> TestSet
    
    ValSet --> CheckOverlap
    TestSet --> CheckOverlap
    CheckOverlap -->|Yes| Warning
    CheckOverlap --> IterateFiles
    Warning --> IterateFiles
    
    TargetDir --> IterateFiles
    IterateFiles --> CheckTest
    CheckTest -->|Yes| CopyTest
    CheckTest -->|No| CheckVal
    CheckVal -->|Yes| CopyVal
    CheckVal -->|No| CopyTrain
    
    CopyTest --> Summary
    CopyVal --> Summary
    CopyTrain --> Summary
```

**Sources:** [dataprep/split.py:16-90]()

### ID Loading Helper

The `load_ids_from_file()` helper function [dataprep/split.py:8-13]() reads ID lists from text files:

**Implementation Details:**
- Reads one ID per line
- Converts all IDs to lowercase for case-insensitive matching
- Strips whitespace
- Returns a Python `set` for efficient lookup
- Returns empty set if file path is `None`

### Split Assignment Logic

The split assignment follows this priority order [dataprep/split.py:74-82]():

1. If structure ID (filename stem) is in `test_ids` → assign to test set
2. Else if structure ID is in `val_ids` → assign to validation set
3. Else → assign to training set (default)

**Overlap Detection:** The script checks for IDs present in both validation and test sets and prints a warning if found [dataprep/split.py:59-62](), but does not prevent the split from proceeding.

### Command-line Usage

```bash
python dataprep/split.py <target_dir> <output_dir> \
    [--val-split-file VAL_IDS.txt] \
    [--test-split-file TEST_IDS.txt]
```

**Example:**
```bash
python dataprep/split.py \
    /data/pdb_npz \
    /data/pdb_split \
    --val-split-file cameo2022_ids.txt \
    --test-split-file casp15_ids.txt
```

**Sources:** [dataprep/split.py:93-108]()

---

## File Reorganization

### Preprocess Script

The `preprocess.py` script [dataprep/preprocess.py:1-50]() provides a simpler alternative for creating train/validation splits using random sampling, primarily designed for CIF file organization.

### Reorganization Function

The `reorganize_files()` function [dataprep/preprocess.py:5-40]() performs random train/validation splitting:

**Function Signature:**
```python
def reorganize_files(source_dir, dest_dir, train_ratio=0.7)
```

**Parameters:**
- `source_dir`: Root directory containing CIF files (searched recursively)
- `dest_dir`: Destination directory (creates `train/` and `valid/` subdirectories)
- `train_ratio`: Fraction of files to assign to training set (default: 0.7)

**Process Flow:**

```mermaid
graph TD
    SourceDir["source_dir<br/>(nested CIF files)"]
    CollectFiles["os.walk() recursive search"]
    AllFiles["all_files list<br/>(.cif files)"]
    
    Shuffle["random.shuffle()"]
    CalcSplit["split_idx = len * train_ratio"]
    
    TrainFiles["train_files<br/>(first split_idx items)"]
    ValidFiles["valid_files<br/>(remaining items)"]
    
    CopyTrain["shutil.copy2() to train/"]
    CopyValid["shutil.copy2() to valid/"]
    
    Summary["Print statistics"]
    
    SourceDir --> CollectFiles
    CollectFiles --> AllFiles
    AllFiles --> Shuffle
    Shuffle --> CalcSplit
    CalcSplit --> TrainFiles
    CalcSplit --> ValidFiles
    
    TrainFiles --> CopyTrain
    ValidFiles --> CopyValid
    
    CopyTrain --> Summary
    CopyValid --> Summary
```

**Sources:** [dataprep/preprocess.py:5-40]()

### Implementation Details

1. **File Collection** [dataprep/preprocess.py:12-17]():
   - Uses `os.walk()` for recursive directory traversal
   - Filters for files ending with `.cif`
   - Collects full paths to all matching files

2. **Random Shuffling** [dataprep/preprocess.py:19-20]():
   - Applies in-place shuffle to file list
   - Can set random seed for reproducibility [dataprep/preprocess.py:48]()

3. **Split Calculation** [dataprep/preprocess.py:22-27]():
   - Computes split index as `int(len(all_files) * train_ratio)`
   - Partitions list at split index

4. **File Copying** [dataprep/preprocess.py:29-36]():
   - Uses `shutil.copy2()` to preserve metadata
   - Flattens directory structure (all files go to top level of train/valid)

### Usage Example

The script includes a hardcoded usage example [dataprep/preprocess.py:43-50]():

```python
source_directory = "/mnt/data/datasets/pdb_mmcif"
destination_directory = "/mnt/data/datasets/pdb_mmcif_full"
random.seed(42)  # For reproducibility
reorganize_files(source_directory, destination_directory)
```

**Note:** This script is designed for initial file organization and does not provide the fine-grained control of `split.py`. For production splits with specific validation/test sets, use `split.py` instead.

**Sources:** [dataprep/preprocess.py:1-50]()

---

## Utility Comparison

| Feature | `split.py` | `preprocess.py` |
|---------|------------|-----------------|
| **File Format** | NPZ | CIF |
| **Split Method** | ID list-based (deterministic) | Random sampling |
| **Split Types** | Train / Val / Test | Train / Valid |
| **Directory Structure** | Flat input → flat output | Nested input → flat output |
| **Use Case** | Production splits with explicit control | Quick random splits for experimentation |
| **Reproducibility** | Based on ID lists | Based on random seed |
| **Temporal Splits** | Supported (via ID lists) | Not supported |

**Sources:** [dataprep/split.py:1-109](), [dataprep/preprocess.py:1-50]()

---

## Integration with Data Pipeline

These utilities are typically used after the primary data processing stages:

```mermaid
graph LR
    subgraph "Primary Processing"
        UnpackMMCIF["unpack_mmcif.py"]
        PrepIDRome["prep_idrome.py"]
    end
    
    subgraph "Dataset Utilities"
        NPZFiles["NPZ structure files"]
        Split["split.py"]
        NPZtoPDB["npz_to_pdb.py"]
    end
    
    subgraph "Output Structure"
        TrainSet["train/ NPZ files"]
        ValSet["val/ NPZ files"]
        TestSet["test/ NPZ files"]
        PDBFiles["PDB files for visualization"]
    end
    
    UnpackMMCIF --> NPZFiles
    PrepIDRome --> NPZFiles
    
    NPZFiles --> Split
    NPZFiles --> NPZtoPDB
    
    Split --> TrainSet
    Split --> ValSet
    Split --> TestSet
    
    NPZtoPDB --> PDBFiles
```

**Typical Workflow:**

1. Process raw data using `unpack_mmcif.py` or `prep_idrome.py` (see [4.1](#4.1), [4.2](#4.2))
2. Generate cluster-based split IDs using `cluster_chains.py` for temporal validation (see [4.1](#4.1))
3. Apply `split.py` to organize NPZ files into train/val/test directories
4. Optionally convert samples to PDB format using `npz_to_pdb.py` for visualization

**Sources:** [dataprep/npz_to_pdb.py:1-172](), [dataprep/split.py:1-109](), [dataprep/preprocess.py:1-50]()

---