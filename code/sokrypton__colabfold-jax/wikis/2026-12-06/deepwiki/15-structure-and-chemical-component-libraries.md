# Structure and Chemical Component Libraries

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/alphafold3/common/safe_pickle.py](src/alphafold3/common/safe_pickle.py)
- [src/alphafold3/constants/ccd_fetch.py](src/alphafold3/constants/ccd_fetch.py)
- [src/alphafold3/constants/chemical_component_sets.py](src/alphafold3/constants/chemical_component_sets.py)
- [src/alphafold3/constants/chemical_components.py](src/alphafold3/constants/chemical_components.py)
- [src/alphafold3/constants/converters/ccd_pickle_gen.py](src/alphafold3/constants/converters/ccd_pickle_gen.py)
- [src/alphafold3/constants/converters/chemical_component_sets_gen.py](src/alphafold3/constants/converters/chemical_component_sets_gen.py)
- [src/alphafold3/constants/side_chains.py](src/alphafold3/constants/side_chains.py)
- [src/alphafold3/parsers/cpp/cif_dict.pyi](src/alphafold3/parsers/cpp/cif_dict.pyi)
- [src/alphafold3/parsers/cpp/cif_dict_lib.cc](src/alphafold3/parsers/cpp/cif_dict_lib.cc)
- [src/alphafold3/parsers/cpp/cif_dict_pybind.cc](src/alphafold3/parsers/cpp/cif_dict_pybind.cc)
- [src/alphafold3/structure/__init__.py](src/alphafold3/structure/__init__.py)
- [src/alphafold3/structure/chemical_components.py](src/alphafold3/structure/chemical_components.py)
- [src/alphafold3/structure/cpp/mmcif_utils.pyi](src/alphafold3/structure/cpp/mmcif_utils.pyi)
- [src/alphafold3/structure/cpp/mmcif_utils_pybind.cc](src/alphafold3/structure/cpp/mmcif_utils_pybind.cc)
- [src/alphafold3/structure/cpp/string_array.pyi](src/alphafold3/structure/cpp/string_array.pyi)
- [src/alphafold3/structure/parsing.py](src/alphafold3/structure/parsing.py)
- [src/alphafold3/structure/table.py](src/alphafold3/structure/table.py)

</details>



The `structure/` package and `constants/` package manage structural coordinate ingestion, Chemical Components Dictionary (CCD) lookup, high-performance mmCIF parsing via C++ extensions, and lightweight tabular abstractions (`Table`) used across `colabfold-jax`. This page details the implementation of file parsers, indexing mechanics for memory-efficient CCD lookups, atomic/bond data structures, and spatial table representations.

---

## 1. C++ mmCIF Parsers and Bindings

Parsing large mmCIF files (such as entire PDB structures or the 518 MB RCSB components dictionary) is performance-critical. The codebase implements a high-performance C++ parser exposed to Python via `pybind11` [src/alphafold3/parsers/cpp/cif_dict_pybind.cc:44-50]().

### Tokenisation and Line Splitting

The parser reads raw CIF files or byte strings, splitting lines and handling quoted tokens and multi-line semicolon-delimited values according to the CIF v1.1 specification. 

- `SplitLineInline`: Scans line buffers, skips whitespace and comments (`#`), identifies single/double-quoted tokens correctly, and handles non-quoted string tokens [src/alphafold3/parsers/cpp/cif_dict_lib.cc:56-114]().
- `TokenizeInternal`: Processes files line by line, handling multi-line strings starting with `;` and accumulating heap-allocated string views [src/alphafold3/parsers/cpp/cif_dict_lib.cc:120-163]().

```mermaid
graph TD
    A["RawCIFString"] --> B["TokenizeInternal"]
    B --> C["SplitLineInline"]
    C --> D["HeapStrings / StringViews"]
    D --> E["CifDict"]
    
    subC["Code Entities"]
    subC --> F["src/alphafold3/parsers/cpp/cif_dict_lib.cc"]
    subC --> G["src/alphafold3/parsers/cpp/cif_dict_pybind.cc"]

    style A fill:none,stroke:#000,stroke-width:2px
    style E fill:none,stroke:#000,stroke-width:2px
```
**Figure 1:** mmCIF string tokenization flow bridging raw text input to `CifDict` objects.

Sources: `[src/alphafold3/parsers/cpp/cif_dict_lib.cc:56-163]()`, `[src/alphafold3/parsers/cpp/cif_dict_pybind.cc:44-50]()`

### Python Integration via `CifDict`

The Python stub `src/alphafold3/parsers/cpp/cif_dict.pyi` defines the `CifDict` interface, which maps loop categories and columns to efficient container views and allows direct casting to NumPy arrays via `get_array(key, dtype, gather)` [src/alphafold3/parsers/cpp/cif_dict.pyi:26-116](). The C++ bindings support fast gathers using NumPy index arrays or slices without Python-side intermediate loops [src/alphafold3/parsers/cpp/cif_dict_pybind.cc:104-184]().

Sources: `[src/alphafold3/parsers/cpp/cif_dict.pyi:26-116]()`, `[src/alphafold3/parsers/cpp/cif_dict_pybind.cc:104-184]()`

---

## 2. Chemical Components Dictionary (CCD) Constants and Indexing

The Chemical Components Dictionary (CCD) contains standard residues, modified residues, and ligands. Loading the entire 500MB+ dictionary into memory for every prediction is memory-prohibitive, especially since a single fold only references a few dozen components.

### Indexed Lazy Loading (`Ccd` and `_IndexedCcd`)

To avoid loading all ~51,275 components into memory, `colabfold-jax` employs an indexed zlib-compressed marshal store [src/alphafold3/constants/chemical_components.py:41-44]().

```mermaid
graph TD
    A["Ccd.__getitem__"] --> B["_IndexedCcd"]
    B --> C["_read_index"]
    C --> D["constants/converters/ccd.pickle.index"]
    D --> E["os.pread (Offset & Length)"]
    E --> F["zlib.decompress & marshal.loads"]
    F --> G["Component Mapping Dict"]

    subC["Code Entities"]
    subC --> H["src/alphafold3/constants/chemical_components.py"]

    style A fill:none,stroke:#000,stroke-width:2px
    style G fill:none,stroke:#000,stroke-width:2px
```
**Figure 2:** Lazy loading mechanism for individual chemical components via `.index` byte offsets.

- `write_ccd_index`: Serializes each component entry as a zlib-compressed marshal blob, writing offsets and an 8-byte trailing footer [src/alphafold3/constants/chemical_components.py:59-74]().
- `_IndexedCcd`: Inherits from `Mapping` and uses `os.pread` to fetch and deserialize individual components on demand [src/alphafold3/constants/chemical_components.py:76-100]().
- `Ccd`: Wraps either the cached indexed dictionary or a user-provided overlay CIF parsed via `cif_dict.parse_multi_data_cif` [src/alphafold3/constants/chemical_components.py:140-192]().

Sources: `[src/alphafold3/constants/chemical_components.py:41-192]()`

### Dynamic CCD Fetching (`ccd_fetch.py`)

When running locally or avoiding pre-built monolithic pickling, `ccd_fetch.py` extracts required component codes from input objects via `codes_for_input()` and fetches them concurrently from RCSB [src/alphafold3/constants/ccd_fetch.py:48-83]().

```python
# Example snippet: gathering codes for a fold input and fetching CIFs concurrently
codes = codes_for_input(fold_input, extra=['ATP'])
cifs = fetch_cifs(codes, max_workers=16)
```

Sources: `[src/alphafold3/constants/ccd_fetch.py:48-83]()`

---

## 3. Structure Package and Chemical Components Data

The `structure/` package translates parsed mmCIF records into structured Python dataclasses representing atomic coordinates, residues, chains, and bonds.

### Chemical Component Entries (`ChemCompEntry`, `ChemCompAtom`, `ChemCompBond`)

Defined in `src/alphafold3/structure/chemical_components.py`, these dataclasses mirror standard mmCIF dictionary categories:

- `ChemCompAtom`: Represents `_chem_comp_atom` fields, including ideal coordinates (`model_ideal_x`, `y`, `z`), charge, and leaving atom flags [src/alphafold3/structure/chemical_components.py:52-74]().
- `ChemCompBond`: Represents `_chem_comp_bond` fields, including bond order, aromaticity flags, and stereochemistry [src/alphafold3/structure/chemical_components.py:77-95]().
- `ChemCompEntry`: Aggregates atom maps, bond lists, and optional RDKit molecular objects constructed from SMILES strings via `rd_chem.MolFromSmiles()` [src/alphafold3/structure/chemical_components.py:98-137]().

Sources: `[src/alphafold3/structure/chemical_components.py:52-137]()`

### Structure Parsing and Bond Lookup

`src/alphafold3/structure/parsing.py` coordinates multi-model parsing, chain type detection, and bond construction [src/alphafold3/structure/parsing.py:20-40](). `_create_bond_lookup` builds fast index maps linking bonded atom pairs across chain and residue indices [src/alphafold3/structure/parsing.py:79-100]().

Sources: `[src/alphafold3/structure/parsing.py:20-100]()`

---

## 4. Table Architecture and DataFrames (`Table`)

To store atomic, residue, and chain attributes efficiently without heavy pandas overhead, `src/alphafold3/structure/table.py` defines a lightweight `Table` dataclass backed by immutable NumPy arrays [src/alphafold3/structure/table.py:20-72]().

| Attribute / Property | Type | Description |
| :--- | :--- | :--- |
| `key` | `np.ndarray` | Integer primary key uniquely identifying each row (non-negative). |
| `index_by_key` | `np.ndarray` | Cached lookup mapping key values back to array indices (`self.key[index_by_key[k]] == k`) [src/alphafold3/structure/table.py:101-112]() |
| `columns` | `tuple[str, ...]` | Tuple of all column names derived from dataclass fields [src/alphafold3/structure/table.py:114-116]() |
| `size` | `int` | Number of rows in the table [src/alphafold3/structure/table.py:124-126]() |

All columns and primary keys have their `.flags.writeable` attributes set to `False` in `__post_init__` to guarantee immutability [src/alphafold3/structure/table.py:76-89](). Slicing operations (`apply_array`, `apply_index`) return new table views with updated column arrays [src/alphafold3/structure/table.py:136-154]().

Sources: `[src/alphafold3/structure/table.py:20-154]()`

---

## 5. Side Chains and Chi Angles

Side-chain torsion angles ($\chi_1, \chi_2, \chi_3, \chi_4$) are defined in `src/alphafold3/constants/side_chains.py` [src/alphafold3/constants/side_chains.py:20-27]().

- `CHI_ANGLES_ATOMS`: Maps amino acid residue names to sequences of 4-atom tuples defining each dihedral angle [src/alphafold3/constants/side_chains.py:28-72]().
- `CHI_GROUPS_FOR_ATOM`: Reverse-mapping from `(residue_name, atom_name)` pairs to their corresponding chi group index and atom index [src/alphafold3/constants/side_chains.py:74-86]().
- `CHI_ANGLES_MASK`: Binary mask matrix indicating valid chi angles for each standard amino acid type [src/alphafold3/constants/side_chains.py:97-120]().

Sources: `[src/alphafold3/constants/side_chains.py:20-120]()`

---