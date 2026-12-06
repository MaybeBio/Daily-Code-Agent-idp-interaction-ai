

This page documents the coordinate-extraction layer of AFM-LIS: the small set of pure functions in `lis.py` that convert raw PDB and mmCIF text into the token-aligned coordinate arrays consumed by every downstream metric. The central design constraint is not "parse a structure" in the general sense — it is **emit exactly one coordinate per PAE matrix token, in file order**, so that a contact map built from coordinates stays index-for-index aligned with the PAE matrix produced by AlphaFold3-class models. Everything on this page follows from that invariant.

Sources: [lis.py](lis.py#L1347-L1354), [lis.py](lis.py#L1428-L1435)

## Architectural Position: From Bytes to Token-Aligned Coordinates

Parsing sits between the file I/O layer and the metric core. The I/O layer (`scan_files`, `read_fn`, `_decode_content`) transparently handles folders, zips, nested zips, and `.gz`/`.xz` compression, returning structure text as a decoded string — the parsers themselves are format-agnostic to compression. The parsing section proper is a family of six functions organized as two variants (Cb-representative and CA-representative) × two formats (PDB and mmCIF), each behind a tiny `fmt` dispatcher:

```mermaid
flowchart TD
    IO["File I/O layer<br/>read_fn + _decode_content<br/>(.gz / .xz / zip / tar.zstd)"] --> TXT["Structure text (str)"]

    TXT --> D1["parse_structure_coords<br/>(fmt dispatcher)"]
    D1 -->|'pdb'| P1["parse_pdb_coords<br/>fixed-column slicing"]
    D1 -->|'cif'| P2["parse_cif_coords<br/>atom_site column map"]
    P1 --> GAP["_fill_residue_gaps<br/>(opt-in, PDB only)"]

    TXT --> D2["parse_structure_ca_coords<br/>(fmt dispatcher)"]
    D2 -->|'pdb'| P3["parse_pdb_ca_coords"]
    D2 -->|'cif'| P4["parse_cif_ca_coords"]

    P1 --> CH1["get_chains_from_pdb"]
    P2 --> CH2["get_chains_from_cif"]
    TXT --> BF["parse_bfactors_per_residue"]

    P1 & P2 --> CM["compute_contact_map<br/>xyz array + has_p mask"]
    P3 & P4 --> PDQ["pDockQ2 CA interface"]
    BF --> PLDDT["compute_chain_plddt"]
```

Both `parse_structure_coords(text, fmt)` and `parse_structure_ca_coords(text, fmt)` are one-line dispatchers that route on a format string carried in every model tuple produced by model discovery, so the parser family never re-inspects file extensions.

Sources: [lis.py](lis.py#L1506-L1508), [lis.py](lis.py#L1619-L1621), [lis.py](lis.py#L88-L102), [lis.py](lis.py#L105-L118)

## The One-Representative-Atom Policy

For polymer residues the parsers never emit more than one coordinate per residue. Instead they apply a fixed atom-selection hierarchy that mirrors the physical quantity LIS measures — pseudo-atom distance at the interface. `CB` is preferred for protein residues because Cβ is the canonical pseudo-atom for residue-level contacts; glycine has no Cβ so its `CA` is accepted as fallback; nucleic residues use phosphate `P`, with the sugar `C4'` as a fallback for residues whose record order delivers C4' before P (the `key not in residues` guard makes the first-arriving atom win, which in standard PDB record order means P is kept):

| Molecule class | Accepted atom(s) | Fallback | `has_p` flag | Emission key |
|---|---|---|---|---|
| Standard protein residue | `CB` | `CA` (only `GLY`) | `False` | `chain:resnum` |
| Nucleic residue (`NUCLEIC_COMP`) | `P` | `C4'` | `True` | `chain:resnum` |
| Ion (`ION_NAMES`) | every HETATM atom | — | `False` | `ion:chain:i` |
| Glycan / ligand HETATM | every HETATM atom | — | `'P' in atom_name` | `het:chain:i` |
| Modified amino acid (CA parser only) | `CA` | NaN placeholder | `False` | `het:chain:i` |

The `has_p` boolean travels with each coordinate dict and is consumed later by `compute_contact_map`, which subtracts 4 Å from pairwise distances when either endpoint is phosphorus — compensating for the longer P–C distance versus Cβ–Cβ so a single contact cutoff works across protein–protein and nucleic contacts. Note also the empty-chain guard `line[21:22].strip() or 'A'`: chain-less records are attributed to chain `A` rather than dropped.

Sources: [lis.py](lis.py#L1388-L1395), [lis.py](lis.py#L1874-L1894), [lis.py](lis.py#L49-L56)

## Fixed-Column PDB Parsing

`parse_pdb_coords` is deliberately primitive: it reads the PDB format by numeric column slicing, exactly as the wwPDB specification defines it. Each `ATOM`/`HETATM` line is decomposed into atom name (columns 12–16), residue name (17–20), chain (21–22), residue number (22–26), and Cartesian coordinates (30–38 / 38–46 / 46–54). Two defensive gates frame the slice: lines shorter than 54 characters are skipped, and a `ValueError` from `float()` on any coordinate silently drops the record rather than poisoning the array. Because `ATOM` vs `HETATM` is decided by `line.startswith`, no other record types (TER, MODEL, HELIX, …) are ever touched.

The polymer path accumulates results into an `OrderedDict` keyed by `chain:resnum`, which gives free deduplication — alternate locations or duplicate records overwrite rather than append, preserving the one-token-per-residue invariant.

Sources: [lis.py](lis.py#L1351-L1397)

## Column-Name-Driven mmCIF Parsing

mmCIF is a self-describing format, so `parse_cif_coords` parses it in two phases. Phase one collects column names from `_atom_site.*` declaration lines until the `loop_` body begins; phase two reads data lines and resolves each field by name through a closure:

```python
def get_col(name, _parts=parts, _cols=col_names):
    idx = _cols.index(name) if name in _cols else -1
    return _parts[idx] if 0 <= idx < len(_parts) else ''
```

This makes the parser immune to column reordering across producers — it reads `label_atom_id`, `label_comp_id`, `label_asym_id`, `label_seq_id`, and `Cartn_x/y/z` wherever they happen to sit. Three robustness details deserve attention:

| Concern | Mechanism | Rationale |
|---|---|---|
| Quoted tokens | `_unquote_cif` strips one matched pair of surrounding `"`/`'` | Atom names like `C4'` carry an internal prime that must survive unescaping |
| Line-wrap anomalies | No strict column-count enforcement; the loop body is gated only on the first token being `ATOM`/`HETATM` | Boltz CIFs wrap the trailing `pdbx_PDB_model_num` field onto the next line for some atoms (18 fields + a lone `1`) |
| Column scope | `in_atom_site` turns off at `loop_`, `_`, or `#` markers | Prevents non-atom_site loops from leaking into the column map |

One asymmetry with the PDB parser: `parse_cif_coords` returns `list(residues.values())` directly and does **not** invoke the gap-filling pass — gap repair is a PDB-only concern because only ColabFold's PDB writer omits atoms for unresolved (`X`) residues.

Sources: [lis.py](lis.py#L1428-L1503), [lis.py](lis.py#L59-L63)

## HETATM Token Policy and PAE Alignment

The most consequential decision in this layer is how non-polymer records are tokenized. AlphaFold3 tokenizes every glycan and ligand **atom** individually, so its PAE matrix contains one row/column per HETATM atom. The parsers therefore emit **one coordinate per HETATM atom** — an ion contributes one token (`ion:chain:i`), a glycan monosaccharide contributes N tokens (`het:chain:i`). The module docstring states the failure mode this prevents explicitly: *otherwise every chain after a glycan loses its contact-based metrics (cLIS → iLIS, actifpTM)*, because a one-short coordinate array shifts all subsequent chain indices against the PAE matrix.

> [!TIP]
> When extending parsing for a new platform, resist the urge to collapse ligands to their centroid. The coordinate array's length — not its content — is the contract: it must equal the PAE matrix dimension exactly, and the PAE dimension is fixed by the platform's tokenizer (per-residue for polymers, per-atom for AF3 ligands).

The same token-per-atom logic reappears, deliberately duplicated, in the chain counters: `get_chains_from_cif` counts one token per ion atom (explicitly supporting multi-ion chains) and one token per non-ion HETATM atom, so chain boundary widths and coordinate lengths can never disagree.

Sources: [lis.py](lis.py#L1428-L1435), [lis.py](lis.py#L1372-L1380), [lis.py](lis.py#L1710-L1736)

## The CA-Only Variant for pDockQ2

The Cb-representative parsers serve LIS-family contact maps; `parse_structure_ca_coords` and its two backends serve a second consumer, pDockQ2, whose interface definition is CA-based (one CA per residue, P/C4' for nucleic). The interesting engineering is in the HETATM handling: to stay index-aligned with the Cb parser's per-atom tokens, the CA parsers emit **NaN-coordinate placeholders** for every non-protein HETATM atom — with one exception. A `CA` atom belonging to a modified amino acid (`MOD_AA` set: SEP, TPO, MSE, MLY, etc.) is a legitimate protein backbone atom arriving under a `HETATM` record, so it receives its real coordinate and its true residue number; all other HETATM atoms receive `float('nan')` in x, y, z. NaN is safe downstream: it propagates through distance computation without satisfying any contact cutoff, and B-factor lookups already skip missing keys.

Sources: [lis.py](lis.py#L1511-L1553), [lis.py](lis.py#L1556-L1616), [lis.py](lis.py#L51-L56)

## Gap Filling: Repairing Index Drift in PDB Files

A ColabFold PDB writes nothing at all for an unresolved `X` residue. Without compensation, the coordinate array is one element short from that point on, and every residue in every later chain is shifted against the PAE matrix. `_fill_residue_gaps` repairs this by collecting polymer residues per chain, spanning each chain's numbering range `[min, max]`, and inserting NaN placeholders for absent residue numbers — polymer coordinates first, then HETATM tokens, preserving relative order. Because "all polymer residues with no atoms" is indistinguishable from "unresolved residue" at parse time, the feature is opt-in via the `LIS_FILL_RESIDUE_GAPS=1` environment variable (read per-call so worker processes in the multiprocessing pool inherit the same setting), and off by default to preserve pre-2026-09-21 behavior.

Sources: [lis.py](lis.py#L1400-L1425)

## Chain Boundaries Derived From the Same Parser

Chain metadata (names, sizes, types) is not parsed independently — `get_chains_from_pdb` literally calls `parse_pdb_coords` and counts its output per chain. This is a self-consistency contract by construction: the sum of `sizes` always equals the coordinate array length, including ions, glycans, nucleic fallbacks, and gap-fill placeholders. An independently written chain counter would drift the moment any tokenization rule changed in one parser but not the other.

> [!TIP]
> If you modify atom-selection or HETATM tokenization in `parse_pdb_coords`/`parse_cif_coords`, chain widths update automatically because `get_chains_from_pdb`/`get_chains_from_cif` reuse the same emission logic — but you must audit `parse_bfactors_per_residue` separately, since its key scheme (`chain:resnum` vs `chain:idx`) is hand-mirrored rather than derived.

Chain *types* (`protein` / `dna` / `rna` / `ion` / `glycan`) are inferred from residue chemistry: a `P` or nucleic `C4'` atom marks the chain as `dna`/`rna` (decided by the `D` prefix on the comp_id), a protein `CA` marks `protein`, ion comp_ids mark `ion`, and remaining HETATM chains are typed `protein` if they contain a `CA` or a `MOD_AA`, else `glycan`. This typing feeds interface scoring rather than parsing itself, but it is produced in the same pass over the same lines.

Sources: [lis.py](lis.py#L1628-L1671), [lis.py](lis.py#L1674-L1742)

## B-Factors as pLDDT: The Parallel Token Scheme

`parse_bfactors_per_residue` applies the same molecular taxonomy to column 60–66 (`B_iso_or_equiv` in PDB, `B_iso_or_equiv` in CIF): protein residues key on `CA`, nucleic on `P` with `C4'` fallback, non-polymer HETATM tokens on a sequential per-chain index, and modified amino acids on their integer residue number. The result is a `{chain:resnum: bfactor}` dict that downstream code uses both for per-chain pLDDT averages (`compute_chain_plddt`) and for interface-restricted pLDDT variants. A final normalization heuristic rescales B-factors when the maximum observed value falls in `(0, 1.0]` — ESMFold2-native PDBs store pLDDT on a 0–1 scale while AlphaFold-family writers use 0–100 — multiplying every value by 100.

Sources: [lis.py](lis.py#L1754-L1857), [lis.py](lis.py#L1860-L1867)

## Comparison Summary: The Two Parsing Strategies

| Dimension | PDB path | mmCIF path |
|---|---|---|
| Field resolution | Fixed column offsets per wwPDB spec (`line[12:16]`, `line[30:38]`, …) | Name-driven `get_col` over `_atom_site` loop column map |
| Format robustness | `len(line) >= 54` + `float()` guards | First-token gate only; tolerant of Boltz's wrapped `pdbx_PDB_model_num` |
| Quote handling | Not applicable | `_unquote_cif` preserves internal primes (`C4'`) |
| Unresolved-residue repair | `_fill_residue_gaps` behind `LIS_FILL_RESIDUE_GAPS=1` | Not applied |
| Duplicate handling | `OrderedDict` overwrite on repeated keys | `OrderedDict` overwrite on repeated keys |
| Variants | Cb-based + CA-based | Cb-based + CA-based |

Both paths produce the identical output shape — a list of dicts with `chain`, `resnum`, `x`, `y`, `z`, `has_p` — which is the only interface the contact-map and interface metrics ever see. This output contract, together with the PAE matrix, is the input to the token-alignment and transform math covered next.

Sources: [lis.py](lis.py#L1351-L1503), [lis.py](lis.py#L1506-L1621)

## Where to Go Next

The coordinate arrays documented here are consumed in two places worth reading in sequence. [PAE-Coordinate Token Alignment](14-pae-coordinate-token-alignment) explains how coordinate counts are validated and reconciled against PAE dimensions — the natural continuation of the token-per-atom policy. [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math) then shows how the `xyz` + `has_p` output of `compute_contact_map` becomes the binary contact map and how the local-restriction transforms turn it into LIS, cLIS, and iLIS.