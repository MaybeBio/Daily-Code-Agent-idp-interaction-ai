

This page documents the `HyresBuilder.GenPsf` module — the component that converts a coarse-grained (CG) PDB structure into a CHARMM-style PSF topology file ready for OpenMM. It covers the molecule-type detection rules, the deterministic four-character segment ID scheme, the three generation paths (`genpsf`, `custom_genpsf`, `custom_genpsf_fast`), and the command-line interface. Everything here is grounded in the actual implementation, not the aspirational docstrings alone.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L1-L19)

## Role in the Structure-Building Pipeline

PSF generation is the **bridge between structure building and simulation setup**. Upstream builders ([Peptide Building from Sequence](9-peptide-building-from-sequence), [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder), [All-Atom to CG Conversion](11-all-atom-to-cg-conversion)) produce a single mixed CG PDB containing proteins, RNA, DNA, ions, and metabolites side by side. `GenPsf` consumes that file, partitions it into chemically typed chains, registers each chain with `psfgen` under the correct bundled force-field topology, and emits one PSF. That PSF/PDB pair is then what the system setup pipeline ([System Setup Pipeline](19-system-setup-pipeline)) loads into OpenMM.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L1-L19), [utils.py](HyresBuilder/utils.py#L20-L42), [create_psf.py](examples/create_psf.py#L1-L4)

The following flowchart traces the complete data flow. Read it left-to-right: every box after the input PDB corresponds to a named function inside `GenPsf.py`.

```mermaid
flowchart LR
    A["CG structures<br/>(Convert2CG / PeptideBuilder / iConBuilder)"] --> B["Single mixed CG PDB"]
    B --> C["split_chains<br/>split key = (chain ID, seg ID)"]
    C --> D["get_type(resname)<br/>molecule type detection"]
    D --> E["Per-chain temp PDBs<br/>psfgentmp_*.pdb"]
    E --> F["psfgen: load 5 topologies<br/>via utils.load_ff"]
    F --> G["add_segment<br/>segid = prefix + counter"]
    G --> H{"terminal != 'neutral'?"}
    H -->|yes| I["set_terminus<br/>protein segments only"]
    H -->|no| J["write_psf"]
    I --> J
    J --> K["OpenMM system setup<br/>(utils.setup)"]
```

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L11-L19), [GenPsf.py](HyresBuilder/GenPsf.py#L413-L452)

The minimal user-facing API is a single call, as shown in the repository's canonical example:

```python
from HyresBuilder import GenPsf
GenPsf.genpsf("input_pdb", "output_psf", terminal="neutral")
```

Sources: [create_psf.py](examples/create_psf.py#L1-L4)

## The Segment ID Convention

Every segment receives a **four-character ID: a single type prefix plus a three-character counter**. The prefix encodes the molecule class and the counter is scoped *per molecule type* — so `P001`, `P002`… and `R001`, `R002`… increment independently, and each counter restarts at 1 for every `genpsf` invocation (`counts = {'P': 1, 'R': 1, ...}`). This numbering is what downstream tools use to select chains by segment.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L21-L39), [GenPsf.py](HyresBuilder/GenPsf.py#L431-L440)

| Prefix | Molecule class | Example IDs |
|---|---|---|
| `P` | Protein | P001, P002, … |
| `R` | RNA | R001, R002, … |
| `D` | DNA | D001, D002, … |
| `I` | Mg²⁺, Ca²⁺ ions | I001, I002, … |
| `S` | PolyP, PEG polymers | S001, S002, … |
| `AGs` | Antibiotics | AGs001, AGs002, … |
| `M` | Metabolites | M001, M002, … |

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L21-L39), [GenPsf.py](HyresBuilder/GenPsf.py#L319)

### The `encode_segid` Counter Encoding

The counter is encoded by `encode_segid` in **two stages**: numbers below 1000 are zero-padded decimal (`001`–`999`); beyond that, `n - 1000` is encoded as three base-62 digits (digits, lowercase, uppercase — `62³ = 238,328` combinations per the code comment). Note that the module docstring states a capacity of 68,391 chains while the implementation comment claims 238,328 — the *implemented* behavior is the base-62 scheme, and it includes a guard: once `n ≥ 62³`, the function falls back to returning the plain decimal string `str(n + 1000)`, which **exceeds the four-character CHARMM limit** and would silently overflow the segid column.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L394-L411), [GenPsf.py](HyresBuilder/GenPsf.py#L38-L39)

## Molecule-Type Detection and Chain Splitting

`split_chains` walks the input PDB line by line and **segments chains by the `(chain ID, seg ID)` pair**, read from fixed PDB columns 21 and 72–76 respectively. A change in this key starts a new chain. Molecule type is then inferred purely from residue names — no external metadata is consulted. Because parsing is fixed-column, the input PDB must have residue names in columns 18–20 and chain/segid fields in the standard positions.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L333-L355)

`get_type` evaluates residue names against six hard-coded lists in a fixed priority order (protein → RNA → DNA → ion → polymer → metabolite); anything unmatched returns `None`, and `split_chains` aborts the run with `Unknown molecule type`.

| Type | Residue-name list (representative contents) |
|---|---|
| `P` | The 20 standard amino acids (ALA…VAL) |
| `R` | `ADE, GUA, CYT, URA, A, G, C, U` |
| `D` | `DAD, DCY, DTH, DGU, DA, DG, DC, DT` |
| `I` | `MG+, SMG, CA+` |
| `S` | `PHO, PEG` |
| `M` | ~90 metabolite codes (KAN, ATP, NAD, GSH, COA, …) |

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L301-L331)

Two structural details of `split_chains` matter in practice. First, per-chain temp files are named `psfgentmp_{index}.pdb` for P/R/D/S/M chains, but **ions are consolidated into a single `psfgentmp_I.pdb`**: when the previous chain was already of type `I`, subsequent ion chains are skipped (`continue`) rather than written to their own file. Second, the function returns the `types` list (one entry per chain), which `genpsf` re-walks to assign sequential segment IDs.

> [!TIP]
> Because all ion handling routes through one consolidated `psfgentmp_I.pdb` while the `types` list still contains one `I` entry per contiguous ion block, keep all ion records contiguous under a single chain-ID/seg-ID key in your CG PDB. Fragmenting ions across multiple chain keys means only the first ion block's atoms are materialized to the temp file, while the counter still increments per block — the merged-ions-per-file behavior is the intended path.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L357-L375)

## The `genpsf` Workflow

The primary entry point follows a strict five-stage sequence, visualized below as a step-by-step flowchart. The key architectural decision is that **all five force-field topologies are always loaded into a single `PsfGen` instance**, regardless of what molecule types the input actually contains — this lets one code path handle any mixed system without pre-scanning.

```mermaid
flowchart TB
    S1["1. Resolve topology paths<br/>utils.load_ff for Protein/DNA/AGs/Metabolite<br/>RNA: 'mix' → top_RNA_mix.inp, 'icon' → top_RNA.inp"] --> S2["2. Read all 5 topologies into one PsfGen instance"]
    S2 --> S3["3. split_chains(pdb_in) → typed temp PDBs"]
    S3 --> S4["4. Per chain: segid = prefix + encode_segid(count)<br/>add_segment with auto-angle policy by type"]
    S4 --> S5{"terminal != 'neutral'?"}
    S5 -->|yes| S6["set_terminus on every P-prefixed segment"]
    S5 -->|no| S7["5. write_psf → delete psfgentmp_*.pdb"]
    S6 --> S7
```

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L413-L452)

Topology files are resolved from inside the installed package via `importlib.resources` — `Protein` maps to `top_hyres_mix.inp`, `DNA` to `top_DNA_mix.inp`, `AGs` to `top_AGs.inp`, `Metabolite` to `top_metabolome.inp`, and `RNA` to `top_RNA_mix.inp` (or the original `top_RNA.inp` when `RNA='icon'`). The full parameter-file inventory is covered in [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files).

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L413-L429), [utils.py](HyresBuilder/utils.py#L43-L93)

The `auto_angles` / `auto_dihedrals` flags passed to `psfgen`'s `add_segment` differ by molecule class, reflecting which intramolecular terms each force field expects to be generated versus read from topology. Note the subtle inconsistency between paths: `genpsf` disables both flags for every non-protein type (including `S`), while both `custom_genpsf` and `custom_genpsf_fast` leave `S` chains on psfgen's defaults.

| Path | `P` (protein) | `S` (polymer) | `R` / `D` / `I` / `M` |
|---|---|---|---|
| `genpsf` | `auto_angles=False` | both disabled | both disabled |
| `custom_genpsf` | `auto_angles=False` | psfgen defaults | both disabled |
| `custom_genpsf_fast` | `auto_angles=False` | psfgen defaults | both disabled |

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L441-L444), [GenPsf.py](HyresBuilder/GenPsf.py#L482-L493), [GenPsf.py](HyresBuilder/GenPsf.py#L579-L584)

### Terminus Charge States

Terminus charges are applied post-assembly by iterating `gen.get_segids()` and calling `set_terminus`, which **only acts on segments whose ID starts with `P`** — RNA and DNA segments never receive terminus treatment. The `neutral` default is a no-op (the loop body is skipped entirely).

| `terminal` value | N-terminal `N` charge | C-terminal `O` charge |
|---|---|---|
| `neutral` (default) | untouched | untouched |
| `charged` | +1.00 | −1.00 |
| `NT` | +1.00 | untouched |
| `CT` | untouched | −1.00 |
| `positive` | **−1.00** | **−1.00** |

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L446-L448), [GenPsf.py](HyresBuilder/GenPsf.py#L377-L392)

> [!TIP]
> Counterintuitively, the `positive` mode sets the N-terminal nitrogen to **−1.00**, making both termini negative — it does not produce a positively charged terminus pair. The N/C resid endpoints are taken as the first and last resids of the segment (`get_resids(segid)[0]` / `[-1]`), so verify the `positive` option against your chemistry intent before relying on it; deeper mutation/terminus workflows are covered in [Mutations & Terminus States](13-mutations-and-terminus-states).

## Bulk Assembly: `custom_genpsf` vs `custom_genpsf_fast`

For condensate systems with hundreds of identical copies, `GenPsf` provides two additional entry points. Both take a **list of monomer PDBs plus a parallel list of copy counts**. `custom_genpsf` is the direct approach: it detects the chain type from the first `ATOM` record of each file, then calls `gen.add_segment` once per copy with segids numbered from 1 per type — psfgen does all the work, N times.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L454-L500)

`custom_genpsf_fast` implements a **template-and-replicate strategy**: psfgen builds exactly *one* template segment per PDB species, the template PSF is written to a temp directory and re-parsed into the in-memory `PSF` object, and then `replicate_segment` algebraically produces the remaining copies by offsetting atom indices and substituting new segids. Terminus charges are applied *to the template atoms before replication* (via `_apply_terminus_to_template`), so all copies inherit them for free. Finally `write_merged_psf` concatenates every block into one standards-compliant PSF, including a hardcoded dummy `NGRP` group block matching standard psfgen output.

| Dimension | `custom_genpsf` | `custom_genpsf_fast` |
|---|---|---|
| psfgen invocations | 1 `PsfGen`, one `add_segment` per copy | one fresh `PsfGen` per species, 1 `add_segment` each |
| Scaling with copies N | O(N) psfgen builds | O(1) psfgen builds + pure-Python replication |
| Terminus mechanism | psfgen `set_charge` per segment | direct atom-charge edits on template (applied to all copies) |
| Temp artifacts | `psfgentmp_*` files in CWD | `tempfile.mkdtemp` dir, cleaned in `finally` |
| Title REMARKs | psfgen-generated | regenerated per copy from a template remark line |

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L454-L500), [GenPsf.py](HyresBuilder/GenPsf.py#L502-L530), [GenPsf.py](HyresBuilder/GenPsf.py#L532-L650)

The module-level interaction diagram below shows how the fast engine's components cooperate — useful prerequisite context: `parse_psf` populates a `PSF` dataclass holding every section as tokenized records, `replicate_segment` is a generator yielding offset copies, and `write_merged_psf` is the only writer.

```mermaid
flowchart TB
    subgraph FAST["custom_genpsf_fast (per species)"]
        A["PsfGen: build template segment"] --> B["write template PSF to temp dir"]
        B --> C["parse_psf → PSF object"]
        C --> D["replicate_segment × N<br/>offset atom indices, inject segids"]
        D --> E["write_merged_psf<br/>merge all blocks → final PSF"]
    end
    V["verify_fast_replication"] -.->|runs| SLOW["custom_genpsf"]
    V -.->|runs + compares| FAST
```

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L61-L65), [GenPsf.py](HyresBuilder/GenPsf.py#L195-L217), [GenPsf.py](HyresBuilder/GenPsf.py#L232-L298), [GenPsf.py](HyresBuilder/GenPsf.py#L593-L630)

Because the fast path bypasses psfgen for copies, the module ships a **self-verification utility**: `verify_fast_replication` builds the same system through both paths and compares section counts (`natom`, bonds, angles, dihedrals, impropers) plus sorted charge and mass multisets, exiting non-zero on any mismatch. The CLI exposes this as `--verify`; treat it as the acceptance test before trusting `--fast` on a new system.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L652-L692)

## Command-Line Interface

The module's `main()` is registered as the **`genpsf` console script** (the module docstring calls it `GenPsf`, but `pyproject.toml` is authoritative: `genpsf = "HyresBuilder.GenPsf:main"`). The CLI wraps all three generation paths behind a mode matrix.

Sources: [pyproject.toml](pyproject.toml#L39-L46), [GenPsf.py](HyresBuilder/GenPsf.py#L698-L764)

| Argument | Type | Default | Purpose |
|---|---|---|---|
| `pdb` (positional) | path | `conf.pdb` | Input CG PDB |
| `psf` (positional) | path | `conf.psf` | Output PSF path |
| `-t` / `--ter` | choice | `neutral` | `neutral`, `charged`, `NT`, `CT`, `positive` |
| `--icon` | flag | off | Use original iConRNA `top_RNA.inp` instead of the mix topology |
| `--custom` | flag | off | Enable PDB-list + count-list mode |
| `-p` / `--pdb_list` | list | — | Monomer PDB files (with `--custom`) |
| `-n` / `--num_list` | list | — | Copy counts per PDB (with `--custom`) |
| `--fast` | flag | off | Use the replication engine for `--custom` mode |
| `--verify` | flag | off | Run fast-vs-slow comparison (requires `-p`) |

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L698-L764)

Typical invocations:

```bash
# Single mixed-system PDB, neutral termini
genpsf conf.pdb conf.psf

# iConRNA topology, charged protein termini
genpsf conf.pdb conf.psf -t charged --icon

# 100 copies of protein.pdb + 50 of rna.pdb via the fast path
genpsf --custom -p protein.pdb rna.pdb -n 100 50 --fast conf.psf

# Validate the fast path before production use
genpsf --verify -p protein.pdb rna.pdb
```

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L698-L764)

## Related Workflows in the Repository

Beyond the `genpsf` CLI, the repository carries a standalone script, `scripts/psfgen_latest.py`, that builds PSFs for **protein–protein and protein–RNA complexes** with a different segment-naming scheme: it decomposes a complex PDB by segment via MDAnalysis and renames protein/RNA chains to `PC`/`RC` prefixed IDs (e.g., `PCA0`), embedding a complex index character. It duplicates the same terminus-charge logic but does not use the `encode_segid` counter — a useful reference if your system needs custom segid semantics, though for standard workflows the `GenPsf` module is the supported path.

Sources: [psfgen_latest.py](scripts/psfgen_latest.py#L14-L43)

## Suggested Reading Progression

PSF generation sits mid-pipeline in the *Structure Building* track. To go deeper:

- **Upstream**: how the input CG PDB is produced — [Peptide Building from Sequence](9-peptide-building-from-sequence), [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder), [All-Atom to CG Conversion](11-all-atom-to-cg-conversion)
- **Sideways**: terminus chemistry and per-residue edits — [Mutations & Terminus States](13-mutations-and-terminus-states); what the loaded `.inp` files contain — [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files)
- **Downstream**: consuming the PSF in OpenMM — [System Setup Pipeline](19-system-setup-pipeline); scaling to many-copy condensates — [LLPS Condensate Packing](28-llps-condensate-packing)
