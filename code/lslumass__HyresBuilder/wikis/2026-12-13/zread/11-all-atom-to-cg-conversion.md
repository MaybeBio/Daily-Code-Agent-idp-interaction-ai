

Most starting structures — PDB-deposited proteins, RNA constructs, DNA duplexes — arrive fully atomistic, while HyRes and iConRNA operate on coarse-grained (CG) representations. The `HyresBuilder/Convert2CG.py` module is the bridge between the two worlds: it projects all-atom coordinates onto the CG bead definitions of the HyRes protein model and the iConRNA/DNA nucleic-acid models, and simultaneously assembles the topology needed for simulation via `psfgen`. This page documents the conversion models, the orchestration pipeline, the per-molecule-type mapping rules, and the defensive post-processing steps, with enough implementation detail for intermediate developers to trace or extend the code.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1-L9)

## The Four Conversion Models at a Glance

The module implements four independent mappings, selected per chain by residue-name detection:

| Model | Function | Input molecules | CG beads per unit | Bead placement |
|---|---|---|---|---|
| **HyRes protein** | `at2hyres` | 20 standard amino acids | N, H, CA, C, O + 0–5 sidechain beads (CB–CF) | Backbone kept at original positions; sidechain beads at geometric centers |
| **iConRNA** | `at2RNA` | ADE, GUA, CYT, URA | P, C1, C2 + 2–4 base beads (NA–ND) | All beads at geometric centers of contributing atoms |
| **iConDNA** | `at2DNA` | DA, DG, DC, DT | Same bead set as RNA | Same geometric-center scheme |
| **Aminoglycosides** | `at2AGs` | KAN (kanamycin A) | 11 beads (K1–K11) | Geometric centers of mapped atom groups |

Two design principles unify all four models. First, **backbone fidelity**: for proteins, every backbone heavy atom (N, H, CA, C, O) is retained at its exact original coordinate, so secondary-structure geometry survives the projection untouched — only sidechains collapse. Second, **geometric-center projection**: whenever atoms are collapsed into a bead, the bead sits at the mean Cartesian coordinate of its contributing atoms (`np.mean(coords, axis=0)`), a deterministic and reversible-friendly choice used identically across protein sidechains, nucleotide bases, sugars, and phosphates.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L11-L24), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L587-L596), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L775-L787)

## The `at2cg` Pipeline

The top-level entry point `at2cg(pdb_in, pdb_out, terminal='neutral', cleanup=True, renumber=False)` orchestrates the entire workflow in five stages. A single call handles **mixed protein/RNA/DNA systems**: chains are separated, typed, and converted independently, then reassembled into one CG PDB and one PSF.

```mermaid
flowchart TD
    A["All-atom PDB<br/>(mixed protein / RNA / DNA chains)"] --> B{"--hydrogen flag?"}
    B -- "yes" --> C["add_backbone_hydrogen<br/>amide H placed at 1.01 A<br/>along N-C bisector"]
    B -- "no" --> D
    C --> D["split_chains<br/>one temp PDB per chain<br/>types P / R / D / A<br/>segids P001, R001, D001, A001 ..."]
    D --> E{"per-chain molecule type"}
    E -- "P (protein)" --> F["at2hyres"]
    E -- "R (RNA)" --> G["at2RNA"]
    E -- "D (DNA)" --> H["at2DNA"]
    E -- "A (aminoglycoside)" --> I["at2AGs"]
    F --> J["psfgen add_segment<br/>bonds / angles / dihedrals<br/>from bundled topologies"]
    G --> J
    H --> J
    I --> J
    J --> K["gen.write_pdb<br/>CG coordinates"]
    K --> L["set_terminus<br/>neutral / charged / NT / CT"]
    L --> M["gen.write_psf"]
    M --> N["fix_pdb_serial<br/>hybrid-36 re-encoding"]
    N --> O["CG PDB + PSF"]
```

**Stage 1 — Topology registration.** Before any chain is processed, `at2cg` loads the RNA, DNA, Protein, and AGs topology files through `utils.load_ff` (which resolves bundled CHARMM `.inp` files via `importlib.resources`) and registers all four with a single `PsfGen` instance. Registering everything up front is what allows a heterogeneous system to be built in one pass — `psfgen` matches each converted residue against whichever topology defines it.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L26-L42), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1377-L1388), [utils.py](/HyresBuilder/utils.py#L77-L113)

**Stage 2 — Chain splitting.** `split_chains` reads the input once, classifies each chain by its first residue name, assigns synthetic segment IDs of the form `{type}{counter:03d}` (e.g., `P001`, `R001`), and writes each chain to a temporary file `aa2cgtmp_{i}_aa.pdb`. It tolerates PDB files that use either the chain-ID column, the segID column, or both — if both exist, it tracks which identifier actually changes between chains and uses that one as the splitting criterion.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L426-L435), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L468-L512), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L540-L563)

**Stage 3 — Per-type conversion and psfgen assembly.** Each temporary all-atom PDB is converted by the matching mapper, and the resulting CG PDB is fed to `gen.add_segment(...)` plus `gen.read_coords(...)`. Note the `auto_angles=False` / `auto_dihedrals=False` flags on nucleic-acid and AG segments: connectivity is taken from the bundled topologies rather than inferred geometrically, which guarantees the CG bonds match the force field's expectations exactly.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1393-L1417)

**Stages 4–5 — Termini, PSF, and serial repair.** After `gen.write_pdb`, `set_terminus` applies the requested terminal charge state to every protein segment, `gen.write_psf` emits the topology file, and `fix_pdb_serial` re-encodes atom serial numbers before the `(pdb_out, psf_file)` tuple is returned. With `cleanup=True` (default), all `aa2cgtmp_*` intermediates are deleted.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1419-L1443)

> [!TIP]
> psfgen-python cannot print atom serial numbers above 99,999 — it writes literal `******` into the serial column. `at2cg` therefore *always* re-numbers the final PDB sequentially with hybrid-36 encoding (`fix_pdb_serial`), so large condensate systems produce valid files without any user action.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1438-L1441), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1264-L1282)

## Protein Mapping: `at2hyres`

The protein mapper normalizes atom names first, then collapses sidechains. During parsing it applies CHARMM-style renamings: `HN`/`HT1`/`H` → `H`, `OT1` → `O`, while dropping `OT2`/`OXT` (extra C-terminal oxygens) and every remaining hydrogen atom. This last step matters for bead placement: because hydrogens are filtered out at parse time, all sidechain bead centers are computed from **heavy atoms only**.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L642-L677)

The sidechain collapse rules are split between a one-size-fits-all list and an explicit per-residue map:

| Residues | Sidechain beads | Atom groups collapsed |
|---|---|---|
| GLY | none | — |
| ALA, VAL, LEU, ILE, MET, ASN, ASP, GLN, GLU, CYS, SER, THR, PRO | CB (single bead) | all non-backbone heavy atoms |
| LYS | CB, CC | [CB, CG, CD], [CE, NZ] |
| ARG | CB, CC | [CB, CG, CD], [NE, CZ, NH1, NH2] |
| HIS | CB, CC, CD | [CB, CG], [CD2, NE2], [ND1, CE1] |
| PHE | CB, CC, CD | [CB, CG, CD1], [CD2, CE2], [CE1, CZ] |
| TYR | CB, CC, CD | [CB, CG, CD1], [CD2, CE2], [CE1, CZ, OH] |
| TRP | CB, CC, CD, CE, CF | [CB, CG], [CD1, NE1], [CD2, CE2], [CZ2, CH2], [CE3, CZ3] |

Two structural details are worth noting. First, histidine tautomer/protonation variants (`HSD`, `HSE`, `HSP`, and the AMBER-style `HID`/`HIE`/`HIP`) are all unified under the `HIS` name — `split_chains` performs the rename during chain splitting, so `at2hyres` only ever sees canonical names. Second, each residue is emitted in a fixed grouping: backbone atoms CA, N, H first, then the sidechain beads CB→CF in order, then C and O. This grouping is the contract the HyRes topology file expects when `psfgen` matches atoms and builds bonds.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L682-L700), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L520-L527), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L702-L768)

## Nucleic-Acid Mapping: `at2RNA` and `at2DNA`

Both nucleic-acid mappers project each nucleotide onto the same five-to-eight bead vocabulary:

| Bead | Contributing all-atom coordinates |
|---|---|
| **P** | P, O1P, O2P, O5′ **plus O3′ of the preceding residue** |
| **C1** | C4′ (sugar ring, pyrimidine-side anchor) |
| **C2** | C1′ (sugar ring, base-side anchor) |
| **NA–ND** | base ring atoms; ADE/GUA get 4 beads, CYT/URA get 3 |

DNA uses an identical scheme, with `DA`/`DG`/`DC`/`DT` mapping to the same atom groups as their RNA counterparts. The one biochemical divergence is **thymine's 5-methyl group**: `DT` folds C7/H71/H72/H73 into its NB bead in place of uracil's H5, since the mapping never consults O2′ (absent in DNA anyway).

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L858-L881), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L892-L928), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1036-L1063)

> [!TIP]
> The phosphate bead of residue *i* is not contained within residue *i*: it is the geometric center of residue *i*'s P/O1P/O2P/O5′ **and** residue *i−1*'s O3′. The lookup `segments[segid][resid - 1]` makes each P bead encode the inter-nucleotide linkage geometry — deleting or renumbering a residue without care will silently shift bead centers for its neighbor's phosphate.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L892-L897)

The aminoglycoside mapper `at2AGs` follows the same geometric-center pattern with per-molecule mappings; kanamycin A (`KAN`) is fully mapped to 11 beads K1–K11, while gentamicin C1a (`LLL`) currently carries an empty placeholder table — a ready-made extension point if you need another aminoglycoside (see [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks)).

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1206-L1235)

## Pre- and Post-Processing Safeguards

**Backbone hydrogen completion.** HyRes's protein model includes the amide hydrogen H as a backbone bead, but many deposited PDBs lack it. `add_backbone_hydrogen` reconstructs each missing H from geometry: it bisects the direction between the C(prev)→N bond vector and the N→CA vector, then places H at a standard 1.01 Å N–H bond length. It correctly skips proline residues (no amide H), respects residues that already carry `H` or `HN`, and handles chain breaks — a new segment starts on a chain-ID change or a residue-number gap, and the first residue of each segment falls back to its own C atom as the geometry reference.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L193-L230), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L253-L263), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L313-L346)

**Residue renumbering.** With `renumber=True`, each segment whose first residue number is not already 1 is renumbered sequentially from 1, using `(resSeq, iCode)` pairs to keep insertion codes intact. Segments already starting at 1 are left untouched, so a mixed file is never renumbered wholesale. Counts beyond 9,999 fall back to the same hybrid-36 scheme used for atom serials.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L371-L423)

**Terminus charge states.** `set_terminus` applies only to protein segments (segIDs beginning with `P`): `charged` sets the N-terminus N bead to +1.00 and the C-terminus O bead to −1.00; `NT` and `CT` apply the corresponding half; `neutral` (the default) leaves both untouched. The charge assignment happens on the in-memory `PsfGen` molecule *before* the PSF is written, so the charge state is baked into the output topology.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L566-L584), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1423-L1430)

**Hybrid-36 serial encoding.** PDB's five-column serial field caps at 99,999. The module encodes larger serials in base-36: uppercase `A0000`–`Z9ZZZ` covers atoms 100,000–1,316,735, with lowercase continuing beyond — sufficient for multi-million-atom LLPS condensates. The decoder in `add_backbone_hydrogen` also accepts legacy hexadecimal serials for robustness.

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L44-L49), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L78-L95)

## Using the Converter

From Python, one call returns the CG coordinate file and its PSF:

```python
from HyresBuilder import Convert2CG

# neutral termini (default), intermediate files cleaned up
pdb, psf = Convert2CG.at2cg("system_aa.pdb", "system_cg.pdb")

# charged termini, keep temp files, renumber segments from 1
pdb, psf = Convert2CG.at2cg("system_aa.pdb", "system_cg.pdb",
                            terminal="charged", cleanup=False, renumber=True)
```

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1343-L1375)

The module is also installed as a console entry point (`convert2cg`), so the same operation is available on the command line:

```bash
convert2cg input.pdb output.pdb                     # basic conversion
convert2cg input.pdb output.pdb --hydrogen          # add missing amide H first
convert2cg input.pdb output.pdb -t charged          # set terminal charge state
convert2cg input.pdb output.pdb --renumber          # renumber segments from 1
```

Sources: [pyproject.toml](/pyproject.toml#L43-L50), [quickstart.rst](/docs/source/quickstart.rst#L79-L113), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1445-L1472)

| Parameter | CLI flag | Python default | Effect |
|---|---|---|---|
| terminal | `--terminal` / `-t` | `'neutral'` | Protein termini: `neutral`, `charged`, `NT`, or `CT` |
| cleanup | — | `True` | Delete `aa2cgtmp_*` intermediate PDBs after conversion |
| renumber | `--renumber` | `False` | Renumber each segment's residues to start from 1 if they don't already |
| hydrogen | `--hydrogen` | `False` | Run `add_backbone_hydrogen` on the input before converting |

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1332-L1361), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L1449-L1461)

## Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `ValueError: Unknown residue type: XXX` | A chain's first residue is not in the recognized amino-acid, RNA, DNA, or AGs lists | Use canonical residue names; non-standard residues must be renamed before conversion |
| Nucleotide converts but base beads are missing | DNA resname not spelled `DA`/`DG`/`DC`/`DT` | Rename (e.g., `DAD` → `DA`); these are the names `at2DNA`'s mapping table keys on |
| Backbone H bead missing in output | Input PDB lacked amide H and `--hydrogen` was not used | Re-run with `--hydrogen` (the module never invents H without the flag) |
| Adjacent chains merged into one segment | Duplicated chain IDs or segIDs on neighboring chains | Ensure unique chain identifiers per chain, per the quickstart warning |
| Bead positions look shifted after editing a nucleotide sequence | The P bead consumes the previous residue's O3′ | Re-run conversion on a consistent, contiguous residue numbering (or use `--renumber`) |

Sources: [Convert2CG.py](/HyresBuilder/Convert2CG.py#L540-L543), [quickstart.rst](/docs/source/quickstart.rst#L105-L113), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L892-L897)

## Where to Go Next

The converter is one leg of the structure-preparation triad. If you are starting from a sequence rather than a structure, use the de-novo builders instead: [Peptide Building from Sequence](9-peptide-building-from-sequence) and [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder). The PSF that `at2cg` emits alongside the CG PDB is consumed downstream — [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids) covers segment-ID conventions in depth, and [System Setup Pipeline](19-system-setup-pipeline) shows how the PDB/PSF pair feeds into OpenMM system construction. For the topology files that `psfgen` matched against during `add_segment`, see [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files). Converted CG structures typically still need relaxation before production — that is the job of [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation).