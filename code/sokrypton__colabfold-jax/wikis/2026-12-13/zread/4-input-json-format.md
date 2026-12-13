
![AlphaFold 3 JAX header](https://github.com/sokrypton/colabfold-jax/blob/main/docs/header.jpg?raw=true)

# Input JSON Format

This page explains how to describe a modelling job as a JSON file that `run_alphafold.py` can read. In this fork, **one JSON format drives every model** (`alphafold3`, `boltz2`, `chai1`, and the rest), so what you learn here applies regardless of which `--model` you pick. We cover the top-level structure, the four molecular entity types, covalent bonds, custom MSAs and templates, the fork-specific pocket/contact constraints, user-provided chemical components, and compatibility with AlphaFold Server JSON.

The format is specified in prose in [`docs/input.md`](docs/input.md) and enforced in code by a strict parser in `src/alphafold3/common/folding_input.py` — thirteen ready-to-run examples in `examples/` double as a smoke test for the whole format.

## The Life of an Input File

Every input follows the same journey from file to prediction. You supply a JSON (single file via `--json_path`, or a whole directory via `--input_dir`; both accept local paths or `gs://` GCS paths when the optional `gcsfs` dependency is installed). The runner detects which *dialect* you used, converts if necessary, then the parser validates every key and value before anything touches the GPU.

```mermaid
flowchart TD
    A["Input JSON file<br/>(exactly one job per file)"] --> B{"Is the top level a list?"}
    B -- "Yes → alphafoldserver dialect" --> C["Auto-converter:<br/>assign chain IDs, resolve seeds,<br/>refuse glycans"]
    B -- "No → alphafold3 dialect" --> D["folding_input.Input.from_json()<br/>strict key & value validation"]
    C --> D
    D --> E["Dataclass tree:<br/>ProteinChain / RnaChain / DnaChain / Ligand"]
    E --> F{"MSA / templates<br/>set in the JSON?"}
    F -- "No (fields unset)" --> G["Data pipeline:<br/>genetic search + template search"]
    F -- "Yes" --> H["Use the provided values as-is"]
    G --> I["Featurisation → model features"]
    H --> I
    I --> J["One prediction per seed in modelSeeds"]
```

The dialect constants themselves are hard-coded in the parser — `JSON_DIALECT = 'alphafold3'` with accepted `JSON_VERSIONS = (1, 2, 3, 4)` — and a companion constant marks the AlphaFold Server dialect for conversion.

Sources: [docs/input.md](docs/input.md#L3-L27), [folding_input.py](src/alphafold3/common/folding_input.py#L121-L132), [examples/README.md](examples/README.md#L60-L74)

## Top-Level Structure: Anatomy of a Job

An `alphafold3` JSON has exactly one job per file, with this skeleton:

```json
{
  "name": "Job name goes here",
  "modelSeeds": [1, 2],
  "sequences": [
    {"protein": {...}},
    {"rna": {...}},
    {"dna": {...}},
    {"ligand": {...}}
  ],
  "bondedAtomPairs": [...],
  "constraints": [...],
  "userCCD": "...",
  "userCCDPath": "...",
  "dialect": "alphafold3",
  "version": 4
}
```

| Field | Required | Meaning |
|---|---|---|
| `name` | Yes | Job name; a sanitised version names the output files |
| `modelSeeds` | Yes, ≥ 1 seed | Each seed produces one predicted structure — *n* seeds means *n* outputs |
| `sequences` | Yes | The molecular entities, detailed in the next section |
| `bondedAtomPairs` | Optional | Covalent bonds between named atoms |
| `constraints` | Optional | Pocket/contact steering — **this fork only**, and only models trained with conditioning accept it |
| `userCCD` / `userCCDPath` | Optional, mutually exclusive | Custom chemical components in CCD mmCIF format (inline string or file path) |
| `dialect` | Yes | Must be `"alphafold3"` |
| `version` | Yes | Must be `1`, `2`, `3`, or `4` |

The `version` field is a capability gate — each version adds fields, and higher versions are backwards-compatible:

| Version | Added capability | Fields unlocked |
|---|---|---|
| `1` | Initial AlphaFold 3 format | baseline |
| `2` | External MSA and template files | `unpairedMsaPath`, `pairedMsaPath`, `mmcifPath` |
| `3` | External user-provided CCD files | `userCCDPath` |
| `4` | Textual chain descriptions | `description` |

The parser validates strictly: `_validate_keys` rejects *any* JSON key it does not recognise, so typos like `"modelSeed"` fail fast with a clear error rather than being silently ignored.

Sources: [docs/input.md](docs/input.md#L102-L167), [folding_input.py](src/alphafold3/common/folding_input.py#L127-L132)

## Describing Molecules: the `sequences` Array

Each entry in `sequences` is a one-key dictionary choosing the entity type. Every entity carries a unique `id`; giving a **list** of IDs (e.g. `["A", "B", "C"]`) declares a homo-oligomer with that many copies, and these IDs flow through to the output mmCIF.

| Entity | JSON key | Sequence alphabet | MSA support | Templates | Modification fields |
|---|---|---|---|---|---|
| Protein | `protein` | 1-letter amino acid codes | `unpairedMsa` + `pairedMsa` (inline or `...Path`) | `templates` (mmCIF-based) | `ptmType` / `ptmPosition` |
| RNA | `rna` | only `A`, `C`, `G`, `U` | `unpairedMsa` only | — | `modificationType` / `basePosition` |
| DNA | `dna` | only `A`, `C`, `G`, `T` | — | — | `modificationType` / `basePosition` |
| Ligand | `ligand` | — | — | — | — |

Modifications replace one residue in the chain with a different chemical component, addressed by its **CCD code** and a **1-based position**. A protein example: `"modifications": [{"ptmType": "HY3", "ptmPosition": 1}]` means residue 1 is hydroxyproline `HY3`, not the proline written in `sequence`. Internally, `ProteinChain.to_ccd_sequence()` splices those codes into the sequence and renders unknown residues as `X` (RNA uses `N`). The constructor validates as it parses: sequences must be alphabetic only, modification positions must fall within the chain, and codes must not carry a `CCD_` prefix.

Ligands can be specified in **three ways**, and each has different superpowers:

1. **CCD codes** (`"ccdCodes": ["ATP"]`) — the easy path; a list of codes in one entry forms a multi-component ligand (the trick behind glycans). Supports covalent bonds.
2. **SMILES** (`"smiles": "CC(=O)OC1C[NH+]2CCC1CC2"`) — for molecules not in the CCD. **Cannot participate in covalent bonds**, because bonds need named atoms and SMILES has none. Backslashes must be JSON-escaped as `\\`.
3. **User-provided CCD + custom code** — full flexibility: bonds, bond orders, atom names, backup coordinates (see below).

`ccdCodes` and `smiles` are mutually exclusive for a single ligand. Ions are simply ligands — a magnesium ion is `{"ligand": {"id": "B", "ccdCodes": ["MG"]}}`.

Sources: [docs/input.md](docs/input.md#L168-L399), [folding_input.py](src/alphafold3/common/folding_input.py#L214-L319), [folding_input.py](src/alphafold3/common/folding_input.py#L587-L629), [examples/streptavidin_biotin_smiles.json](examples/streptavidin_biotin_smiles.json#L1-L23)

> [!TIP]
> Beware the two indexing conventions: residue positions in `modifications`, `bondedAtomPairs`, and constraints are **1-based**, but template mapping indices (`queryIndices`/`templateIndices`) are **0-based** — and template indices must still count unresolved mmCIF residues when counting.

## Covalent Bonds: `bondedAtomPairs`

Bonds exist for covalent ligands and multi-component ligands like glycans; polymer-to-polymer bonds are not supported. Each bond is a pair of atoms, and each atom is addressed by exactly three fields:

```json
"bondedAtomPairs": [
  [["A", 145, "SG"], ["L", 1, "C04"]],
  [["J", 1, "O6"], ["J", 2, "C1"]]
]
```

- **Entity ID** (`str`): matches the entity's `id` field.
- **Residue ID** (`int`): 1-based index *within* the chain (`1` for a single-residue ligand).
- **Atom name** (`str`): the unique atom name from the CCD entry — which is precisely why SMILES ligands cannot be bonded.

The first bond above links a cysteine sulfur (`SG` of residue 145 in chain A) to atom `C04` of ligand L — a classic covalent-inhibitor setup. The second bond joins two residues *within* chain J — the pattern for assembling a glycan. To build a glycan, define one ligand entity containing all of its CCD components, then write one bond from the protein residue into the glycan plus the internal bonds. The RNase B example wires a five-sugar `NAG NAG BMA MAN MAN` chain onto Asn34 exactly this way, with five bonds total.

Sources: [docs/input.md](docs/input.md#L717-L800), [examples/rnaseb_glycosylated.json](examples/rnaseb_glycosylated.json#L1-L30)

## Custom MSA and Templates

Protein and RNA chains accept external multiple sequence alignments in **A3M format** (FASTA plus lowercase insertions and `-` gaps). Three rules make an MSA valid: the first sequence must equal the query exactly, gaps must be expressible as `-`, and stripping all lowercase insertions must leave every sequence the same length as the query — a perfect rectangle.

> [!TIP]
> The parser guards against a common beginner slip: if you put something in an inline field (`unpairedMsa`, `pairedMsa`, `mmcif`) that is shorter than 256 characters *and* a file with that exact name exists next to your JSON, the parser refuses the input and tells you to use the `...Path` field instead — so you never accidentally fold with a filename string as your alignment.

For multimers, **MSA pairing** decides which sequences across chains sit in the same row. The recommended approach is to do the pairing yourself (or with dedicated software) and supply the result purely via `unpairedMsa`, setting `pairedMsa` explicitly to `""` — and run with `--resolve_msa_overlaps=false` so the deduplication pass cannot disturb your carefully ordered rows. Using the `pairedMsa` field relies on UniProt organism-ID name matching, which gives less exact control.

Structural templates are protein-only, supplied as single-chain mmCIF plus a 0-based mapping from query residues to template residues:

```json
"templates": [
  {
    "mmcif": "...",
    "queryIndices": [0, 1, 2, 3],
    "templateIndices": [0, 2, 5, 6]
  }
]
```

The `null` vs `[]` distinction is a deliberate control surface — it tells the pipeline what to search for versus what to skip:

| MSA fields | `templates` | Pipeline behaviour |
|---|---|---|
| omitted / `null` | omitted / `null` | Full genetic search + template search |
| omitted / `null` | `[]` | Genetic search, **template-free** |
| provided | omitted / `null` | Use your MSA; search templates (profile built from `unpairedMsa`) |
| provided | `[]` | Use your MSA, no templates |

If you lack local genetic databases entirely, `--use_msa_server` fetches protein MSAs from the public ColabFold MMseqs2 server before featurisation — pair this with `--norun_data_pipeline`. This is covered in depth in [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server) and [Templates & Featurisation](21-templates-and-featurisation).

Sources: [docs/input.md](docs/input.md#L498-L560), [docs/input.md](docs/input.md#L563-L716), [folding_input.py](src/alphafold3/common/folding_input.py#L430-L482), [folding_input.py](src/alphafold3/common/folding_input.py#L175-L212)

## Pocket and Contact Constraints (This Fork)

The top-level `constraints` list is a fork extension that conditions the network on where molecules should sit. Each constraint is a one-key object, and endpoints reuse the bond addressing scheme — `[chain_id, res_id]` for a polymer residue or `[chain_id, res_id, atom_name]` for a single ligand atom, with 1-based residue IDs:

```json
"constraints": [
  {"pocket": {"binder": "L", "contacts": [["A", 40], ["A", 44]], "maxDistance": 6.0}},
  {"contact": {"token1": ["A", 12], "token2": ["L", 1, "C3"], "maxDistance": 8.0}}
]
```

A **pocket** demands the binder chain stay within `maxDistance` Å of every listed residue; a **contact** demands two tokens lie within `maxDistance` Å of each other. Crucially, only models trained with this conditioning honour it — every other model **refuses** the input outright rather than silently ignoring your steering:

| Model | `pocket` | `contact` |
|---|---|---|
| `boltz2` | yes | yes |
| `chai1` | yes | yes |
| `bioemu2` | no | yes (distance must be 4–20 Å) |

Per-model vendor rules apply (e.g. chai1 accepts ligand binders only via SMILES, and its contacts are directed `token1` → `token2`). Boltz-style `"force": true` steering is not implemented and is refused. The parser mirrors this strictness in `_parse_constraint`, validating endpoint shapes, positive `maxDistance`, and rejecting unknown keys.

Sources: [docs/input.md](docs/input.md#L802-L870), [folding_input.py](src/alphafold3/common/folding_input.py#L40-L119)

## User-Provided CCD

When a ligand is not in the CCD *and* needs covalent bonds, SMILES is not enough — you must define the molecule in **CCD mmCIF format** and pass it either inline via `userCCD` (single string, `\n`-delimited lines, single quotes) or via `userCCDPath` (a file, optionally gzip/xz/zstd compressed, path absolute or relative to the JSON). Assign your component a name like `LIG-1` that avoids clashes and underscores, then reference it from `ccdCodes` like any standard CCD ligand.

The same mechanism extends to **polymer modifications**: define a non-canonical amino acid or nucleotide in the user CCD (with proper backbone atoms for its position — mid-chain vs terminal differ), then reference it from `modifications` via `{"ptmType": "MYMOD", "ptmPosition": 30}`.

The parser needs only a subset of CCD fields — `_chem_comp.id`, atom records (`atom_id`, `type_symbol`, `charge`, ideal coordinates), and bond records (`atom_id_1/2`, `value_order`, aromatic flag) — but those fields matter for the conformer fallback chain: RDKit tries to generate a conformer from the definition; on failure the model falls back to ideal coordinates; then to reference coordinates (only if the CCD modification date predates training); and if nothing works, coordinates are zeroed and ligand confidences come out as `null`. If RDKit merely runs out of attempts, more iterations via `--conformer_max_iterations` can rescue it. Note: the file-compression support (gzip magic `\x1f\x8b`, xz, zstd) is detected by reading the file's first bytes, so compressed external MSAs, templates, and CCDs all work transparently.

Sources: [docs/input.md](docs/input.md#L872-L1093), [folding_input.py](src/alphafold3/common/folding_input.py#L134-L173)

## AlphaFold Server JSON Compatibility

You do not have to rewrite AlphaFold Server JSONs by hand. The converter in `run_alphafold.py` auto-detects the dialect: a **top-level list** means `alphafoldserver` and gets translated to `alphafold3`; anything else must already be `alphafold3` (a server-style JSON *without* the list is rejected). The two dialects differ in several ways beginners should know:

| Aspect | `alphafoldserver` | `alphafold3` |
|---|---|---|
| Jobs per file | List of many jobs | Exactly one |
| Entity `id` | Forbidden; auto-assigned "reverse spreadsheet" style (A, B, … Z, AA, BA, …) | Required, user-chosen |
| `"modelSeeds": []` | Allowed — a random seed is picked | Must specify ≥ 1 seed |
| Glycans | Converter **raises an error** (no translation) | Explicit: multi-CCD ligand + `bondedAtomPairs` |
| Ions | Separate entity type | Ligand entities (`ccdCodes: ["MG"]`) |

For `count > 1` entities, the converter assigns IDs arbitrarily per copy — if you care about chain naming, prefer writing `alphafold3` directly.

Sources: [docs/input.md](docs/input.md#L54-L101)

## Worked Examples and Where to Go Next

Thirteen top-level examples in `examples/` each exercise one format feature — all `alphafold3` dialect, version 4, `modelSeeds: [42]` — and the test suite folds all of them as a regression check:

| Example | What it demonstrates |
|---|---|
| `ubiquitin_monomer.json` | Minimal input: one protein chain |
| `tetr_homodimer.json` | Homomer via `"id": ["A", "B"]` |
| `barnase_barstar.json` | Heterodimer (two different chains) |
| `erk2_phosphorylated.json` | Protein PTMs (`TPO`, `PTR`) |
| `calmodulin_4calcium.json` | Ions as four `CA` ligand copies |
| `streptavidin_biotin_smiles.json` | SMILES ligand (biotin) |
| `kras_g12c_sotorasib.json` | Covalent ligand via `bondedAtomPairs` |
| `rnaseb_glycosylated.json` | Glycan: multi-CCD ligand + bonds |
| `modified_rna.json` / `methylated_dna.json` | RNA / DNA modifications |
| `u1a_rna_hairpin.json` / `tetr_dimer_dna.json` | Protein–RNA and protein–DNA complexes |

You can verify that any input parses — no GPU or databases required — with the parser directly:

```sh
JAX_PLATFORMS=cpu python -c '
import sys
from alphafold3.common import folding_input
for p in sys.argv[1:]:
  print(p, folding_input.Input.from_json(open(p).read(), json_path=p).name)
' examples/*.json
```

**Suggested reading progression**: if you have not run a prediction yet, start with [Quick Start](2-quick-start), then confirm which weights you need in [Model Selection & Weights](3-model-selection-and-weights). After your first run, interpret the results in [Output & Confidence Scores](5-output-and-confidence-scores). When you need exotic chemistry — cyclic peptides, crosslinks, the user-CCD workflows touched on above — continue to [Special Inputs: Cyclic, Crosslinks, Modifications](22-special-inputs-cyclic-crosslinks-modifications), and for a full walkthrough of building your own model input, see [Adding a New Model Guide](16-adding-a-new-model-guide).
