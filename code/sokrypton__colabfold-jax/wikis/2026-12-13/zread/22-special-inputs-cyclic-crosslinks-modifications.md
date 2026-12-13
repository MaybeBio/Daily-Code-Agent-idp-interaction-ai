

Most fold jobs describe chains and let the model figure out the chemistry. This page covers the three extension surfaces that describe chemistry the base vocabulary cannot express: **cyclic chains** (a backbone with no termini), **chemical crosslinks** (XL-MS restraints made physical), and **covalent modifications** (non-canonical residues, glycans, covalent ligands, user-defined chemistry). The same input JSON drives every model this fork runs, so each of these features behaves identically across the model registry except where a vendor trained differently — and the fork refuses rather than silently ignores what a model cannot honour.

Sources: [input.md](docs/input.md#L34-L49), [README.md](README.md#L36-L40)

## Three Extension Surfaces

The three features enter the pipeline at different levels. Modifications are a first-class JSON field on polymer entities; crosslinks are a JSON field that gets *expanded* into the base vocabulary (a ligand plus bonds) before featurisation; cyclic symmetry is not expressible in the JSON at all — it is a CLI flag that alters feature computation. Understanding where each one lives tells you immediately what a given model can do with it:

```mermaid
flowchart TB
    subgraph surfaces["Input surfaces"]
        JSON["Input JSON (alphafold3, v4)"]
        CLI["CLI flag: --cyclic=A,B&#124;all"]
    end
    subgraph json_fields["JSON fields"]
        MODS["sequences[].modifications<br/>ptmType / modificationType"]
        XL["top-level crosslinks[]"]
        BONDS["top-level bondedAtomPairs"]
        UCCD["userCCD / userCCDPath"]
    end
    subgraph expansion["Crosslink expansion (crosslinks.py)"]
        XLIG["XL-&lt;NAME&gt; ligand chain<br/>+ two bondedAtomPairs"]
    end
    subgraph featurisation["Featurisation"]
        CCD["CCD lookup + userCCD<br/>atom layout, reference geometry"]
        RPE["Relative-position encoding<br/>(wrap for cyclic chains)"]
    end
    MODEL["Model forward pass"]
    JSON --> MODS & XL & BONDS & UCCD
    XL --> XLIG --> BONDS
    MODS --> CCD
    BONDS --> CCD
    UCCD --> CCD
    CLI --> RPE
    CCD --> MODEL
    RPE --> MODEL
```

The design consequence: anything that compiles down to `bondedAtomPairs` and a CCD ligand needs no model-side support at all, while anything that changes how *features* are computed (cyclic) is honoured only by models whose feature path this fork controls.

Sources: [input.md](docs/input.md#L121-L142), [crosslinks.py](src/alphafold3/common/crosslinks.py#L29-L31)

## Cyclic Symmetry: `--cyclic`

Cyclic chains (head-to-tail cyclised peptides, circularly permuted backbones) have no N- or C-terminus, but the standard relative-position encoding always gives residue *i* a distance to residue *i+1* that grows without bound at the chain ends. The `--cyclic` flag makes the encoding **wrap**, so the last residue is a neighbour of the first:

```bash
python run_alphafold.py \
  --model=rosettafold3 \
  --json_path=examples/regression/5kx0_cyclic_dl_peptide.json \
  --output_dir=./output \
  --norun_data_pipeline \
  --cyclic=A
```

Sources: [README.md](README.md#L389-L393), [README.md](examples/README.md#L63-L73)

Three properties define the feature's contract. First, it is **per-chain and additive**: `--cyclic=A,B` or `--cyclic=all`, and a chain left out is byte-identical to before — you can cyclise one chain of a complex without perturbing the others. Second, it is **not an AlphaFold 3 feature**: the input JSON has no field for it; this fork shares the encoding across models, so *every model on the AF3 graph honours it*. Third, training exposure is asymmetric — **only Boltz-2 was trained with cyclic input**, so for every other model it is an extrapolation (stock IntelliFold accepts the flag and silently ignores it). BioEmu2 is the hard exception: it has no cyclic input and **refuses** the flag rather than running without it. AlphaFold 2, on its sibling network, does not read it.

Sources: [README.md](README.md#L389-L397), [README.md](README.md#L162)

This asymmetry is visible in the parity table: `boltz2` is graded `23/23 + cyclic` (the vendor itself supports the input, at 0.025 Å agreement), while `mol1` is graded `24/24 (no cyclic input)` — the fork's harness simply excludes the input the vendor cannot take.

Sources: [README.md](README.md#L210-L226)

> [!TIP]
> Because excluded chains are byte-identical, `--cyclic=all` is safe to try even on heterocomplexes — but treat non-Boltz-2 results as an extrapolation the weights were never trained for, and cross-check one non-cyclic seed before trusting a cyclised design.

## Crosslinks as Explicit Ligands

Crosslinking mass-spectrometry produces distance restraints between residue pairs. The classic approach feeds those restraints to the model as soft distances. This fork takes the **af3x** approach (KosinskiLab/af3x, Obarska-Kosinska & Kosinski, bioRxiv 10.1101/2024.12.03.626671) instead: model the crosslinker itself as a ligand, covalently bonded to both residues it joined. The restraint becomes geometry the model was trained to respect — real atoms, real bond lengths — rather than a pairwise bias.

Sources: [crosslinks.py](src/alphafold3/common/crosslinks.py#L1-L11)

The input format is af3x's, and this module is an independent implementation of it (the format and idea are af3x's; every chemical definition here was written from the crosslinkers' public structures):

```json
"crosslinks": [{"name": "DSSO", "residue_pairs": [[["A", 53], ["B", 66]], ...]}]
```

Each entry names a crosslinker from the registry and lists residue pairs as `(chain_id, res_id)` tokens. Note the required pair *ordering*: **the first residue of each pair is the NHS end, the second the diazirine end** — for mixed-chemistry linkers this is not interchangeable.

Sources: [crosslinks.py](src/alphafold3/common/crosslinks.py#L8-L23)

### The reaction chemistry

Each crosslinker is defined as its **reacted bridge** — what physically remains between the two residues once the reaction happened — as a SMILES whose two attachment atoms carry atom maps `1` and `2`. The two end chemistries behave very differently:

| End type | Reaction | What the bridge attaches to | Bridge terminates in |
|---|---|---|---|
| **NHS ester** | Acylates a nucleophile; N-hydroxysuccinimide leaves | `LYS:NZ`, `SER:OG`, `THR:OG1`, `TYR:OH`, or the N-terminal N of residue 1 | The acyl carbon |
| **Diazirine** (SDA family) | Photolyses to a carbene that inserts into any X–H bond | The residue's last side-chain heavy atom (`CA` for glycine) | That carbene carbon |

Sources: [crosslinks.py](src/alphafold3/common/crosslinks.py#L16-L23), [crosslinks.py](src/alphafold3/common/crosslinks.py#L44-L48)

### Expansion mechanics

When the fold input is parsed, every residue pair is expanded into **one ligand chain (its id comes after the job's last chain) plus two `bondedAtomPairs`** — exactly the format a hand-written covalent ligand would use. The generated component gets a prefixed id (`XL-` + name, e.g. `XL-DSSO`) so it can never shadow a real CCD entry. Because the expansion targets the base vocabulary, **any model that accepts ligands and bonds accepts crosslinks with zero model-side support**.

Sources: [crosslinks.py](src/alphafold3/common/crosslinks.py#L26-L31), [crosslinks.py](src/alphafold3/common/crosslinks.py#L61-L63)

```mermaid
flowchart LR
    J["Input JSON<br/>crosslinks: DSSO, [A,53]-[B,66]"]
    R["CROSSLINKERS registry<br/>bridge: O=[C:1]CCS(=O)CC[C:2]=O"]
    L["New ligand chain<br/>id: XL-DSSO (after job's last chain)"]
    B1["bondedAtomPair 1<br/>A:53 NZ → bridge atom :1 (NHS end)"]
    B2["bondedAtomPair 2<br/>B:66 side-chain atom → bridge atom :2"]
    M["Featurisation sees a<br/>standard ligand + bonds"]
    J --> R
    R --> L
    L --> B1
    L --> B2
    B1 --> M
    B2 --> M
```

Two safeguards govern multi-pair jobs. **A residue can carry at most one crosslink**, because the second bond would over-bond the same atom. With `remove_overlapping` (af3x's default behaviour) a pair touching a residue an earlier pair already claimed is silently dropped; without it, the job is **refused** rather than mis-modelled.

Sources: [crosslinks.py](src/alphafold3/common/crosslinks.py#L29-L34)

> [!TIP]
> The components are not defined ad-hoc at runtime: `python -m alphafold3.common.crosslinks --write` generates `crosslinkers.cif` once, so every port reads the same atoms, names, and ideal geometry — and each definition's bridge SMILES is validated against the supplier's molecular formula for the reagent *with leaving groups restored* (see `crosslinks_test.py`). If you add a linker, that formula check is your guard against a wrong bridge.

Sources: [crosslinks.py](src/alphafold3/common/crosslinks.py#L24-L27), [crosslinks_test.py](src/alphafold3/common/crosslinks_test.py#L1-L1)

### The crosslinker catalog

Fourteen linkers ship in the registry — eleven pure NHS/NHS homobifunctional reagents and three NHS/diazirine photoreactive ones:

| Name | Ends | Notes |
|---|---|---|
| `DSS` | NHS / NHS | Disuccinimidyl suberate — the canonical C8 spacer |
| `BS3` | NHS / NHS | Water-soluble sulfo variant of DSS's bridge |
| `DSG` / `BS2G` | NHS / NHS | Glutarate spacers (BS2G = sulfo) |
| `DSSO` / `DSBU` | NHS / NHS | MS-cleavable (sulfoxide / urea) linkers |
| `CDI` | NHS / NHS | Carbonyldiimidazole — a **single carbonyl** joins both nucleophiles (one attachment atom) |
| `PHOX` | NHS / NHS | PhoX, phenylphosphonic acid spacer |
| `BSPEG5` / `BSPEG9` | NHS / NHS | PEG spacer variants |
| `AZIDE-A-DSBSO` | NHS / NHS | Azide-tagged, acid-cleavable |
| `SDA` / `LCSDA` / `SDAD` | NHS / **diazirine** | Photoreactive; sulfo variants alias to the same bridges |

Supplier spellings resolve through an alias table (`SULFO-SDA → SDA`, `BS(PEG)5 → BSPEG5`, …), so the `name` field tolerates either convention.

Sources: [crosslinks.py](src/alphafold3/common/crosslinks.py#L74-L116)

## Covalent Modifications

Modifications are specified **per entity** in the `sequences` list, each as a CCD code plus a 1-based position. The field name and position key differ by entity type:

| Entity | Field | Position key | Sequence alphabet | Example |
|---|---|---|---|---|
| `protein` | `modifications` | `ptmPosition` | 1-letter amino acids | `{"ptmType": "HY3", "ptmPosition": 1}` — residue 1 becomes hydroxyproline, not proline |
| `rna` | `modifications` | `basePosition` | `A C G U` | `{"modificationType": "2MG", "basePosition": 1}` |
| `dna` | `modifications` | `basePosition` | `A C G T` | `{"modificationType": "6OG", "basePosition": 1}` |

Sources: [input.md](docs/input.md#L206-L237), [input.md](docs/input.md#L263-L288), [input.md](docs/input.md#L304-L327)

The replacement is total: at the given position the canonical residue is *replaced* by the CCD component, which changes the atom layout, the reference geometry, and the token identity downstream. The shipped examples exercise the common cases: ERK2 dual-phosphorylation (`TPO` at 185, `PTR` at 187), a modified RNA hairpin (`PSU`, `5MC`, `OMG`), and methylated CpG dsDNA (`5CM` on both strands).

Sources: [examples/README.md](examples/README.md#L16-L24)

### Chemistry beyond the CCD: three escalation levels

Not every modified entity lives in the 2022-09-28 CCD snapshot the pipeline uses. The input format gives you an escalation path, and choosing the right level is the main skill here:

1. **CCD code** — the default for standard residues, ions (which are just ligands: `{"ccdCodes": ["MG"]}`), and small ligands.
2. **SMILES** — for ligands not in the CCD. The trade-off: a SMILES ligand has no atom names, so it **cannot participate in `bondedAtomPairs`** — which rules out covalent attachment and glycan assembly.
3. **User-provided CCD** (`userCCD` inline or `userCCDPath`) — a CCD mmCIF you supply, giving named atoms, bond orders, and ideal coordinates. Required whenever a custom molecule must bond to something else; also useful to supply a reference conformer when RDKit fails, and usable to *redefine* existing CCD components' ideal coordinates.

Sources: [input.md](docs/input.md#L332-L349), [input.md](docs/input.md#L435-L438), [input.md](docs/input.md#L850-L871), [input.md](docs/input.md#L923-L943)

The user CCD extends to **polymer positions too**: define a peptide-linking component (with the backbone atoms and bond graph appropriate to the residue's position in the chain — mid-chain and terminal differ), name it something that cannot clash with the CCD (avoid underscores), and reference it from `modifications` like any other code:

```json
"modifications": [{"ptmType": "MYMOD", "ptmPosition": 30}]
```

The fork's own guidance on scope: non-canonical amino acids and nucleotides *inside* a chain belong in `modifications` (+ user CCD if needed); external covalent chemistry should generally be a ligand entity plus `bondedAtomPairs`.

Sources: [input.md](docs/input.md#L872-L903)

### External covalent chemistry: bonds and glycans

`bondedAtomPairs` addresses atoms as `[entity_id, residue_id, atom_name]` (1-based residue index; for a single-residue ligand, residue 1). The examples cover both canonical uses: KRAS G12C with sotorasib (`MOV`) bonded to `Cys12:SG`, and the RNase B glycan — a multi-CCD ligand (`NAG NAG BMA MAN MAN`) attached to `Asn34:ND2` with four intra-glycan bonds. Bonds are always covalent; other bond types are not supported, and bonds *between or within* polymer entities are not currently supported.

Sources: [input.md](docs/input.md#L730-L765), [examples/README.md](examples/README.md#L20-L21), [input.md](docs/input.md#L767-L792)

Conformer generation for all of this chemistry runs through RDKit, with a defined fallback chain: RDKit conformer → CCD ideal coordinates (from the user CCD if supplied) → reference coordinates if the CCD entry predates the training cutoff → all-zero coordinates, which surface downstream as `null` confidences for that ligand. If RDKit fails, `--conformer_max_iterations=...` is the first knob to turn.

Sources: [input.md](docs/input.md#L905-L921)

> [!TIP]
> The worked D-peptide example (`examples/regression/5kx0_cyclic_dl_peptide.json`) combines two features on this page: eleven D-amino acids expressed as ordinary `modifications` (`DAS`, `DPR`, `DGL`, …) and an intra-chain disulfide (`Cys8:SG` → `DCys21:SG`) expressed via `bondedAtomPairs`. It runs MSA-free (`unpairedMsa`/`pairedMsa` both `""`), making it the fastest end-to-end smoke test of the special-input path.

Sources: [5kx0_cyclic_dl_peptide.json](examples/regression/5kx0_cyclic_dl_peptide.json#L8-L73), [examples/README.md](examples/README.md#L35-L36)

## Model Support Matrix

Because the three surfaces enter the pipeline differently, model support splits cleanly along those same lines:

| Feature | Mechanism | Who honours it | Hard refusals |
|---|---|---|---|
| Modifications / ligands / bonds | Base AF3 input vocabulary | All AF3-graph models (per-model entity limits in the README) | AF2 raises on ligands/nucleotides/inter-chain bonds rather than folding a protein subset |
| Crosslinks | Compile to ligand + 2 `bondedAtomPairs` | Any model accepting ligands and bonds — no model-side code exists for them | — |
| Cyclic | CLI flag → wrapped relative-position encoding | Every AF3-graph model; trained-in **only for Boltz-2** | BioEmu2 refuses; IntelliFold (stock) accepts-and-ignores; AF2 unread |

Sources: [README.md](README.md#L389-L397), [README.md](README.md#L189-L191), [crosslinks.py](src/alphafold3/common/crosslinks.py#L29-L31)

Pocket and contact constraints — a fourth fork-level input surface, honoured only by the conditioning-trained models (`boltz2`, `chai1`, `bioemu2`) — are documented separately in the input-format page and are out of scope here.

Sources: [input.md](docs/input.md#L794-L807)

## Where to Go Next

- The full JSON schema, dialect conversion, and constraint syntax: [Input JSON Format](4-input-json-format)
- How CCD components and modifications become atom layouts and tokens: [Templates & Featurisation](21-templates-and-featurisation)
- The crosslink expansion is one consumer of the bond machinery — see how bonds flow into the pair representation in [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer)
- Cost and memory consequences of large custom ligands: [Performance, Memory & GPU Portability](23-performance-memory-and-gpu-portability)