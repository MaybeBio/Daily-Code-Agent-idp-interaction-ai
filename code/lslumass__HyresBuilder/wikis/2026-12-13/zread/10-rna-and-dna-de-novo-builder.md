

This page covers **de novo coarse-grained nucleic acid construction** in HyresBuilder: generating iConRNA/iConDNA structures — plus the companion poly-phosphate (polyP) and PEG polymer builders — directly from a one-letter sequence, with no all-atom input template required. It explains the bead topology, the geometric placement algorithm, the Python/CLI interfaces, and how the builder's output connects to the rest of the pipeline. For converting an *existing* all-atom structure to CG, see [All-Atom to CG Conversion](11-all-atom-to-cg-conversion); for the physical model behind these beads, see [iConRNA & DNA Model](8-iconrna-and-dna-model).

Everything documented here lives in a single module, [`HyresBuilder/iConBuilder.py`](HyresBuilder/iConBuilder.py#L1-L45), whose module docstring states its contract precisely: it "builds iConRNA coarse-grained RNA and DNA PDB files directly from a single-letter nucleotide sequence," placing each nucleotide from a fixed set of reference bead coordinates stacked along the z-axis at a 3.63 Å rise per step to produce "a canonical A-form–like helical geometry" (S. Li and J. Chen, *PNAS*, 2025, 122, e2504583122).

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L1-L45)

## Architectural Position & Entry Points

The builder is the sequence-driven front door of the nucleic acid workflow. It consumes only a name and a sequence string, and produces a CG PDB that feeds directly into PSF generation and OpenMM system setup:

```mermaid
flowchart TD
    A["Input: name stem + one-letter sequence"] --> B{"Dispatch logic<br/>in main()"}
    B -->|"letters e.g. AUCGAUCG"| C["build_rna → readRNAmap"]
    B -->|"d-prefix e.g. dATCG"| D["build_dna → readDNAmap"]
    B -->|"P10"| E["build_polyP"]
    B -->|"EO20"| F["build_peg"]
    C --> G["Validation:<br/>alphabet + non-empty name"]
    D --> G
    G --> H["Per-residue placement:<br/>reference beads → transform to anchor"]
    H --> I["Anchor advance:<br/>C1 position + 3.63 Å in z"]
    I --> H
    H --> J["Fixed-format PDB<br/>REMARK headers + ATOM records"]
    J --> K["GenPsf.genpsf<br/>segment IDs: R001 / D001 / S001"]
    K --> L["utils.setup / iConRNA_setup<br/>OpenMM System + Simulation"]
```

Two entry points are registered. The **console script** is declared in `pyproject.toml` as `iconbuilder = "HyresBuilder.iConBuilder:main"` alongside `pepbuilder`, `genpsf`, and others. The **Python API** consists of four public functions — `build_rna`, `build_dna`, `build_polyP`, `build_peg` — exported from `HyresBuilder.iConBuilder`. Note that older documentation (README, `docs/source/quickstart.rst`) references a package-level alias `from HyresBuilder import RNABuilder`, but the current `HyresBuilder/__init__.py` is only 34 lines and does not define that alias — see the API-drift tip in [Using the Builder](#using-the-builder) below.

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L506-L574), [pyproject.toml](pyproject.toml#L43-L49), [README.md](README.md#L49-L67), [quickstart.rst](docs/source/quickstart.rst#L59-L76), [\_\_init\_\_.py](HyresBuilder/__init__.py#L1-L34)

## The iConRNA Bead Topology

The geometric heart of the module is the `maps` dictionary ([iConBuilder.py](HyresBuilder/iConBuilder.py#L51-L94)): for each one-letter base it stores a tuple list of `(map index, bead name, x, y, z)` reference coordinates. The topology is deliberately minimal — geometry depends only on the **purine/pyrimidine class**, not the base identity:

- **Purines (A, G)** share an identical 7-bead layout: `P, C1, C2, NA, NB, NC, ND`
- **Pyrimidines (C, U, T)** share an identical 6-bead layout: `P, C1, C2, NA, NB, NC`

The bead names map onto physical roles defined in the bundled force field topology `top_RNA_mix.inp`: `P` is the phosphate bead (mass type `RP`, carrying the residue's full −1.00 charge), `C1`/`C2` are ribose-ring beads (`RS1`/`RS2`), and `NA`–`ND` are base beads (`RA*`/`RG*`/`RC*`/`RU*` mass types annotated as `-C-N-`, `-C=N-C-`, etc. in the topology file). Within a residue, the topology bonds `P–C1–C2`, links `C1–(+P)` to the next phosphate, and connects `C2` to the base ring (`NA–NB–NC–ND`).

| Class | Bases | Beads per residue | RNA residue name | DNA residue name (as written) |
|---|---|---|---|---|
| Purine | A, G | 7: `P C1 C2 NA NB NC ND` | `ADE`, `GUA` | ` DA`, ` DG` |
| Pyrimidine | C, U / T | 6: `P C1 C2 NA NB NC` | `CYT`, `URA` | ` DC`, ` DT` |

Residue naming is applied by the map loaders: `readRNAmap` assigns `ADE/GUA/CYT/URA` with segment ID `RNA`, while `readDNAmap` assigns ` DA/DG/ DC/ DT` (a leading space right-justifies the three-character PDB resname field, so downstream parsers see `DA/DG/DC/DT`) with segment ID `DNA`. Every output ATOM record uses chain ID `X`, occupancy `1.00`, and B-factor `0.00`, emitted through the fixed-width formatter `printcg`.

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L51-L138), [iConBuilder.py](HyresBuilder/iConBuilder.py#L116-L120), [top_RNA_mix.inp](HyresBuilder/forcefield/top_RNA_mix.inp#L4-L52)

## Inside `_build`: From Sequence to Helix

Both `build_rna` and `build_dna` delegate to a shared core, `_build(name, sequence, map_func, molecule)` ([iConBuilder.py](HyresBuilder/iConBuilder.py#L152-L178)). The algorithm is a pure **rigid-translation stacker** — there is no torsion sampling, no energy minimization, and no randomness:

1. **Validate** — reject an empty name (`_validate_name`) and any sequence character outside the alphabet (`_validate_sequence`, raising a `ValueError` that lists both the offending bases and the supported set). The sequence is uppercased first, so input is case-insensitive.
2. **Stage** — the first anchor point is `(9000.0, 9000.0, 9000.0)`, deliberately far from the origin.
3. **Place each residue** — load the class reference beads from `maps`, increment atom serials (`atom[1] += idx`) and residue numbers (`atom[5] += res`), then `transform()` subtracts the offset between the reference P bead and the anchor so the new phosphate lands exactly on the anchor.
4. **Advance the anchor** — the next anchor is `ref = [C1.x, C1.y, C1.z + 3.63]`: the current residue's `C1` bead position, shifted 3.63 Å along z.
5. **Emit** — `printcg` writes each ATOM line; REMARK headers record the model name, author credit, the PNAS citation, and the full sequence; `END` terminates the file.

Because the intra-residue geometry is fixed, each residue receives a **constant rigid translation**. For purines you can compute it directly from the map: `C1 − P = (−3.876, −0.566, −0.706)` Å, so the per-step displacement is `(−3.876, −0.566, +2.924)` Å — a uniform helical climb along z that realizes the "A-form–like" geometry promised in the module docstring.

> [!TIP]
> The anchor always starts at `(9000, 9000, 9000)` — every builder-generated chain is staged far outside any simulation box. This is intentional: it lets you concatenate or pack many chains (e.g., with packmol for condensate setups) before any coordinate normalization, and it matches the same staging convention used inside `build_polyP` and `build_peg`.

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L100-L178), [iConBuilder.py](HyresBuilder/iConBuilder.py#L141-L149)

## Using the Builder

### Python API

The four public functions share the same output convention: write `<name>.pdb` to the current working directory, return `None`, and raise `ValueError`/`RuntimeError` on bad input rather than silently producing a file.

| Function | Signature | Alphabet / inputs | Output residues | Placement strategy |
|---|---|---|---|---|
| `build_rna` | `(name, sequence)` | `A U C G` (case-insensitive) | `ADE GUA CYT URA` | z-stacked rigid translations, 3.63 Å anchor rise |
| `build_dna` | `(name, sequence)` | `A T C G` (case-insensitive) | `DA DG DC DT` | identical core via `readDNAmap` |
| `build_polyP` | `(name, n, seed=None)` | integer `n ≥ 1` | `PHO × n` | self-avoiding random walk |
| `build_peg` | `(name, n, seed=None)` | integer `n ≥ 1` | `PEG × n` (EO bead) | freely-rotating chain |

The verified, drift-proof import is the module itself:

```python
from HyresBuilder.iConBuilder import build_rna, build_dna

build_rna("myrna", "AUCGAUCG")   # → myrna.pdb
build_dna("mydna", "ATCGATCG")   # → mydna.pdb
```

The README's canonical example (`examples/build_RNA.py`) mirrors the name-first argument order: `RNABuilder.build("name", "sequence")` produces `name.pdb`.

> [!TIP]
> Expect API-name drift across documentation layers: `docs/source/quickstart.rst` and the README show `from HyresBuilder import RNABuilder` with a CLI named `rnabuilder`, while the current package registers `iconbuilder` in `pyproject.toml` and `__init__.py` exports no `RNABuilder` alias. Similarly, `build_dna`'s docstring advertises the older `DAD/DGU/DCY/DTH` residue names, whereas `readDNAmap` actually writes `DA/DG/DC/DT`. Both naming families are accepted downstream (see [Downstream Integration](#downstream-from-builder-output-to-a-runnable-system)), but for new code prefer the direct module import and the `iconbuilder` console script.

### Command-Line Interface

`iconbuilder name seq` dispatches on the *shape* of the sequence string, using a repeat shorthand (`motif + count`) parsed via `re.fullmatch(r'([A-Za-z]+?)(\d+)')`:

| Input pattern | Routed to | Example | Result |
|---|---|---|---|
| Plain letters | `build_rna` | `iconbuilder myrna AUCGAUCG` | `myrna.pdb` |
| Letters + count | `build_rna`, motif tiled | `iconbuilder polyA A100` | 100-mer polyA |
| Lowercase `d` prefix | `build_dna` | `iconbuilder mydna dATCGATCG` | `mydna.pdb` |
| `d` prefix + count | `build_dna` | `iconbuilder mydna dA100` | 100-mer poly(dA) |
| `P` + count | `build_polyP` | `iconbuilder polyP P10` | 10 phosphates |
| `EO` + count | `build_peg` | `iconbuilder peg EO20` | 20 EO beads |

The lowercase-`d` prefix is an explicit ambiguity guard: uppercase sequences are always RNA, so `dA100` and `A100` never collide. Any string matching none of these shapes raises a `ValueError` whose message enumerates all four accepted grammars.

### Validation & Troubleshooting

| Symptom | Cause | Resolution |
|---|---|---|
| `ValueError: Invalid RNA nucleotide(s): X` | Character outside `A/U/C/G` (or `A/T/C/G` for DNA) | Remove or remap the offending base; message lists supported bases |
| `ValueError: Output name must not be empty` | Empty `name` argument | Supply a file stem; output is always `<name>.pdb` |
| `RuntimeError: Failed to build a collision-free polyP chain after 1000 attempts` | `build_polyP` random walk trapped by excluded volume for large `n` | Reduce `n` or pass a different `seed` |
| `ImportError: psfgen is required` | Package-level guard at import time | `conda install -c conda-forge psfgen` |

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L181-L241), [iConBuilder.py](HyresBuilder/iConBuilder.py#L506-L574), [iConBuilder.py](HyresBuilder/iConBuilder.py#L269-L284), [\_\_init\_\_.py](HyresBuilder/__init__.py#L25-L32), [build_RNA.py](examples/build_RNA.py#L1-L3)

## Companion Builders: polyP & PEG

The same module ships two single-bead polymer builders that share the staging coordinate and PDB-writing conventions but replace deterministic stacking with **randomized, constraint-satisfied chain growth** — both use retry loops (50 candidate placements per bead, up to 1000 full-chain restarts) and optional seeding for reproducibility:

| Property | `build_polyP` | `build_peg` |
|---|---|---|
| Bead / residue name | `P` / `PHO` | `EO` / `PEG` |
| Bond length | exactly 2.7 Å | exactly 3.5 Å |
| Bond angle | P–P–P strictly > 90° | fixed at 123° (matching C–C–O / C–O–C backbone geometry) |
| Chain growth | random walk with a general +z bias; each step direction drawn uniformly from the unit sphere | freely-rotating chain: torsion sampled uniformly, bond angle enforced via tilt of 180° − 123° = 57° |
| Excluded volume | non-adjacent beads > 4.0 Å apart (5.0 Å is deliberately *not* used — it would force all bond angles > 135° given the 2.7 Å bond) | non-adjacent beads > 5.0 Å (0.5 nm) |
| Failure mode | `RuntimeError` after 1000 restarts | `RuntimeError` after 1000 restarts |
| Written segment ID | `S001` | `PEG` |

These builders exist because polyP and PEG are common co-solutes in biomolecular condensate studies; their residue names (`PHO`, `PEG`) are recognized by `GenPsf` as the "polymer" chain class, distinct from RNA and DNA.

Sources: [iConBuilder.py](HyresBuilder/iConBuilder.py#L244-L284), [iConBuilder.py](HyresBuilder/iConBuilder.py#L286-L366), [iConBuilder.py](HyresBuilder/iConBuilder.py#L369-L407)

## Downstream: From Builder Output to a Runnable System

The builder's PDB is the *input contract* for the rest of the pipeline, and the coupling points are worth knowing when debugging:

- **Chain classification** — `GenPsf.split_chains` detects molecule type purely from residue names: `rnas = ["ADE", "GUA", "CYT", "URA", "A", "G", "C", "U"]`, `dnas = ["DAD", "DCY", "DTH", "DGU", "DA", "DG", "DC", "DT"]`, and `polymer = ['PHO', 'PEG']`. This list is why both the docstring's `DAD`-style and the code's `DA`-style DNA names work.
- **Segment IDs** — during `genpsf`, each chain receives a four-character ID: type prefix (`R` for RNA, `D` for DNA, `S` for polyP/PEG) plus a hybrid-36 counter (`R001`, `D001`, `S001`, …), supporting up to 68,391 chains per type. The `RNA`/`DNA` segment names the builder writes into columns 73–76 are placeholders replaced by this scheme.
- **Force field binding** — `utils.load_ff('RNA')` resolves `top_RNA_mix.inp`/`param_RNA_mix.inp` and `load_ff('DNA')` resolves `top_DNA_mix.inp`/`param_DNA_mix.inp` from inside the installed package via `importlib.resources` — no path configuration needed.

| Builder | Residue names emitted | `GenPsf` type → segment prefix | Topology/parameter files loaded |
|---|---|---|---|
| `build_rna` | `ADE GUA CYT URA` | `R` → `R001…` | `top_RNA_mix.inp` / `param_RNA_mix.inp` |
| `build_dna` | `DA DG DC DT` | `D` → `D001…` | `top_DNA_mix.inp` / `param_DNA_mix.inp` |
| `build_polyP` | `PHO` | `S` → `S001…` | `PHO` mass defined in `top_RNA_mix.inp` |
| `build_peg` | `PEG` | `S` → `S001…` | recognized via `GenPsf` polymer list |

From there, `utils.setup` (mixed protein/RNA/DNA systems) or `utils.iConRNA_setup` (pure iConRNA systems, as driven by `scripts/run_iConRNA.py`) assembles the OpenMM `System` and `Simulation`. Those stages — segment-ID assignment details, the custom force construction, and the Mg²⁺-dependent electrostatics that make RNA phosphates interesting — are documented in [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids), [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files), [RNA Stacking & Base Pairing Potentials](16-rna-stacking-and-base-pairing-potentials), and [System Setup Pipeline](19-system-setup-pipeline). To fill a simulation box with many builder-generated chains, continue to [LLPS Condensate Packing](28-llps-condensate-packing).

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L301-L331), [GenPsf.py](HyresBuilder/GenPsf.py#L413-L450), [GenPsf.py](HyresBuilder/GenPsf.py#L20-L42), [utils.py](HyresBuilder/utils.py#L77-L143), [run_iConRNA.py](scripts/run_iConRNA.py#L46-L56)

## Summary & Related Pages

The de novo builder trades conformational realism for absolute simplicity: fixed reference geometry per purine/pyrimidine class, deterministic rigid stacking along z at a 3.63 Å anchor rise, strict input validation, and a PDB output that downstream tools classify by residue name alone. Randomness appears only in the polyP/PEG companions, and even there it is fully seed-controllable. The built structure is an *initial guess* — an idealized single-strand helix — meant to be relaxed by the simulation workflow that follows, not a folded structure.

Suggested reading progression from here:

1. [iConRNA & DNA Model](8-iconrna-and-dna-model) — the physical meaning of the `P/C1/C2/NA–ND` beads you just placed.
2. [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids) — how `GenPsf` consumes the builder PDB.
3. [System Setup Pipeline](19-system-setup-pipeline) — turning PDB + PSF into an OpenMM system.
4. [LLPS Condensate Packing](28-llps-condensate-packing) — assembling many staged chains into a condensate box.
5. [Example Notebooks & Scripts](5-example-notebooks-and-scripts) — runnable end-to-end scripts including `examples/build_RNA.py` and `scripts/run_iConRNA.py`.
