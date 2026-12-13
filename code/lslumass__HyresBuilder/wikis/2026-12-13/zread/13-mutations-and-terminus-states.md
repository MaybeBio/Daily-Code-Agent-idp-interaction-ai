

This page documents the two mechanisms HyresBuilder provides for modifying a coarse-grained structure *after* it has been built: **in silico point mutations** (via `HyresBuilder/Mutator.py`) and **terminal charge states** (via `GenPsf.py`). Both operate on the CHARMM-style CG PDB/PSF layer using MDAnalysis' `psfgen` engine — no coordinates are ever hand-placed by HyresBuilder itself; mutations rebuild residue geometry, and terminus states rewrite bead charges. Understanding these two subsystems is essential before moving to [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids) and [System Setup Pipeline](19-system-setup-pipeline).

## Architectural Position: Where Mutation and Terminus Logic Lives

The mutation and terminus subsystems are deliberately decoupled. Mutations transform a **PDB** (geometry + identity), while terminus states transform a **PSF** (topology + charges). They share one dependency — `utils.load_ff`, which resolves bundled CHARMM topology files by model name — but run in different pipeline stages.

```mermaid
flowchart LR
    subgraph Builder["Structure Building (upstream)"]
        SEQ[Sequence / AA PDB] --> CG[CG PDB]
    end
    subgraph Mut["Mutator.py"]
        CG -->|mutate / mut| MUTPDB[Mutated CG PDB]
    end
    subform1[" "]
    subgraph Term["GenPsf.py"]
        MUTPDB -->|genpsf / custom_genpsf / _fast| PSF[PSF + terminus charges]
    end
    PSF --> SIM[Simulation Setup]
```

Both modules load the same topology stack through [utils.py](HyresBuilder/utils.py#L77-L143): `load_ff('Protein')` returns `top_hyres_mix.inp` / `param_hyres_mix.inp`, and `load_ff('RNA')` returns the iConRNA pair. The mutator loads only Protein + RNA topologies; `genpsf` additionally loads DNA, AGs, and Metabolite topologies so one PSF can cover mixed systems.

Sources: [Mutator.py](HyresBuilder/Mutator.py#L1-L35), [utils.py](HyresBuilder/utils.py#L77-L143), [GenPsf.py](HyresBuilder/GenPsf.py#L413-L429)

## Point Mutation Pipeline: psfgen-Driven Residue Rebuilding

The public entry point is `mutate(pdb_in, sites, mutations, pdb_out=None, segid='P001')`. Its design follows a two-layer pattern: a thin **normalization layer** (`mutate`) that converts scalar or list inputs into matched parallel lists, and a **core execution layer** (`mut`) that drives psfgen. A single mutation type is broadcast across all sites — `mutate('protein.pdb', [10, 20, 30], 'ALA')` alanine-scans three positions in one call. When `pdb_out` is omitted, the output defaults to `<input stem>_mut.pdb` in the same directory.

| Parameter | Type | Behavior |
|---|---|---|
| `pdb_in` | `str` | Input CG PDB; raises `FileNotFoundError` if missing |
| `sites` | `int \| list[int]` | Residue numbers; scalar auto-wrapped into a list |
| `mutations` | `str \| list[str]` | 3-letter codes; single value broadcast to all sites |
| `pdb_out` | `str, optional` | Defaults to `<stem>_mut.pdb` alongside input |
| `segid` | `str` | Must start with `P` (protein) or `R` (RNA); default `P001` |

Sources: [Mutator.py](HyresBuilder/Mutator.py#L44-L102), [Mutator.py](HyresBuilder/Mutator.py#L81-L97)

The core `mut()` function executes a strict five-step psfgen sequence. First it loads the RNA and Protein topologies via `utils.load_ff` (note: *both* are always loaded regardless of target molecule type). It then registers the input PDB as a segment, passing the mutation table — `(resid, new_resname)` pairs — into psfgen's `add_segment(..., mutate=site_mut)`. After coordinate reading, three reconstruction steps repair the mutated residue: `guess_coords()` places atoms absent from the original residue, and `regenerate_angles()` / `regenerate_dihedrals()` rebuild covalent geometry that references the changed atoms.

```mermaid
flowchart TD
    A[Validate pdb_in exists + lists match length] --> B["Load FF topologies<br/>utils.load_ff('RNA') + load_ff('Protein')"]
    B --> C["Build mutation table<br/>(resid, resname.upper()) pairs"]
    C --> D{"segid prefix?"}
    D -->|P*| E["add_segment auto_angles=False"]
    D -->|R*| F["add_segment auto_angles=False<br/>auto_dihedrals=False"]
    D -->|other| G[ValueError]
    E --> H[read_coords]
    F --> H
    H --> I[guess_coords]
    I --> J[regenerate_angles + regenerate_dihedrals]
    J --> K[write_pdb]
```

The segment routing branch is the molecule-type dispatch: protein segments are registered with auto angle generation disabled, while RNA segments additionally disable automatic dihedral generation — mirroring the convention used in PSF generation where only protein chains get auto-generated angle terms.

Sources: [Mutator.py](HyresBuilder/Mutator.py#L105-L147), [Mutator.py](HyresBuilder/Mutator.py#L149-L172)

> [!TIP]
> Mutations happen *at segment registration time*, not as a post-hoc edit — the `mutate` table is passed into `add_segment` itself (Mutator.py L142/L145). This means the mutated residue's bonds, angles, dihedrals, and impropers are built from the *new* residue's topology definition from the start, and the subsequent `guess_coords()` → `regenerate_*()` chain only fills in geometry. If a mutated residue fails here, the cause is almost always a residue name absent from the loaded topology files, not a coordinate problem.

## Command-Line Interface for Mutations

`Mutator.py` doubles as a standalone script with positional input/output PDB paths and named mutation arguments. The CLI independently re-implements the broadcast rule: if one mutation type is given for many sites, it is replicated; mismatched multi-vs-multi lists raise a `ValueError` with explicit guidance.

```bash
# Single mutation
python mutator.py input.pdb output.pdb -s 123 -m ALA

# Multiple mutations, paired with sites
python mutator.py input.pdb output.pdb -s 123 456 789 -m ALA GLY TRP

# Broadcast one type across all sites (alanine scan)
python mutator.py input.pdb output.pdb -s 123 456 789 -m ALA

# RNA chain: switch segment ID to R-prefix
python mutator.py rna.pdb rna_mut.pdb -s 10 20 -m G C -d R001
```

| CLI Flag | Default | Purpose |
|---|---|---|
| `input_pdb`, `output_pdb` (positional) | required | Source and destination PDB paths |
| `-s / --sites` | required | One or more integer residue numbers |
| `-m / --mutations` | required | 3-letter residue codes |
| `-d / --segid` | `P001` | `P001…` for protein, `R001…` for RNA |
| `-v / --verbose` | off | Prints full traceback on failure |

Sources: [Mutator.py](HyresBuilder/Mutator.py#L174-L206), [Mutator.py](HyresBuilder/Mutator.py#L227-L252)

## Terminus States: The Charge Model

The HyRes protein topology defines every residue — and every bead — with **zero charge** ([top_hyres_mix.inp](HyresBuilder/forcefield/top_hyres_mix.inp#L66-L82) shows `RESI ALA 0.00000` with all five atoms at 0.00). The topology declares `DEFA FIRS NTER LAST CTER` and terminal atom types (`DECL -C -O +N +H +CA`), but contains no explicit NTER/CTER patch blocks. Consequently, terminal charge states are **not** patches applied at segment build time — they are direct charge edits on two specific backbone beads: the N-terminal **N** bead and the C-terminal **O** bead.

`set_terminus(gen, segid, charge_status)` implements this for protein segments only (any segid starting with `P`). It locates the terminal residue numbers with `gen.get_resids(segid)` (first and last), then calls psfgen's `set_charge` on the named beads:

| `charge_status` | N-terminal `N` bead | C-terminal `O` bead | Net terminal charge |
|---|---|---|---|
| `neutral` (default) | untouched (0.00) | untouched (0.00) | 0 |
| `charged` | **+1.00** | **−1.00** | 0 (zwitterionic) |
| `NT` | **+1.00** | untouched | +1 |
| `CT` | untouched | **−1.00** | −1 |
| `positive` | **−1.00** | **−1.00** | −2 |

> [!TIP]
> Two implementation subtleties deserve attention. First, the `'positive'` branch assigns **−1.00 to the N-terminal N bead** — identical in both independent implementations (`GenPsf.py` L388 and L526) — so despite its name it produces two negative terminal charges; verify this matches your physical intent before use. Second, the guard-clause error message claims `'neutral'` is supported, but there is no neutral branch: neutral is instead enforced by the *callers*, which skip `set_terminus` entirely when `terminal == 'neutral'` (GenPsf.py L446-L448, L496-L498, L606-L607). Passing `'neutral'` directly to `set_terminus` would hit the error branch.

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L377-L392), [top_hyres_mix.inp](HyresBuilder/forcefield/top_hyres_mix.inp#L55-L64), [top_hyres_mix.inp](HyresBuilder/forcefield/top_hyres_mix.inp#L66-L82)

## Terminus Integration: Three Execution Paths, One Semantic

Terminus application is wired into all three PSF generation functions, each with an identical guard: `if terminal != "neutral"`. The classic paths — `genpsf` (single multi-chain PDB) and `custom_genpsf` (pdb/num lists) — call `set_terminus` through a live psfgen session after all segments are registered. The performance path, `custom_genpsf_fast`, builds one template PSF per molecule type, then applies `_apply_terminus_to_template` — an in-memory twin of `set_terminus` that edits parsed atom tokens directly (resid at index 2, atom name at index 4, charge at index 6) — before stamping out copies via `replicate_segment`. The fast path applies termini **only to `P`-type templates** and prints a warning if the N/O bead is missing from the terminal residue.

```mermaid
flowchart TD
    CLI["CLI -t/--ter<br/>neutral | charged | NT | CT | positive"]
    CLI --> GEN1["genpsf(pdb_in, psf_out, terminal)"]
    CLI --> GEN2["custom_genpsf(pdb_list, num_list, terminal)"]
    CLI --> GEN3["custom_genpsf_fast(..., terminal)"]
    GEN1 -->|terminal != neutral| S1["set_terminus<br/>(psfgen set_charge)"]
    GEN2 -->|terminal != neutral| S1
    GEN3 -->|P-type, terminal != neutral| S2["_apply_terminus_to_template<br/>(token-level charge edit)"]
    S1 --> OUT[PSF]
    S2 --> OUT
```

The Python API mirrors the CLI: `genpsf(pdb_in, psf_out, terminal='neutral', RNA='mix')`, `custom_genpsf(pdb_list, num_list, psf_out, terminal='neutral', RNA='mix')`, and `custom_genpsf_fast(...)`. Because the fast path pre-edits the template once and then replicates, all copies of a chain in a `--custom --fast` PSF receive identical terminus charges — which is exactly what LLPS condensate packing with hundreds of identical chains requires ([LLPS Condensate Packing](28-llps-condensate-packing)).

Sources: [GenPsf.py](HyresBuilder/GenPsf.py#L413-L452), [GenPsf.py](HyresBuilder/GenPsf.py#L454-L500), [GenPsf.py](HyresBuilder/GenPsf.py#L502-L530), [GenPsf.py](HyresBuilder/GenPsf.py#L606-L612), [GenPsf.py](HyresBuilder/GenPsf.py#L706-L757)

## End-to-End Workflow and Correct Ordering

The canonical order is: **build → mutate → generate PSF with terminus state**. Mutation rewrites the PDB (identity and geometry); terminus charging happens downstream during PSF generation and does not touch coordinates. Two rules keep this safe:

1. **Mutate before `GenPsf`.** A mutated PDB re-enters the normal chain-splitting and segment-ID pipeline unchanged — psfgen already regenerated angles/dihedrals, so the mutation output is "PSF-ready" by construction.
2. **Termini apply per segment, not per residue.** `set_terminus` charges only the first/last residue of each protein segment; mutating an interior residue never affects terminal charges, and RNA segments (`R*`) are never terminus-charged — the function explicitly filters on the `P` prefix.

| Operation | Input → Output | Coordinate change | Charge change | Module |
|---|---|---|---|---|
| Point mutation | PDB → PDB | Guessed for new atoms; angles/dihedrals regenerated | None | `Mutator.py` |
| Terminus state | PDB → PSF | None | N/O terminal beads rewritten | `GenPsf.py` |

Sources: [Mutator.py](HyresBuilder/Mutator.py#L16-L26), [GenPsf.py](HyresBuilder/GenPsf.py#L377-L392), [GenPsf.py](HyresBuilder/GenPsf.py#L446-L450)

## Next Steps

To see where mutated structures and terminus states flow next, continue with [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids) for the full segment-ID and chain-splitting mechanics, [System Setup Pipeline](19-system-setup-pipeline) for how the PSF enters OpenMM system construction, and [Custom OpenMM Force Construction](14-custom-openmm-force-construction) for how the charged beads participate in the HyRes force field. For the bundled topology files that define residue neutrality by default, see [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files).