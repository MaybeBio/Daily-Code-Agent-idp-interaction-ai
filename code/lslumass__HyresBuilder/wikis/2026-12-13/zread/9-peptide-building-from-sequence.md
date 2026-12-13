

This page explains how `HyresBuilder.PeptideBuilder` constructs a coarse-grained (CG) HyRes protein structure **directly from a single-letter amino acid sequence**, with no all-atom input required. It covers the residue template database, the Kabsch-based sequential alignment algorithm, conformational randomization and clash screening, and both invocation paths (Python API and the `pepbuilder` CLI). The output is a CG PDB ready for PSF generation and simulation.

## Why De Novo Coarse-Grained Building

The HyRes protein model represents each residue with backbone atoms (N, CA, C, O, amide H) plus one or more CG side-chain beads. Because the target representation is already coarse-grained, there is no need to start from an all-atom structure: the builder places each residue sequentially by aligning its backbone onto the preceding residue with the **Kabsch superposition algorithm**, producing a connected chain with chemically reasonable local geometry in O(N) time. This makes it the fastest entry point into the HyRes workflow when you only have a sequence string.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L1-L9), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L20-L38)

The module is intentionally minimal in dependencies — it imports only `numpy` and `random`. All force-field machinery lives elsewhere in the package; the builder's sole contract is sequence in, CG PDB out.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L47-L53), [pyproject.toml](pyproject.toml#L24-L26)

## Module Anatomy at a Glance

`PeptideBuilder.py` is organized as a template database followed by a small set of pure geometric functions and one orchestrator. Each function has a single responsibility, which makes the pipeline easy to trace and to modify (see [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks)).

| Component | Location | Responsibility |
|---|---|---|
| `AA_THREE_LETTER` | dict | Single-letter → three-letter residue name mapping for PDB output |
| `AMINO_ACID_STRUCTURES` | dict | All 20 residue templates (primary `X` + alternate `X0` conformations) |
| `get_amino_acid` / `get_coords` / `get_from_ref` | helpers | Template lookup and coordinate-subset extraction |
| `kabsch` | function | Optimal rotation + translation between point sets via SVD |
| `align_residues` | function | Superpose residue B onto residue A using the peptide-bond overlap atoms |
| `detect_clashes` | function | Cα-only steric clash screen |
| `build_peptide` | orchestrator | Full pipeline: place, randomize, translate, screen, retry, write |
| `main` | CLI | `argparse` front end, registered as the `pepbuilder` console script |

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L55-L62), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L560-L598), [pyproject.toml](pyproject.toml#L43-L49)

The overall control flow of `build_peptide` is a **build → translate → screen → retry** loop, with the per-residue placement loop nested inside each attempt:

```mermaid
flowchart TD
    START["build_peptide(name, sequence)"] --> LOOP["Attempt 1 .. max_retries"]
    LOOP --> PLACE["Place residues sequentially<br/>(template selection + Kabsch alignment)"]
    PLACE --> TRANS["Translate chain so the first CA sits at<br/>(5000, 5000, 5000) Å"]
    TRANS --> GATE{"random_conf and check_clash?"}
    GATE -- "No" --> WRITE["write_pdb → name.pdb"]
    GATE -- "Yes" --> DET{"detect_clashes:<br/>non-sequential CA pair below threshold?"}
    DET -- "No clashes" --> WRITE
    DET -- "Clashes, attempts remain" --> LOOP
    DET -- "Clashes, attempts exhausted" --> WARN["Print warning, accept structure"]
    WARN --> WRITE
```

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L719-L777)

## The Residue Template Database

`AMINO_ACID_STRUCTURES` is a dictionary of fragment coordinates keyed by single-letter code. Each template is not merely a residue — it is a **residue plus both flanking peptide bonds**: it begins with the preceding residue's carbonyl (`C-`, `O-`) and ends with the next residue's amide nitrogen pair (`N+`, `H+`). This overlap is what allows consecutive templates to be stitched together by superposition, with peptide-bond geometry baked into the template coordinates.

| Template token | Chemical identity | Role during assembly |
|---|---|---|
| `C-`, `O-` | Carbonyl C/O of the *preceding* residue | Aligned *onto* the previous residue's `C`, `O` |
| `N`, `H` | This residue's amide N–H | Alignment targets (`H` omitted when proline is involved) |
| `CA` … `C`, `O` | This residue's backbone core | Emitted into the output PDB |
| `N+`, `H+` | Amide N–H of the *next* residue | Reference atoms for aligning the next residue; never emitted |

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L64-L112), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L600-L617)

Most residues carry **two template entries**: a primary conformation (key `X`) and an alternate backbone conformation (key `X0`), enabling optional conformational sampling during the build. Proline is the exception — it has only the primary `P` entry and no alternate, consistent with its constrained ring geometry.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L10-L18), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L545-L558)

The side-chain bead granularity of the emitted structure varies by residue class — this is the physical content of the HyRes CG representation that the builder produces:

| Residue class | Residues | Emitted atoms per residue | Side-chain beads | Atoms/residue |
|---|---|---|---|---|
| Glycine | `G` | N, H, CA, C, O | — | 5 |
| Single-bead | `A C D E N Q S T V I L M` | N, H, CA, C, O | CB | 6 |
| Proline | `P` | N, CA, C, O (**no amide H**) | CB | 5 |
| Long-chain | `K`, `R` | N, H, CA, C, O | CB, CC | 7 |
| Bulky/aromatic | `H`, `F`, `Y` | N, H, CA, C, O | CB, CC, CD | 8 |
| Tryptophan | `W` | N, H, CA, C, O | CB, CC, CD, CE, CF | 10 |

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L66-L112), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L377-L544)

> [!TIP]
> Read the template comments carefully: the alternate entries `V0`, `I0`, `L0`, `M0`, `S0`, `T0`, `N0`, `Q0`, `C0`, `D0`, `E0` are all annotated `# Alanine` and carry verbatim alanine-alternate coordinates. Conformational randomization therefore varies the **backbone shape** (phi/psi context), not true side-chain rotamers — only `G0`, `R0`, `K0`, `H0`, `F0`, `Y0`, `W0` carry distinct coordinate frames.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L113-L136), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L209-L220)

## The Sequential Alignment Algorithm

Each residue after the first is placed by a three-step geometric operation: extract the correspondence sets, solve for the optimal rigid-body transform, and apply it to the full template. The correspondence maps residue B's **leading peptide unit** (`C-`, `O-`, `N`, plus `H` when neither residue is proline) onto residue A's **trailing peptide unit** (`C`, `O`, `N+`, plus `H+`):

```mermaid
flowchart LR
    subgraph RA["Residue A (already placed, chain frame)"]
        A1["N · H · CA · beads · C · O"] --- A2["N+ · H+"]
    end
    subgraph RB["Residue B (template frame)"]
        B1["C- · O-"] --- B2["N · H · CA · beads · C · O"] --- B3["N+ · H+"]
    end
    A2 <-. "Kabsch correspondence" .-> B1
    B3 -. "carried forward for residue B's successor" .-> NEXT["next residue"]
```

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L606-L620)

The transform itself is computed by `kabsch`, a textbook SVD implementation: center both point sets, form the cross-covariance matrix `H = P_centeredᵀ @ Q_centered`, take `R = VᵀUᵀ` from `svd(H)`, and correct the improper-rotation case by flipping the last row of `Vt` when `det(R) < 0`. This reflection guard is essential — without it, the superposition could mirror the side-chain bead across the backbone plane.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L585-L598)

Two assembly details are easy to miss when reading the code. First, the **first residue** is emitted directly from its template with the two leading and two trailing overlap atoms trimmed (`res0[2:-2]`), since it has no predecessor to align to and no successor yet. Second, every subsequent residue emits only atoms **not** in `{C-, O-, N+, H+}` — the overlap tokens are consumed for alignment and then discarded, so each residue contributes exactly its own backbone plus side-chain beads.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L736-L746), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L622-L639)

Proline requires special handling at two points: its template contains no amide `H` (the ring nitrogen cannot donate a backbone hydrogen bond), and `align_residues` drops `H`/`H+` from the correspondence set whenever **either** the reference or the incoming residue is proline, keeping the Kabsch system well-defined.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L545-L555), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L610-L613)

The per-residue placement loop therefore looks like this:

```mermaid
flowchart TD
    R["Residue i of the sequence"] --> ALT{"random_conf and<br/>(i+1) mod 4 == 0 and<br/>alternate X0 exists?"}
    ALT -- "Yes" --> PICK["res_key = random.choice(X, X0)"]
    ALT -- "No" --> BASE["res_key = X"]
    PICK --> FIRST{"i == 0?"}
    BASE --> FIRST
    FIRST -- "Yes" --> TRIM["Emit template[2:-2]<br/>(strip C-, O-, N+, H+)"]
    FIRST -- "No" --> KAB["Kabsch(P_B → Q_A):<br/>superpose C-,O-,N(,H) onto C,O,N+(,H+)"]
    KAB --> EMIT["Emit B's atoms except C-, O-, N+, H+"]
    TRIM --> NEXT["Advance ref to residue B, i += 1"]
    EMIT --> NEXT
```

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L726-L756)

## Conformational Randomization and Clash Screening

An all-primary-template build produces a nearly extended chain — a known artefact of sequential fragment placement. To break this up, when `random_conf=True` the builder draws from the alternate conformation at **every fourth residue** (positions 4, 8, 12, … in 1-based numbering), choosing between `X` and `X0` with `random.choice`. The resulting chain has conformational variation that gives downstream dynamics a less biased starting point.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L726-L731), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L687-L693)

The optional clash screen (`detect_clashes`) is deliberately cheap: it compares **Cα atoms only**, builds the full pairwise distance matrix in vectorized NumPy, masks the diagonal and immediately sequential neighbors (`i, i+1`), and reports any remaining pair closer than the threshold (default **4.5 Å** at the function signature — note the docstring on that line still says 3.8 Å; the signature value is what executes). Note that pairs two apart in sequence *are* checked, which is exactly where fragment stitching tends to produce kinks.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L655-L675)

When clashes are found and `check_clash=True`, the builder does not repair the structure locally — it **rebuilds from scratch** with a fresh random draw, up to `max_retries` (default 10) attempts. If clashes persist after the final attempt, the structure is written anyway with a printed warning, so the function always produces output.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L764-L773), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L698-L700)

> [!TIP]
> `check_clash` is a silent no-op unless `random_conf` is also enabled: the guard `if not random_conf or not check_clash: break` exits the retry loop before any clash evaluation. Since `random_conf` defaults to `True` this is usually invisible, but a call with `random_conf=False, check_clash=True` (e.g., intending a screened linear chain) will never actually screen.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L694-L697), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L765-L766)

After placement, the entire chain is translated rigidly so the **first Cα sits at (5000, 5000, 5000) Å** — deep inside a typical periodic simulation box, which keeps the structure away from box edges and origin artifacts for downstream OpenMM setup.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L29-L31), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L758-L762)

## Invoking the Builder

There are two supported entry points. From Python, import the module (not the function) and call `build_peptide`; from the shell, use the `pepbuilder` console script registered in the package metadata:

```python
# Python API — canonical form from the README and quickstart
from HyresBuilder import PeptideBuilder
PeptideBuilder.build_peptide("myprotein", "ACDEFGHIKLM")
```

```bash
# CLI — writes myprotein.pdb in the current directory
pepbuilder myprotein ACDEFGHIKLM
```

Sources: [README.md](README.md#L42-L47), [docs/source/quickstart.rst](docs/source/quickstart.rst#L39-L55), [pyproject.toml](pyproject.toml#L43-L49)

Note that importing the package requires `psfgen` to be installed — the package `__init__` raises a descriptive `ImportError` when it is missing, even though `PeptideBuilder` itself only needs NumPy. Plan your environment accordingly (see [Installation & Dependencies](3-installation-and-dependencies)).

Sources: [HyresBuilder/\_\_init\_\_.py](HyresBuilder/__init__.py#L25-L32)

### API and CLI parameters

| Parameter | Type / Flag | Default | Effect |
|---|---|---|---|
| `name` | positional | — | Output stem; writes `<name>.pdb` |
| `sequence` | positional | — | Single-letter codes; unknown characters raise `ValueError` |
| `random_conf` | (API only) | `True` | Sample alternate conformation every 4th residue |
| `check_clash` | `--check-clash` | `False` | Retry builds until the Cα clash screen passes |
| `max_retries` | (API only) | `10` | Maximum rebuild attempts before warning and writing anyway |
| — | `--linear` | off | CLI shorthand for `random_conf=False` (fully extended chain) |

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L677-L718), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L783-L800)

Two behavioral asymmetries between the entry points are worth knowing: the CLI **upper-cases** the sequence before building, so it is case-insensitive, while the Python API does no case normalization; and the retry-limit and `random_conf` controls are API-only, with the CLI exposing only the two boolean flags.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L790-L800)

### Output anatomy

`write_pdb` emits standard PDB `ATOM` records in a single chain `A`, numbered from residue 1 and atom serial 1, with occupancy 1.00 and B-factor 0.00, headed by `REMARK` lines identifying the file as a HyRes protein chain and citing the JACS 2024 reference. There is no `TER` record — one chain, one `END`.

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L641-L653)

For a worked end-to-end script, `examples/build_peptide.py` is a three-line demonstration of a build, and `examples/seq` contains a 22-residue string covering all 20 standard amino acids — convenient as a smoke-test sequence for verifying your installation.

Sources: [examples/build_peptide.py](examples/build_peptide.py#L1-L3), [examples/seq](examples/seq#L1)

## Practical Notes and Troubleshooting

| Symptom | Cause | Remedy |
|---|---|---|
| `ValueError: Amino acid 'X' not found in structure database` | Non-standard or lowercase code via the Python API | Pass only the 20 standard codes, upper-cased |
| Structure looks like a straight ribbon | `random_conf=False` (or `--linear`) was used | Rebuild with defaults to sample every-4th-residue alternates |
| Repeated "CA clashes detected" attempts, then a warning | Retry budget exhausted; some sequences statistically clash often | Raise `max_retries`, or accept the structure — soft-core relaxation will resolve it downstream (see [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation)) |
| `ImportError` about psfgen at import time | Package-level dependency check | `conda install -c conda-forge psfgen` |
| Missing amide H on proline residues in output | By design — proline has no backbone H donor | Not an error; the force field expects this |

Sources: [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L733-L734), [PeptideBuilder.py](HyresBuilder/PeptideBuilder.py#L764-L773), [HyresBuilder/\_\_init\_\_.py](HyresBuilder/__init__.py#L25-L32)

## Where This Fits in the Workflow

The builder is step 1A of the standard HyRes pipeline: sequence → CG PDB (`PeptideBuilder`) → PSF (`genpsf`) → OpenMM simulation. The PDB it emits is consumed directly by PSF generation, which resolves segment IDs and terminal states from the same atom-naming conventions documented above.

```mermaid
flowchart LR
    SEQ["Single-letter sequence"] --> PB["PeptideBuilder<br/>(numpy + random only)"]
    PB --> PDB["name.pdb<br/>CG ATOM records, chain A"]
    PDB --> GP["genpsf<br/>(psfgen)"]
    GP --> PSF["PSF topology"]
    PDB --> OM["OpenMM production MD"]
    PSF --> OM
```

Sources: [docs/source/quickstart.rst](docs/source/quickstart.rst#L116-L146), [README.md](README.md#L97-L125)

**Suggested reading progression**: for the physical meaning of the atoms and beads emitted here, continue to [HyRes Protein Model](7-hyres-protein-model); for the sibling builder with the same design pattern applied to nucleic acids, see [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder); for how the output PDB becomes a simulatable system, follow [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids) and then [System Setup Pipeline](19-system-setup-pipeline). If you need terminus charge states or point mutations on the built chain, those post-build adjustments are covered in [Mutations & Terminus States](13-mutations-and-terminus-states).