

This page gets you from zero to your first coarse-grained molecular dynamics workflow with `pygamd_v_me_50_meal` — a Python toolkit that wraps the GPU-accelerated PYGAMD engine for biomolecular condensate simulations. The software has two halves: **file generation before simulation** (PDB → coarse-grained XML → run script) and **file processing after simulation** (coordinate extraction → scientific analysis). Both are driven by a single bilingual command-line interface, so your entire journey is a handful of terminal commands.

Sources: [README_en.md](README_en.md#L1-L5), [pyproject.toml](pyproject.toml#L8)

## Prerequisites and Installation

You need **Python 3.11 or newer** and a `pip` installation. The package pulls in its scientific stack automatically — the core dependencies are NumPy, pandas, matplotlib, PyTorch, SciPy, scikit-learn, MDAnalysis, Biopython, the PYGAMD engine itself, and Semantic Kernel (for the optional LLM agent).

| Installation method | Command | Best for |
|---|---|---|
| Direct from Gitee | `pip install git+https://gitee.com/lyxlyxlyxxx/pygamd_v_me_50_meal.git` | Fastest setup |
| Editable install | `git clone https://gitee.com/lyxlyxlyxxx/pygamd_v_me_50_meal.git` then `cd pygamd_v_me_50_meal && pip install -e .` | Developers who want to read or modify source |

After installation, verify the version is **0.8.6** (consistent across the package metadata and the module itself).

Sources: [pyproject.toml](pyproject.toml#L13-L18), [pyproject.toml](pyproject.toml#L7), [README_en.md](README_en.md#L8-L20), [__init__.py](pygamd_v_me_50_meal/__init__.py#L6)

## Verify Your Installation: First Run

The package registers four console commands during installation. Since version v0.6.0, the active commands are `vssk50` (Chinese output) and `vssk50_en` (English output); the older `v50` and `v50_en` names still exist but only print a deprecation notice pointing you to the new names. For an English session, run:

```bash
vssk50_en -v        # print version and exit
```

On every invocation, the tool first performs a **version check**: it queries the Gitee repository's tags (with a 2-second timeout) and, if a newer release exists, prints an upgrade suggestion before continuing. This is silent when you are up to date, and you can disable it entirely by setting the `PYGAMD_NO_UPDATE_CHECK` environment variable, or inspect it with `PYGAMD_UPDATE_DEBUG=1`.

> [!TIP]
> Older tutorials and notebooks may reference `v50_en` — since v0.6.0 that command no longer runs the toolkit; it only tells you to switch to `vssk50_en`. Always use `vssk50_en` (English) or `vssk50` (Chinese).

Sources: [pyproject.toml](pyproject.toml#L38-L43), [__main__.py](pygamd_v_me_50_meal/__main__.py#L37-L41), [__main__.py](pygamd_v_me_50_meal/__main__.py#L61-L70), [version_check.py](pygamd_v_me_50_meal/version_check.py#L75-L89), [version_check.py](pygamd_v_me_50_meal/version_check.py#L11-L13)

## The End-to-End Workflow at a Glance

Before typing any command, internalize the pipeline. The diagram below shows the full round trip every user takes: a structural PDB file is coarse-grained into a PYGAMD-compatible XML, PYGAMD (running on GPU) integrates the dynamics and dumps trajectory XML snapshots, and the toolkit then converts those snapshots into analyzable coordinates. The naming gate in the middle is enforced by the software, not optional — analysis modules parse molecule counts and lengths out of the directory name itself.

```mermaid
flowchart LR
    A["PDB structure file"] -->|"vssk50_en -pdb2xml (interactive)"| B["Coarse-grained XML<br/>(HPS / Mpipi / 3SPN models)"]
    B -->|"-gen_run_file t"| C["Generated PYGAMD<br/>simulation script"]
    C -->|"run on Linux with PYGAMD + GPU"| D["Trajectory snapshots<br/>(particles.*.xml)"]
    D -->|"rename folder: e.g. 40A-256+20B-512"| E["System directory<br/>(naming convention)"]
    E -->|"vssk50_en -p DIR -xyz"| F["Extracted coordinates<br/>(optional PBC unwrap)"]
    F -->|"-cm / -rg / -rmsd / -rmsf /<br/>-mass_density / -msd / -nc"| G["Plots & CSV results"]
```

The package layout mirrors this pipeline: `simulate_creation/` builds systems, `simulation_runner/` and the bundled example scripts drive PYGAMD, and `pygamd_analysis/` holds one calculator module per analysis type.

```
pygamd_v_me_50_meal/
├── __main__.py                  # CLI: argparse + dispatch for every command
├── simulate_creation/           # BEFORE simulation
│   └── xml_generator.py         #   PDB → coarse-grained XML builder
├── simulation_runner/           # DURING simulation
│   └── single_protein.py        #   Programmatic PYGAMD runner
├── pygamd_analysis/             # AFTER simulation
│   ├── coordinates_processor.py #   -xyz  coordinate extraction
│   ├── contact_map_calculator.py#   -cm   contact maps
│   ├── rg_calculator.py         #   -rg   radius of gyration
│   ├── rmsd_calculator.py       #   -rmsd RMSD (needs -ref)
│   ├── rmsf_calculator.py       #   -rmsf RMSF (needs -ref)
│   ├── mass_density_...py       #   -mass_density density profile
│   └── sequence_analysis/       #   -seq_analysis NCPR/aromaticity/hydrophobicity
├── gromacs/                     # Optional all-atom bridge (-gromacs_pdb)
└── agent/                       # Optional LLM agent mode (-agent)
```

Sources: [README_en.md](README_en.md#L5), [__main__.py](pygamd_v_me_50_meal/__main__.py#L203-L324), [simulation_runner/single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L1-L7), [README_en.md](README_en.md#L23-L26)

## Step 1 — Build a Coarse-Grained System from a PDB

Start from any protein (or DNA/RNA) structure file. The `‑pdb2xml` flag launches the builder, which converts one amino acid into one coarse-grained particle (HPS or Mpipi protein models; 3SPN or Mittal-2-bead for nucleic acids):

```bash
vssk50_en -pdb2xml /home/protein/1kx5.pdb
# equivalent short form:
vssk50_en -p /home/protein -pdb2xml 1kx5.pdb
```

This produces `1kx5.xml`. The generator then walks you through **interactive prompts** in the terminal: whether to attach an elastic network model (ENM), which DNA/RNA model to use, whether to generate the PYGAMD run script, the cubic box size (default 100 nm), rigid-body domains, and whether domains get separate particle types. You can pre-answer these prompts on the command line instead:

| Flag | Purpose | Default |
|---|---|---|
| `-box_size` | Cubic box edge length in nm | `100.0` |
| `-add_enm_bond "159-522"` | Predefine elastic-network domains (1-based residue ranges, comma-separated) | `None` |
| `-add_rigid_body "159-522"` | Predefine rigid-body domains (same format) | `None` |
| `-add_domain` | Assign domain residues their own particle type (e.g., glycine A → AD) | off |
| `-dna_model 1` | DNA model choice: `1` = 3SPN, `2` = 2-Bead Mittal | `unset` |
| `-gen_run_file t` | Also write a ready-to-run PYGAMD simulation script | off |

A complete first build with a run script:

```bash
vssk50_en -pdb2xml /home/protein/1kx5.pdb -box_size 150 -add_enm_bond "1-50,51-100" -gen_run_file t
```

The full model zoo and generator internals are covered in [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) and [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models).

Sources: [README_en.md](README_en.md#L28-L45), [__main__.py](pygamd_v_me_50_meal/__main__.py#L94-L113), [__main__.py](pygamd_v_me_50_meal/__main__.py#L318-L324), [README_en.md](README_en.md#L61-L89), [README_en.md](README_en.md#L254-L265)

## Step 2 — Run the PYGAMD Simulation

If you passed `-gen_run_file t`, a PYGAMD dynamics script is generated next to your XML — open it, confirm the parameters, and launch it on a **Linux machine with PYGAMD and a CUDA GPU installed** (the bundled programmatic runner raises exactly this requirement if the engine cannot be imported). For a quick single-protein test you can also use the built-in runner class, which sets up harmonic bonds, the AHDH short-range + Debye–Hückel electrostatic force, a Langevin thermostat at your chosen temperature, and trajectory dumping automatically:

```python
from pygamd_v_me_50_meal.simulation_runner.single_protein import SingleProteinSimulation

sim = SingleProteinSimulation("1kx5", protein_pdb_file="1kx5.pdb", _gpu_id=0)
sim.run_simulation(dt=0.02, temperature=310, r_cut=4.0)
```

The library also ships a commented example script, `Protein_RNA_run.py`, showing the raw PYGAMD API (WFDH force, salt-concentration-dependent screening, harmonic bonds at 8033.28 kJ) if you want to hand-tune the physics. Simulation setup details — integration schemes, rigid bodies, GPU selection — belong to [PYGAMD Simulation Runner](9-pygamd-simulation-runner).

Sources: [simulation_runner/single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L3-L7), [simulation_runner/single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L14-L35), [simulation_runner/single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L36-L99), [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L1-L50)

## Step 3 — Prepare Results for Analysis

After PYGAMD finishes, your trajectory folder must be **renamed to the system-naming convention**: each molecule class is encoded as `count + MoleculeName + "-" + length`, joined by `+`, in the same order as the XML file. A box with 40 chains of molecule A (256 residues), 20 of B (512), and 30 of C (729) must be named `40A-256+20B-512+30C-729`. Place the dumped XML snapshots in that folder (or its `xml` subfolder), then extract coordinates — this step is the prerequisite for every analysis:

```bash
vssk50_en -p 40A-256+20B-512+30C-729 -xyz
```

Two optional cleanups are available at extraction time: `-remove_enm` strips elastic bonds from the output, and `-remove_condensate_pbc` unwraps periodic boundaries and centers the largest condensate in the box.

> [!TIP]
> The folder name is not cosmetic — the analysis modules parse molecule counts and chain lengths directly from it. A name like `results_final` will fail coordinate extraction; always follow the `countName-length+...` pattern exactly.

Sources: [README_en.md](README_en.md#L94-L114), [__main__.py](pygamd_v_me_50_meal/__main__.py#L115-L121), [__main__.py](pygamd_v_me_50_meal/__main__.py#L326-L336)

## Step 4 — Run Your First Analysis

With coordinates extracted, every analysis is a single flag against the same `-p` directory. The three most common beginner analyses are the contact map (which molecule pairs touch), Rg (compactness over time), and RMSD/RMSF (deviation and fluctuation versus a reference XML):

```bash
vssk50_en -p 40A-256+20B-512+30C-729 -cm -r_cut 4.0     # contact map + auto plot
vssk50_en -p 40A-256+20B-512+30C-729 -rg                # radius of gyration
vssk50_en -p 40A-256+20B-512+30C-729 -rmsd -ref ref.xml # needs reference structure
```

| Flag | Analysis | Key parameter (default) |
|---|---|---|
| `-cm` | Inter-molecular contact map with auto-plotting | `-r_cut` cutoff radius, 4.0 Å |
| `-em` | Energy matrix with auto-plotting | `-r_cut` |
| `-rg` | Radius of gyration | `-rg_mass`, mass-weighted: `True` |
| `-rmsd` / `-rmsf` | Structural deviation / fluctuation | `-ref` reference XML path |
| `-mass_density` | Density profile (run `-remove_condensate_pbc` first) | `-amino_acid` per-residue-type breakdown |
| `-msd` / `-eed` | Mean-squared displacement / end-to-end distance | — |
| `-nc` | Network clustering of condensate graph | `-nc_node`, `-nc_edge` molecule types; `-nc_threshold` 10.0 Å |
| `-bond` / `-angle` / `-dihedral` | Geometric statistics | — |

When invoked, several analyses interactively ask which molecule in the system to process. For geometry without new computation, `-draw` plots existing results, and `-get_seq` extracts the amino-acid sequence from any XML or PDB.

Sources: [README_en.md](README_en.md#L117-L152), [README_en.md](README_en.md#L156-L168), [__main__.py](pygamd_v_me_50_meal/__main__.py#L123-L180), [__main__.py](pygamd_v_me_50_meal/__main__.py#L338-L399)

## Analysis Without a Simulation: Sequence Tools

You can explore the toolkit immediately with zero trajectory data. Sequence analysis takes a raw string or a text file, asks you to pick a metric interactively (`1` = NCPR net-charge profile, `2` = aromaticity, `3` = hydrophobicity), and writes a colored PNG plot:

```bash
vssk50_en -seq_analysis -seq "MKVDELVQGLLKQISAEELKKARNEIARQHLEKTHQDLKKDILTYLTDRQIKQLEDAFQKLLAEKTEENKLAQAVENSLGQLEEKLKEA"
vssk50_en -seq_analysis -seq pro_sequence.txt -seq_window 20
```

The sliding window defaults to 15 residues, and `-seq_output` controls the image path. Metrics are computed against per-residue constants (σ sizes, hydrophobicity λ, charges) defined in the constants module. This is also the fastest way to confirm your installation works end-to-end before committing GPU time. For the full scientific background see [Sequence Analysis: NCPR, Aromaticity, Hydrophobicity](14-sequence-analysis-ncpr-aromaticity-hydrophobicity).

Sources: [README_en.md](README_en.md#L184-L218), [__main__.py](pygamd_v_me_50_meal/__main__.py#L215-L276), [Functions.py](pygamd_v_me_50_meal/Functions.py#L9-L100)

## Optional Modes Beyond the Classic Workflow

Two specialist branches route away from the main analysis path entirely and never require `-p`: the **LLM agent** (`-agent` starts an interactive Semantic-Kernel-driven assistant that can orchestrate the toolkit for you — see [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel)) and the **GROMACS all-atom bridge** (`-gromacs_pdb` builds a simulation box from an all-atom PDB and launches GROMACS on a chosen GPU; defaults are 300 K and 50,000,000 steps ≈ 100 ns — see [GROMACS All-Atom Simulation Bridge](17-gromacs-all-atom-simulation-bridge)):

```bash
vssk50_en -agent
vssk50_en -gromacs_pdb /path/to/protein.pdb -gromacs_t 310 -gromacs_gpu 0
```

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L81), [__main__.py](pygamd_v_me_50_meal/__main__.py#L205-L211), [__main__.py](pygamd_v_me_50_meal/__main__.py#L182-L196), [__main__.py](pygamd_v_me_50_meal/__main__.py#L279-L299)

## Troubleshooting for First-Time Users

The four failure modes below account for nearly all beginner errors; each maps to a checkpoint in the workflow above.

| Symptom | Likely cause | Fix |
|---|---|---|
| PDB → XML conversion fails | Malformed PDB, missing atoms, or multi-chain file without `TER` separators | Validate the PDB; ensure `TER` records separate chains |
| Elastic network setting error | Domain ranges wrong (0-based) or non-continuous residue numbering in PDB | Use 1-based residue numbers; check numbering continuity |
| Sequence analysis fails | Non-standard amino-acid codes, or non-UTF-8 sequence file | Use standard single-letter codes; save files as UTF-8; keep window size 10–30 |
| Coordinate extraction fails | Directory not named per convention, or XML snapshots in the wrong place | Rename folder like `40A-256+20B-512`; place snapshots in the folder or its `xml` subfolder; increase memory for large systems |

Sources: [README_en.md](README_en.md#L220-L241)

## Where to Go Next

You have now executed the complete minimal loop: **install → build → simulate → extract → analyze**. The natural next steps in this documentation:

- [CLI Command Reference](3-cli-command-reference) — every flag, default, and combination in one table
- [First Simulation Walkthrough](4-first-simulation-walkthrough) — a guided, end-to-end run on a real system
- [Architecture Overview](5-architecture-overview) — how the CLI, builders, runners, and calculators interconnect
- When ready for real work: [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) and [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics)
