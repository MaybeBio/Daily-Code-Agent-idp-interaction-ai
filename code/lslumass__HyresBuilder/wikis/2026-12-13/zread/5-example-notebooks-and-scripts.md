

This page is a guided tour of the runnable learning material that ships with HyresBuilder. Rather than describing the library's internals, it maps out **where to look, what each artifact demonstrates, and how the pieces connect into a complete workflow** — from building a coarse-grained (CG) peptide from sequence to running production molecular dynamics (MD) and analyzing the trajectory. The material is organized into two tiers: a curated `examples/` folder of minimal, copy-paste building blocks plus sample data, and a `scripts/` toolbox of operational command-line utilities, with an interactive Google Colab notebook (`HyRes_Quickstart.ipynb`) tying everything together for first-time users.

Sources: [README.md](/README.md#L1-L10), [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L4-L46)

## Where the Learning Material Lives

HyresBuilder separates its teaching material from its operational tooling. The **examples** tier shows you the shortest possible way to call each library entry point, while the **scripts** tier contains production-grade runners and utilities you will eventually copy into your own project directories. This separation matters for beginners: `examples/` files are meant to be *read first, then imitated*, whereas `scripts/` files are meant to be *executed as-is with different flags*.

```
HyresBuilder/
├── HyRes_Quickstart.ipynb      ← zero-install Colab quickstart (repo root)
├── examples/                   ← minimal API demos + sample data
│   ├── build_peptide.py · build_RNA.py · create_psf.py   (three-liners)
│   ├── batch_example.py · test_RNA.py
│   ├── add_positional_restraints.py · hyresbuilder.ipynb
│   ├── idps.seq · tdp-43-lcd.seq · seq     (sequence inputs)
│   ├── packmol.inp · test.psf · metabolite_pdb/
│   └── benchmark_system/       (monomer, LLPS1, LLPS2 + benchmark.png)
└── scripts/                    ← operational CLI toolbox
    ├── build.py · quick_pack.py · psfgen_latest.py · psfgen_phosphorylation.py
    ├── run_demo.py · run_latest.py · run_resume.py
    ├── run_iConRNA.py · run_latest_Mg.py · run_latest_Metabolite.py · run_latest_rG4s.py
    ├── AmyloidFibrilBuilder.py · build_missing_residues_assembly.py
    └── backmap_traj.py · clustering_mda_v3.py · clustering_centering_density_v2.py
```

| Tier | Location | Design intent | How you use it |
|---|---|---|---|
| Interactive notebook | `/HyRes_Quickstart.ipynb` | End-to-end guided demo on a free Colab GPU | Click "Open in Colab", Run all |
| Minimal examples | `examples/*.py` | One library call per file, plus real input data | Read, copy the call into your script |
| Manual-assembly notebook | `examples/hyresbuilder.ipynb` | Building the OpenMM system by hand from CHARMM parameter files | Study when you need custom force setups |
| Operational scripts | `scripts/*.py` | Argument-parsing CLI runners and utilities | Execute from the command line |

Sources: [README.md](/README.md#L14-L22), [examples/setup.py](/examples/setup.py#L1-L81), [scripts/run_demo.py](/scripts/run_demo.py#L1-L14)

## The Flagship Notebook: HyRes_Quickstart.ipynb

The notebook at the repository root is the fastest path to a working simulation — it is designed for **Google Colab with a GPU runtime** and requires no local installation. You edit a single "Variables" cell (system name, amino-acid sequence, terminal charge status, temperature, salt concentration, output prefix), click *Run all*, and the notebook walks through six stages: verifying the GPU with `nvidia-smi`, constructing a clean conda-forge environment (Python 3.9 + `psfgen` + OpenMM with CUDA + HyresBuilder from GitHub), building the CG structure with `PeptideBuilder.build_peptide`, generating the topology with `GenPsf.genpsf`, running a short non-periodic MD via the repository's own `scripts/run_demo.py`, and finally rendering the last trajectory frame with MDAnalysis + py3Dmol before zipping all results for download.

```mermaid
flowchart TD
    A["Stage 0<br/>Verify GPU runtime"] --> B["Stage 1<br/>Install env: Miniforge + psfgen + OpenMM[cuda12] + HyresBuilder"]
    B --> C["Stage 2<br/>Set variables: NAME, SEQUENCE, TERMINAL, TEMP, SALT, OUT"]
    C --> D["Stage 3<br/>PeptideBuilder.build_peptide → NAME.pdb"]
    D --> E["Stage 3b<br/>GenPsf.genpsf → NAME.psf"]
    E --> F["Stage 4<br/>Run scripts/run_demo.py<br/>non-periodic, 298 K, 150 mM NaCl"]
    F --> G["Stage 5<br/>Visualize last frame with py3Dmol"]
    G --> H["Stage 6<br/>Zip and download run/ directory"]
```

| Variable | Example value | Meaning |
|---|---|---|
| `NAME` | `"demo"` | Output PDB/PSF file stem |
| `SEQUENCE` | 76-residue IDP string | Amino-acid sequence, single-letter codes |
| `TERMINAL` | `"charged"` | Terminus charge state passed to `genpsf` |
| `TEMP` | `298` | Temperature in Kelvin |
| `SALT` | `150` | NaCl concentration in mM |
| `OUT` | `"demo_run"` | Prefix for xtc/pdb/log/chk outputs |

> [!TIP]
> The notebook deliberately clones the repository a second time even though HyresBuilder is already pip-installed, because `scripts/run_demo.py` is **not shipped inside the pip package** — only the `HyresBuilder` library is. If your own pipeline can't find the runner scripts, clone the repo alongside your working directory exactly as the notebook does.

Sources: [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L47-L84), [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L86-L176), [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L216-L285), [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L291-L378), [README.md](/README.md#L14-L14)

## `examples/` — Minimal, Copy-Paste Building Blocks

The Python files in `examples/` follow a strict minimalism: each one demonstrates a single library call that mirrors the official README and documentation snippets. `build_peptide.py` and `build_RNA.py` are the two-line starting points for constructing a HyRes peptide or an iConRNA strand from sequence, and `create_psf.py` shows the follow-up topology step with an explicit terminal charge state. Together they form the "prepare PDB, then prepare PSF" pattern documented in the Quick Start.

| File | What it demonstrates | Core call | Output |
|---|---|---|---|
| `build_peptide.py` | Peptide from sequence | `HyresBuilder.build_peptide("test", "AVILMFYW")` | `test.pdb` |
| `build_RNA.py` | iConRNA coil from sequence | `RNABuilder.build("name", "sequence")` | `name.pdb` |
| `create_psf.py` | PSF from a CG PDB | `GenPsf.genpsf("input_pdb", "output_psf", terminal="neutral")` | PSF file |
| `test_RNA.py` | RNA build + PSF in one script | `RNAbuilder.build(...)` → `GenPsf.genpsf()` | `test.pdb` / PSF |
| `batch_example.py` | Bulk building + the low-level geometry API | `Geometry.geometry` + `HyresBuilder.initialize_res` / `add_residue` | one `name.pdb` per input line |
| `add_positional_restraints.py` | Fragment: restraint force on structured regions | `CustomExternalForce` on DSSP-detected E/H CA atoms | snippet (not standalone) |
| `hyresbuilder.ipynb` | Manual OpenMM system assembly from CHARMM files | `CharmmParameterSet('top_hyres_GPU.inp', 'top_atp.inp', ...)` | NPT trajectory at 380 K |

Two files deserve extra attention. **`batch_example.py`** is the bridge from beginner to advanced usage: instead of the one-shot `build_peptide` call, it reads a sequence file line-by-line and drives the low-level builder loop (`Geometry.geometry` → `initialize_res` → `add_residue`) while writing each structure through Biopython's `PDBIO` — the same pattern the operational `scripts/build.py` generalizes. **`add_positional_restraints.py`** is intentionally *not* a complete program: it is a fragment showing how to select structured residues via DSSP and attach a harmonic `CustomExternalForce` (spring constant 400 kJ/mol/nm²) to their CA atoms, to be inserted into your own runner after `utils.setup(params)` followed by `sim.context.reinitialize(preserveState=True)`.

> [!TIP]
> Mind the argument order when copying from older examples: `build_RNA.py` calls `RNABuilder.build("name", "sequence")` (name first), while the legacy `test_RNA.py` passes the sequence first. When in doubt, follow the README/docs convention — name first, sequence second — and prefer `PeptideBuilder`/`RNABuilder` over the older `RNAbuilder` alias shown in `test_RNA.py`.

Sources: [build_peptide.py](/examples/build_peptide.py#L1-L3), [build_RNA.py](/examples/build_RNA.py#L1-L3), [create_psf.py](/examples/create_psf.py#L1-L4), [test_RNA.py](/examples/test_RNA.py#L1-L8), [batch_example.py](/examples/batch_example.py#L1-L31), [add_positional_restraints.py](/examples/add_positional_restraints.py#L1-L26), [hyresbuilder.ipynb](/examples/hyresbuilder.ipynb#L1-L60)

### Sample Data Assets

Beyond code, `examples/` ships the real inputs that make the demos runnable immediately. The sequence files are ready-to-use feeds for `batch_example.py` and `scripts/build.py`, `packmol.inp` is the reference recipe for condensate packing, and `benchmark_system/` contains the pre-built PSF systems (an 800-bead monomer plus two LLPS condensates) referenced by the performance table in the README.

| Asset | Contents | Typical use |
|---|---|---|
| `idps.seq` | 24 IDP sequences (`asyn`, `actr`, `fus`, `laf1`, `tdp43`, `ddx4`, histatin, p53, …) as `name + sequence` lines | Feed for `batch_example.py` |
| `tdp-43-lcd.seq` | Single TDP-43 low-complexity-domain sequence | One-off build test |
| `seq` | One 20-residue test sequence covering all amino-acid types (`GAVILMFYWSTNQCGPRHKDEG`) | Smoke test of the builder |
| `packmol.inp` | Packs 100 copies of `monomer.pdb` into a 100×100×100 Å cube using `changechains` | LLPS condensate packing |
| `metabolite_pdb/` | Metabolite PDB structures | Input for the Metabolome module |
| `test.psf`, `benchmark_system/*/conf.psf` | Ready-made topology files | Reference/validation systems |
| `benchmark_system/benchmark.png` | Performance benchmark plot | GPU speed expectations |

![Benchmark performance across HyRes systems](https://github.com/lslumass/HyresBuilder/blob/main/examples/benchmark_system/benchmark.png?raw=true)

Note also that `examples/setup.py`/`setup.cfg` mirror the package packaging and enumerate the four console entry points — `convert2cg`, `hyresbuilder`, `rnabuilder`, and `genpsf` — that become available on your PATH after `pip install .`; treat them as reference material for the CLI surface rather than as runnable demos.

Sources: [idps.seq](/examples/idps.seq#L1-L24), [tdp-43-lcd.seq](/examples/tdp-43-lcd.seq#L1-L2), [seq](/examples/seq#L1-L2), [packmol.inp](/examples/packmol.inp#L1-L11), [README.md](/README.md#L90-L93), [README.md](/README.md#L139-L166), [setup.py](/examples/setup.py#L75-L81)

## `scripts/` — The Operational Toolbox

The `scripts/` directory is where examples mature into tools. Every simulation runner here shares the same skeleton — argparse CLI, `utils.setup(params)` (or its RNA-specific variant), minimization → equilibration → production, then a battery of OpenMM reporters — so once you learn one runner, you can operate them all. The differences between runners are the physics they enable (dielectric constant, special interactions) and the housekeeping they automate (trajectory format, checkpoint resume).

| Category | Script | Purpose |
|---|---|---|
| Build & prepare | `build.py` | Sequence file → CG PDB via the low-level `Geometry`/`add_residue` loop |
| Build & prepare | `quick_pack.py` | Packmol wrapper: centers one PDB in a box (nm input → Å) and injects the `CRYST1` PBC line |
| Build & prepare | `psfgen_latest.py` | Multi-chain complex PSF; auto-renames `P*`/`R*` segids for protein–protein or protein–RNA mixtures |
| Build & prepare | `psfgen_phosphorylation.py` | Produces phosphorylated PDB/PSF (`SEP`/`THP` residues) with chosen phospho-sites |
| Build & prepare | `AmyloidFibrilBuilder.py` | Elongates amyloid fibrils from a PDB template; missing-residue detection and loop modeling via MODELLER |
| Build & prepare | `build_missing_residues_assembly.py` | Rebuilds missing residues in assembly inputs |
| Simulation runners | `run_demo.py` / `run_latest.py` / `run_resume.py` | The standard HyRes MD runners (see comparison below) |
| Simulation runners | `run_iConRNA.py` | iConRNA simulation via `utils.iConRNA_setup` |
| Simulation runners | `run_latest_Mg.py` / `run_latest_Metabolite.py` / `run_latest_rG4s.py` | Template variants for Mg²⁺, metabolite-containing, and G-quadruplex systems |
| Analysis & post-processing | `backmap_traj.py` | Splits a CG trajectory into chunks, backmaps each to all-atom with `convert_cg2all` (parallel `srun` GPU jobs), and recombines |
| Analysis & post-processing | `clustering_mda_v3.py` | Aggregation-number statistics via segment-based hierarchical clustering |
| Analysis & post-processing | `clustering_centering_density_v2.py` | Density profiling of condensates |

Ignore `run_latest.py.bak` — it is a leftover backup of the main runner, not a distinct tool.

### Choosing a Simulation Runner

| Script | Setup function | Dielectric | Production timestep | Default trajectory | Distinctive feature |
|---|---|---|---|---|---|
| `run_demo.py` | `utils.setup(params)` | 60.0 | 0.008 ps (12.5M steps) | **XTC** | Short demo; XTC is directly notebook/MDAnalysis-friendly |
| `run_latest.py` | `utils.setup(params)` | 60.0 | 0.008 ps (1.25B steps) | **DCD** | Long production; XTC reporter commented out |
| `run_resume.py` | `utils.setup(params)` | 60.0 | 0.008 ps | XTC with `append=True` | `-r/--chk` loads a checkpoint and appends to existing traj/log |
| `run_iConRNA.py` | `utils.iConRNA_setup(params)` | 20.0 | 0.008 ps | DCD | RNA–P interaction type selectable (`rA`, `rU`, `CAG`, custom tuple) |
| `run_latest_rG4s.py` | `utils.setup` + `Rigid` | — | **0.004 ps** | — | `-g` tunes the G–G pair interaction strength (default 3.0 kcal/mol) |

> [!TIP]
> The runners differ in their **default trajectory format**: `run_demo.py` and `run_resume.py` write XTC, while `run_latest.py` and `run_iConRNA.py` write DCD (each has the alternative reporter line commented out). Point your analysis tools at the format your chosen runner actually produces, and remember that resume mode continues the existing trajectory rather than overwriting it.

All runners accept the same core flag set, documented in the README:

| Flag | Default | Meaning |
|---|---|---|
| `-c/--pdb` | `conf.pdb` | Input CG PDB |
| `-p/--psf` | `conf.psf` | Input PSF topology |
| `-o/--out` | `system` | Prefix for xtc/dcd/pdb/log/chk/xml outputs |
| `-t/--temp` | `303` K | Temperature |
| `-b/--box` | none | Box dimensions in nm (1 or 3 values; enables periodic ensemble) |
| `-s/--salt` | `150` mM | NaCl concentration |
| `-e/--ens` | `NVT` | `NPT`, `NVT`, or `non` (non-periodic) |
| `-m/--Mg` | `0.0` mM | Mg²⁺ concentration |

Sources: [run_demo.py](/scripts/run_demo.py#L26-L84), [run_latest.py](/scripts/run_latest.py#L39-L85), [run_resume.py](/scripts/run_resume.py#L30-L48), [run_iConRNA.py](/scripts/run_iConRNA.py#L45-L61), [run_latest_rG4s.py](/scripts/run_latest_rG4s.py#L13-L40), [README.md](/README.md#L108-L128), [quick_pack.py](/scripts/quick_pack.py#L1-L89), [backmap_traj.py](/scripts/backmap_traj.py#L1-L141), [clustering_mda_v3.py](/scripts/clustering_mda_v3.py#L1-L40), [psfgen_latest.py](/scripts/psfgen_latest.py#L9-L23), [psfgen_phosphorylation.py](/scripts/psfgen_phosphorylation.py#L27-L33), [AmyloidFibrilBuilder.py](/scripts/AmyloidFibrilBuilder.py#L1-L50)

## The Canonical End-to-End Workflow

The real value of this page's material is how the two tiers compose into one pipeline. A typical HyRes project flows left to right: the examples teach each individual stage, and the scripts industrialize it. This is the mental map to keep when you open any file in either directory.

```mermaid
flowchart LR
    S["Sequence file<br/>seq / idps.seq"] --> B["Build CG PDB<br/>build_peptide.py · build.py · batch_example.py"]
    AA["All-atom PDB"] --> C["Convert to CG<br/>convert2cg (CLI)"]
    B --> G["Generate PSF<br/>create_psf.py · GenPsf.genpsf"]
    C --> G
    G --> PK["Pack many chains<br/>packmol.inp · quick_pack.py"]
    PK --> R["Run MD<br/>run_demo.py · run_latest.py · run_iConRNA.py"]
    R --> AN["Analyze<br/>clustering_mda_v3.py"]
    R --> BM["Backmap to all-atom<br/>backmap_traj.py"]
```

The three ready-made command lines from the README cover the most common starting scenarios: a single chain in a non-periodic system (`python run_latest.py -c conf.pdb -p conf.psf -o test -t 298 -e non -s 150`), an RNA chain with Mg²⁺ in a 10 nm periodic box (`-e NVT -b 10 -s 150 -m 5`), and a condensate slab in a 15×15×50 nm box (`-e NVT -b 15 15 50 -s 150`). Each maps directly onto the packing assets in `examples/` — monomer for the first, `packmol.inp` for the last.

Sources: [README.md](/README.md#L90-L137), [packmol.inp](/examples/packmol.inp#L1-L11), [build.py](/scripts/build.py#L1-L30)

## A Recommended Path Through the Material

For a beginner, we suggest consuming the material in this order, which moves from zero-install to full local operation:

1. **Run the notebook first.** Open `HyRes_Quickstart.ipynb` in Colab, change only the `SEQUENCE` variable, and Run all — you get a built structure, a PSF, a trajectory, and a 3D visualization without touching your machine.
Sources: [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L47-L84)
2. **Read the three-liners.** `build_peptide.py`, `build_RNA.py`, and `create_psf.py` show the exact library calls the notebook generated under the hood.
Sources: [build_peptide.py](/examples/build_peptide.py#L1-L3), [create_psf.py](/examples/create_psf.py#L1-L4)
3. **Batch it locally.** Feed `idps.seq` to `batch_example.py`, or a single file to `scripts/build.py`, to understand the low-level builder loop.
Sources: [batch_example.py](/examples/batch_example.py#L1-L31), [build.py](/scripts/build.py#L1-L30)
4. **Run your first local simulation** with `scripts/run_demo.py` using the same flags the notebook uses (`-e non` for a single chain).
Sources: [run_demo.py](/scripts/run_demo.py#L26-L34)
5. **Scale up**: pack a condensate with `packmol.inp`/`quick_pack.py`, run with `run_latest.py`, then analyze or backmap.
Sources: [quick_pack.py](/scripts/quick_pack.py#L1-L89), [backmap_traj.py](/scripts/backmap_traj.py#L1-L141)

| Symptom | Likely cause | Fix |
|---|---|---|
| `run_demo.py` not found after `pip install` | `scripts/` is not part of the pip package | Clone the repository, as the quickstart notebook does |
| Wrong/ambiguous PSF for multi-chain systems | Adjacent chains share chain/seg IDs | Use `changechains` in Packmol (`packmol.inp`) or distinct chain IDs |
| `psfgen` installation fails | `psfgen` requires Python ≤ 3.11 | Create the conda env with Python 3.9–3.11 (`conda install -c conda-forge psfgen`) |
| Analysis tool can't open trajectory | XTC vs DCD mismatch | Check the reporter block of the runner you used; switch tool or uncomment the other reporter |
| Confused by argument order in `test_RNA.py` | Legacy example ordering | Follow the README convention: name first, sequence second |

Sources: [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L117-L132), [README.md](/README.md#L17-L21), [packmol.inp](/examples/packmol.inp#L6-L10)

## Continue Your Journey

This page gave you the map; the catalog takes you into each territory. Before going deeper, make sure you have completed [Quick Start](2-quick-start), [Installation & Dependencies](3-installation-and-dependencies), and skimmed [Command-Line Tools Reference](4-command-line-tools-reference), since every example here exercises those entry points. To understand *why* the builder calls work the way they do, continue to [Architecture Overview](6-architecture-overview), then into the structure-building pages that the examples foreshadow: [Peptide Building from Sequence](9-peptide-building-from-sequence), [RNA & DNA De Novo Builder](10-rna-and-dna-de-novo-builder), and [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids). For the runner scripts, the natural next stops are [System Setup Pipeline](19-system-setup-pipeline) and [Running Production MD](20-running-production-md); for the packing and analysis utilities, see [LLPS Condensate Packing](28-llps-condensate-packing) and [Backmapping & Analysis Scripts](27-backmapping-and-analysis-scripts).
