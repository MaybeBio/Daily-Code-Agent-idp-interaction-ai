

The `scripts/` directory is HyresBuilder's toolbox of standalone command-line programs. While the Python package (`HyresBuilder`) provides the underlying building blocks, these scripts are the ready-to-run entry points you will actually execute in a terminal: building coarse-grained (CG) structures from sequence, packing molecules into a periodic box, generating PSF topology files, launching GPU molecular dynamics (MD) runs, repairing structures, and post-processing trajectories. This page is a reference manual for every script, its arguments, defaults, and outputs.

## The scripts/ Directory at a Glance

Every command-line tool follows the same core pipeline — **build → pack → generate PSF → run MD → analyze** — so it helps to see how they relate before learning individual flags:

```mermaid
flowchart LR
    subgraph BUILD["Structure Building"]
        S["sequence file"] --> B["build.py"]
        B --> M1["CG monomer PDB"]
        PID["RCSB PDB ID"] --> AF["AmyloidFibrilBuilder.py"]
        AF --> M2["CG fibril PDB<br/>+ restraint run script"]
    end
    subgraph SETUP["System Setup"]
        M1 --> QP["quick_pack.py"]
        M2 --> QP
        QP --> CP["conf.pdb (in box)"]
        CP --> PG["psfgen_latest.py"]
        PG --> PSF["conf.psf"]
    end
    subgraph RUN["Simulation"]
        CP --> R["run_latest.py family"]
        PSF --> R
        R --> OUT[".xml / .dcd / .log / .chk"]
        OUT --> RS["run_resume.py"]
    end
    subgraph POST["Post-Processing"]
        OUT --> CL["clustering_mda_v3.py"]
        OUT --> BM["backmap_traj.py"]
        BM --> AA["all-atom trajectory"]
    end
```

The full inventory, grouped by purpose:

| Script | Category | Interface | What it does |
|---|---|---|---|
| `build.py` | Building | positional (`sys.argv`) | Builds a CG peptide PDB from a one-letter sequence file |
| `AmyloidFibrilBuilder.py` | Building | `argparse` | Stacks a PDB template into a long amyloid fibril, fills loops, converts to HyRes |
| `build_missing_residues_assembly.py` | Structure repair | `argparse` | Rebuilds missing residues/loops in biological assemblies |
| `quick_pack.py` | Packing | positional (`argparse`) | Packs a PDB into a periodic box via Packmol |
| `psfgen_latest.py` | Topology | `argparse` | Generates multi-chain HyRes PSF files |
| `run_latest.py` | Simulation | `argparse` | Standard long production MD run |
| `run_demo.py` | Simulation | `argparse` | Short demo run (quick sanity check) |
| `run_resume.py` | Simulation | `argparse` | Resumes an interrupted run from a checkpoint |
| `run_latest_Mg.py` | Simulation | `argparse` | Runner tuned for Mg²⁺-containing systems |
| `run_latest_rG4s.py` | Simulation | `argparse` | Runner for RNA G-quadruplex systems |
| `run_iConRNA.py` | Simulation | `argparse` | Runner for the iConRNA model (PNAS 2025) |
| `run_latest_Metabolite.py` | Simulation | `argparse` | Runner adding metabolite force corrections |
| `backmap_traj.py` | Post-processing | config-at-top-of-file | Converts CG trajectories back to all-atom |
| `clustering_mda_v3.py` | Analysis | config-at-top-of-file | Counts aggregation numbers via hierarchical clustering |
| `clustering_centering_density_v2.py` | Analysis | config-at-top-of-file | Density-based clustering companion script |
| `psfgen_phosphorylation.py` | Topology | — | PSF generation variant for phosphorylated systems |

Sources: [build.py](scripts/build.py#L1-L30), [README.md](README.md#L1-L50), [run_latest.py](scripts/run_latest.py#L1-L7)

## Shared Conventions

Before diving into individual tools, five conventions apply across the whole toolbox:

1. **Two interface styles.** Simple tools (`build.py`) read bare positional arguments via `sys.argv`, while everything else uses Python's `argparse` library with short (`-c`) and long (`--pdb`) flags. Always check a script's header docstring first — it usually contains a usage example.
2. **A consistent output family.** Simulation runners all write files named after the `-o` prefix: `{out}.xml` (serialized OpenMM system), `{out}.pdb` (sparse PDB trajectory), `{out}.dcd` or `{out}.xtc` (main trajectory), `{out}.log` (thermodynamic data), and `{out}.chk` (checkpoint for resuming).
3. **Box sizes in nanometers.** Packing and `-b/--box` arguments take nanometers; scripts convert internally where needed.
4. **`conf.pdb` + `conf.psf` as the handshake.** Most runners default to reading `conf.pdb` and `conf.psf` from the current directory — the files produced by the packing and PSF steps.
5. **GPU selection is hardcoded.** Runners pin `gpu_id = "0"`; edit the script if you need a different device.

> [!TIP]
> The runner scripts are designed to be *edited, not just executed*. Production length, timesteps, and reporter frequencies are plain constants near the top of each script (e.g., `prod_step = 1250000000`), not CLI flags. The standard workflow is: copy the script into your working directory, adjust the constants, then run it with your flags.

Sources: [run_latest.py](scripts/run_latest.py#L20-L47), [build.py](scripts/build.py#L5-L9), [quick_pack.py](scripts/quick_pack.py#L54-L72), [run_latest.py](scripts/run_latest.py#L67-L68)

## Building a Monomer from Sequence: `build.py`

The simplest tool in the collection converts a one-letter amino acid sequence into a HyRes CG PDB structure. It reads two positional arguments — the sequence file and the output filename:

```bash
python build.py seq protein.pdb
```

Internally it reads the first line of the sequence file and strips whitespace, then constructs the CG backbone residue by residue: `Geometry.geometry()` converts each one-letter code into the model's geometric parameters, `HyresBuilder.initialize_res()` creates the first residue, and `add_residue()` appends each subsequent one. The result is saved with Biopython's `PDBIO`. Note that the optional terminal oxygen (OXT) addition is present but commented out at line 25 — uncomment it if your downstream step requires it.

Sources: [build.py](scripts/build.py#L5-L14), [build.py](scripts/build.py#L16-L29)

## Packing into a Periodic Box: `quick_pack.py`

`quick_pack.py` wraps the external [Packmol](http://m3g.github.io/packmol/) program to place one molecule at the center of a rectangular box, which is how multi-chain condensate systems get started:

```bash
python quick_pack.py monomer.pdb 20 20 20    # box of 20 x 20 x 20 nm
```

| Argument | Type | Default | Meaning |
|---|---|---|---|
| `pdb_file` | positional, required | — | Path to the input PDB |
| `x`, `y`, `z` | positional, required | — | Box dimensions along each axis **in nanometers** |

The tool generates a Packmol input file `pack.inp` (tolerance 2.0 Å, fixed molecule at the box center), invokes the `packmol` executable through a shell call, then post-processes the resulting `conf.pdb` by inserting a `CRYST1` record so OpenMM recognizes the periodic box. The nanometer inputs are multiplied by 10 to convert to the Ångström units Packmol expects.

Sources: [quick_pack.py](scripts/quick_pack.py#L48-L72), [quick_pack.py](scripts/quick_pack.py#L4-L30), [quick_pack.py](scripts/quick_pack.py#L74-L88)

## Generating the Topology: `psfgen_latest.py`

A **PSF file** (protein structure file) tells OpenMM which atoms exist and how they are bonded. `psfgen_latest.py` builds one by replicating monomer PDBs into multiple chains, using the `psfgen` engine loaded with the bundled HyRes force-field topologies for protein and RNA:

```bash
python psfgen_latest.py -i protein.pdb rna.pdb -n 10 2 -m P R -o conf.psf -t neutral
```

| Flag | Default | Meaning |
|---|---|---|
| `-i / --input_pdb_files` | required (list) | Monomer PDB file(s); one per molecular species |
| `-o / --output_psf_file` | required | Output PSF path |
| `-n / --num_of_chains` | `[1]` (list) | Copies to make of each input; same length as `-i` |
| `-m / --molecule_type` | `['P']` (list) | Type of each input; same length as `-i` |
| `-t / --ter` | `neutral` | Terminal charge state of protein chains |

Molecule types and the segment IDs they generate:

| Type | Molecule | Segment ID pattern |
|---|---|---|
| `P` | Protein | `P{A,B,...}{copy index}` e.g. `PA0`, `PA1` |
| `R` | RNA | `R{A,B,...}{copy index}` e.g. `RA0` |
| `D` | DNA | declared in help; handled by the segment loop |
| `C` | Protein–RNA complex | auto-decomposed into `PC...`/`RC...` segments |
| `Mg` | Magnesium ion | `MG{i}` |

The `-t` flag sets protein terminus charges: `neutral` (default), `charged` (both ends ±1), `NT` (only N-terminal +1), `CT` (only C-terminal −1), or `positive`. Protein segments get bond/angle autogeneration; RNA segments additionally skip dihedral autogeneration because RNA dihedrals come from the specialized iConRNA potentials.

> [!TIP]
> The single-letter prefixes in segment IDs (`P`, `R`, `PC`, `RC`, `MG`) are not cosmetic — downstream logic *depends* on them. For example, `decompose_complex` decides how to rebuild segments by testing `segid.startswith("P")` versus `startswith("R")`, and anything else aborts with "Only protein-protein or protein-RNA complex is supported." Never rename segments arbitrarily.

Sources: [psfgen_latest.py](scripts/psfgen_latest.py#L43-L62), [psfgen_latest.py](scripts/psfgen_latest.py#L64-L94), [psfgen_latest.py](scripts/psfgen_latest.py#L7-L40), [psfgen_latest.py](scripts/psfgen_latest.py#L96-L102)

## The Simulation Runner Family

Seven scripts share the same skeleton: parse flags → build the OpenMM system → minimize → equilibrate → attach reporters → run production → save a checkpoint. They differ only in which setup function they call and a few hardcoded constants.

### Common CLI flags (all runners)

| Flag | Default | Meaning |
|---|---|---|
| `-c / --pdb` | `conf.pdb` | Coordinate input file |
| `-p / --psf` | `conf.psf` | Topology input file |
| `-o / --out` | `system` | Prefix for all outputs (`.xml`, `.dcd/.xtc`, `.log`, `.chk`) |
| `-t / --temp` | `303` | Temperature in Kelvin |
| `-b / --box` | none | Box dimensions in nm, e.g. `-b 50 50 50` |
| `-s / --salt` | `150.0` | Salt concentration in mM (sets Debye-Hückel screening) |
| `-e / --ens` | `NVT` | Ensemble: `NPT`, `NVT`, or `non` (non-periodic) |
| `-m / --Mg` | `0.0` | Mg²⁺ concentration in mM |

Sources: [run_latest.py](scripts/run_latest.py#L20-L29)

### What a run actually does

After `utils.setup(params)` assembles the system, the script writes the full serialized system to `{out}.xml`, prints a force inventory, minimizes (up to 500,000 iterations), equilibrates for 10,000 steps at a small timestep (0.0001 ps — deliberately gentle for imperfect starting structures), then switches to the production timestep (0.008 ps) and runs the production stage with four reporters attached: PDB trajectory, DCD trajectory, log, and checkpoint. The checkpoint is the safety net — it lets `run_resume.py` continue an interrupted job.

```mermaid
flowchart TD
    A["Parse CLI flags"] --> B["utils.setup(params) builds OpenMM System"]
    B --> C["Write {out}.xml"]
    C --> D["Energy minimization"]
    D --> E["Equilibration: 10,000 steps @ dt = 0.0001 ps"]
    E --> F["Attach reporters: PDB + DCD + log + checkpoint"]
    F --> G["Production: dt = 0.008 ps"]
    G --> H["Save final {out}.chk"]
```

Sources: [run_latest.py](scripts/run_latest.py#L32-L59), [run_latest.py](scripts/run_latest.py#L67-L88), [run_latest.py](scripts/run_latest.py#L90-L95)

### Runner comparison

| Script | Setup function | Distinguishing constants / behavior | Typical use |
|---|---|---|---|
| `run_latest.py` | `utils.setup` | dt_prod 0.008 ps; DCD trajectory; dielectric 60 | Standard long production runs |
| `run_demo.py` | `utils.setup` | Only 12,500,000 prod steps; **XTC** trajectory | Fast end-to-end sanity check |
| `run_resume.py` | `utils.setup` + `loadCheckpoint` | Extra `-r/--chk` flag; re-opens reporters with `append=True` | Continuing interrupted runs |
| `run_latest_Mg.py` | `utils.setup` | dt_equil 0.001 ps; requires computing the Mg–RNA `lmd` coupling parameter | Mg²⁺-containing systems |
| `run_latest_rG4s.py` | `utils.rG4s_setup(params, GG=...)` | Extra `-g/--GG` flag (G–G pair strength, default 3.0 kcal/mol); dt_prod 0.004 ps | RNA G-quadruplexes |
| `run_iConRNA.py` | `utils.iConRNA_setup(params)` | Dielectric constant 20 (not 60); RNA type selectable in-script (`rU` default, also `rA`, `CAG`, custom) | iConRNA model (PNAS 2025) |
| `run_latest_Metabolite.py` | `utils.setup` + `modification` | Injects `modify_metabolite(CharmmPsfFile(psf), system)` as a system-modification hook | Systems with metabolites/cofactors |

Sources: [run_latest.py](scripts/run_latest.py#L33-L47), [run_demo.py](scripts/run_demo.py#L35-L47), [run_demo.py](scripts/run_demo.py#L84-L88), [run_resume.py](scripts/run_resume.py#L28-L35), [run_latest_Mg.py](scripts/run_latest_Mg.py#L32-L59), [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L28-L48), [run_latest_rG4s.py](scripts/run_latest_rG4s.py#L34-L72), [run_iConRNA.py](scripts/run_iConRNA.py#L43-L56), [run_latest_Metabolite.py](scripts/run_latest_Metabolite.py#L59-L62)

### Resuming an interrupted run: `run_resume.py`

Long production runs (billions of steps) get interrupted. `run_resume.py` accepts one extra flag beyond the common set:

| Flag | Default | Meaning |
|---|---|---|
| `-r / --chk` | `{out}.chk` | Checkpoint file to resume from; fails immediately if missing |

The script rebuilds the identical system with `utils.setup(params)`, then restores the full simulation state (positions, velocities, RNG) with `sim.loadCheckpoint(chk_file)`. Crucially, its reporters use `append=True`, so the existing XTC trajectory and log continue seamlessly rather than being overwritten.

Sources: [run_resume.py](scripts/run_resume.py#L20-L35), [run_resume.py](scripts/run_resume.py#L54-L70)

## Structure Repair Tools

### `AmyloidFibrilBuilder.py` — fibrils from a PDB template

This is the most feature-complete CLI tool. Given a PDB entry for an amyloid fibril seed, it downloads the structure, stacks copies along the fibril axis to build a long core, models the missing loops with MODELLER, and optionally converts everything to the HyRes CG model:

```bash
python AmyloidFibrilBuilder.py 6msm -n 40 -p 2 -c 5 -o my_fibril.pdb
```

| Flag | Default | Meaning |
|---|---|---|
| `pdb_id` | required | RCSB PDB identifier, e.g. `6msm` |
| `-n / --nlayers` | `40` | Number of β-sheet layers to stack |
| `-p / --nprotof` | auto-detect | Protofilaments per layer (auto-read from the CIF if omitted) |
| `-c / --ncycles` | `5` | MODELLER optimization cycles for loop modeling |
| `-o / --output` | `conf.pdb` | Final CG PDB filename |
| `-t / --terminal` | `neutral` | Terminus charge state (`neutral`, `charged`, `NT`, `CT`) |
| `-w / --work-dir` | `.` | Working directory for downloads and intermediates |
| `--nohyres` | off | Skip the all-atom → HyRes conversion |
| `-v / --verbose` | off | Debug-level logging |

The three logged steps are: (1) download PDB/CIF/FASTA from RCSB via `wget`; (2) `build_long_core` stacks the seed; (3) `add_missing_loops` fills gaps with MODELLER. If HyRes conversion is enabled, the pipeline additionally adds backbone hydrogens, calls `Convert2CG.at2cg()` with your chosen terminus state, and generates `run_latest_restraint.py` — a simulation script pre-wired with positional restraints from the MODELLER alignment file, ready to relax the fresh fibril.

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L640-L656), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L674-L717), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L58-L101)

### `build_missing_residues_assembly.py` — general missing-residue reconstruction

A four-phase reconstruction engine for incomplete structures, documented extensively in its own header:

| Usage mode | Command | What happens |
|---|---|---|
| Assembly mode | `python build_missing_residues_assembly.py 6WG6` | Downloads mmCIF, expands the biological assembly with gemmi, rebuilds all missing residues |
| Explicit CIF | `... 6WG6 --cif 6wg6.cif --assembly-id 1 --jobs 8` | Same, but from a local file with parallel segment building |
| Manual mode | `... --pdb model.pdb --ali model.ali --out filled.pdb` | Skip download/alignment; rebuild from provided PDB + MODELLER alignment |
| Relax-only | `... --relax-only in.pdb --out relaxed.pdb` | Skip building; just run the Phase-4 soft-core clash relaxation |

The phases are: (1) assembly + alignment; (2) complete incomplete deposited residues with PDBFixer; (3) grow loops and tails with a NeRF/CCD torsion solver with Ramachandran sampling and Metropolis MC clash resolution; (4) optional soft-core minimization where built residues move freely and deposited ones stay under positional restraints. Note this script depends on MODELLER, PDBFixer, gemmi, and Biopython.

Sources: [build_missing_residues_assembly.py](scripts/build_missing_residues_assembly.py#L59-L63), [build_missing_residues_assembly.py](scripts/build_missing_residues_assembly.py#L1-L57)

## Post-Processing Tools

### `backmap_traj.py` — CG trajectory → all-atom

Backmapping converts your coarse-grained trajectory into an all-atom one using the external `convert_cg2all` neural tool (submitted here via Slurm `srun` GPU jobs). This script has **no CLI arguments** — you edit its configuration block at the top:

| Variable | Example value | Meaning |
|---|---|---|
| `top` | `../conf.psf` | CG PSF with matching trajectory |
| `pdb0` / `pdb` | `../conf.pdb` | Reference structure (chain IDs get renamed to A/B) |
| `traj` | `../system.xtc` | CG trajectory to backmap |
| `num` | `10` | Number of parallel chunks |
| `nframe` | `100` | Frames per chunk |

The workflow: rename chain IDs → split the trajectory into evenly spaced chunks → backmap the reference structure (`--cg BB` backbone markers) and a monomer (`--cg MC`) → build an all-atom PSF with psfgen → launch `num` parallel GPU backmapping jobs over the chunks → recombine everything into `aa.xtc` → delete intermediates.

Sources: [backmap_traj.py](scripts/backmap_traj.py#L12-L17), [backmap_traj.py](scripts/backmap_traj.py#L26-L41), [backmap_traj.py](scripts/backmap_traj.py#L43-L83), [backmap_traj.py](scripts/backmap_traj.py#L85-L140)

### `clustering_mda_v3.py` — aggregation statistics

This analysis script quantifies how many separate clusters (oligomers/condensate nuclei) exist in each trajectory frame using hierarchical clustering: any two segments whose minimum inter-atomic distance is ≤ 6.0 Å join the same cluster. Like the backmapper, it is configuration-by-editing, with parameters at the top of the file:

| Variable | Default | Meaning |
|---|---|---|
| `r_criterion` | `6.0` Å | Distance cutoff for two chains to count as clustered |
| `freq` | `100` frames | Analyze every Nth frame |
| `time_step` | `0.04` ns | Time between analyzed frames (traj_freq × dt) |
| `n_jobs` | `20` | Multiprocessing workers |

It reads `conf.psf` + `system.xtc` from the current directory, distributes frame calculations across a process pool, and writes `aggr.dat` with four columns: time, monomer count, cluster count, and largest-cluster size — the raw material for nucleation and LLPS kinetics plots.

Sources: [clustering_mda_v3.py](scripts/clustering_mda_v3.py#L51-L56), [clustering_mda_v3.py](scripts/clustering_mda_v3.py#L18-L48), [clustering_mda_v3.py](scripts/clustering_mda_v3.py#L69-L87)

## A Typical End-to-End Session

Putting the tools together, a complete HyRes workflow for a protein–RNA condensate looks like this:

```bash
# 1. Build CG monomers
python build.py protein.seq monomer.pdb

# 2. Pack copies into a periodic box (writes conf.pdb)
python quick_pack.py monomer.pdb 50 50 50

# 3. Generate the topology (writes conf.psf)
python psfgen_latest.py -i monomer.pdb rna.pdb -n 10 2 -m P R -o conf.psf

# 4. Run production MD (outputs system.xml/.dcd/.log/.chk)
python run_latest.py -c conf.pdb -p conf.psf -o system -t 303 -s 150 -e NVT

# 5a. If interrupted, continue from the checkpoint
python run_resume.py -o system -r system.chk

# 5b. Analyze aggregation / convert to all-atom
python clustering_mda_v3.py
python backmap_traj.py
```

![LLPS benchmark systems](https://github.com/lslumass/HyresBuilder/blob/main/examples/benchmark_system/benchmark.png?raw=true)

The benchmark systems shipped in `examples/benchmark_system/` (LLPS1, LLPS2, monomer) provide ready-made versions of exactly this directory layout, so you can compare against a known-good setup.

Sources: [build.py](scripts/build.py#L5-L30), [quick_pack.py](scripts/quick_pack.py#L48-L88), [psfgen_latest.py](scripts/psfgen_latest.py#L43-L102), [run_latest.py](scripts/run_latest.py#L20-L95)

## Requirements & Troubleshooting

The scripts have dependencies beyond the core package, and each failure mode has a recognizable signature:

| Symptom | Likely cause | Fix |
|---|---|---|
| `quick_pack.py` prints "An error occurred while running Packmol" | `packmol` executable not on `PATH` | Install Packmol or add it to your PATH |
| `FileNotFoundError: Checkpoint file ... not found` | `-r/--chk` path wrong, or run never saved a checkpoint | Point `-r` at an existing `.chk` |
| `psfgen_latest.py`: "Only protein-protein or protein-RNA complex is supported." | `C`-type input PDB has segments without `P`/`R` prefixes | Ensure the complex PDB uses HyRes segment naming |
| `psfgen_latest.py` assertion about list lengths | `-n` or `-m` lists don't match the number of `-i` files | Provide one copy-count and one type per input PDB |
| `AmyloidFibrilBuilder.py` exits at download step | Bad PDB ID or no network | Verify the ID exists on rcsb.org; check connectivity |
| MODELLER errors in loop modeling | MODELLER requires a free academic license key | Configure your license before running |
| `backmap_traj.py` srun failures | No Slurm/GPU allocation, or `convert_cg2all` missing | Run on a GPU node with CG2All installed; or replace `srun` with direct calls |

Sources: [quick_pack.py](scripts/quick_pack.py#L39-L46), [run_resume.py](scripts/run_resume.py#L32-L35), [psfgen_latest.py](scripts/psfgen_latest.py#L21-L23), [psfgen_latest.py](scripts/psfgen_latest.py#L59-L62), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L674-L679), [backmap_traj.py](scripts/backmap_traj.py#L46-L56)

## Where to Go Next

You now know what every command-line tool does and how they chain together. Recommended reading order from here:

- [Example Notebooks & Scripts](5-example-notebooks-and-scripts) — the runnable `examples/` directory equivalents of everything above
- [Architecture Overview](6-architecture-overview) — how the `HyresBuilder` package modules behind these scripts are organized
- [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids) — deep dive into the PSF and naming conventions that `psfgen_latest.py` implements
- [Mutations & Terminus States](13-mutations-and-terminus-states) — background for the `-t/--terminal` charge options
- [System Setup Pipeline](19-system-setup-pipeline) and [Running Production MD](20-running-production-md) — what `utils.setup()` does between your flags and the running simulation
- [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation) — why equilibration starts at a tiny 0.0001 ps timestep
- [Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors) — the science behind `run_latest_Mg.py` and `run_latest_Metabolite.py`
- [Amyloid Aging Protocol](24-amyloid-aging-protocol) — the full fibril workflow that `AmyloidFibrilBuilder.py` feeds into
- [LLPS Condensate Packing](28-llps-condensate-packing) — advanced packing beyond `quick_pack.py`
- [Backmapping & Analysis Scripts](27-backmapping-and-analysis-scripts) — extended treatment of `backmap_traj.py` and the clustering scripts