

This page documents the package's bridge to all-atom molecular dynamics: a single orchestration module, `GromacsMDRunner`, plus a set of five MDP parameter templates, that converts a PDB structure into a fully solvated, neutralized CHARMM36 system and drives it through the canonical GROMACS pipeline — topology generation, solvation, ionization, energy minimization, NVT/NPT equilibration, and up to 100 ns of production MD — entirely from the command line. The audience target here is intermediate developers who need to understand the automation boundary: what the bridge hard-codes, what it exposes as parameters, and where manual provisioning is still required.

Sources: [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L11-L24), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L124-L167)

## Position in the Multi-Scale Workflow

The repository supports two parallel simulation tracks that share PDB files as their common input format. The coarse-grained track converts a PDB into XML via the [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) and executes reduced-unit AH-model dynamics through the [PYGAMD Simulation Runner](9-pygamd-simulation-runner). The all-atom track bypasses XML entirely: the GROMACS bridge consumes the PDB directly and produces a physically-parameterized atomistic system with explicit solvent. The two tracks are architecturally independent — no data format flows automatically from PYGAMD trajectories into `GromacsMDRunner` — but both start from the same structural source, enabling coarse-grained exploration followed by atomistic refinement of a candidate structure.

```mermaid
flowchart LR
    subgraph CG["Coarse-grained track (PYGAMD)"]
        P1["PDB input"] --> X["XML system builder"] --> E1["PYGAMD GPU engine"] --> T1["CG trajectories"]
    end
    subgraph AA["All-atom track (GROMACS bridge)"]
        P2["PDB input"] --> S["Solvation + neutralization<br/>0.15 M SOD/CLA"] --> EQ["min → NVT → NPT"] --> M["Production MD<br/>CHARMM36, up to 100 ns"]
    end
    P1 -. shared input .- P2
```

| Dimension | Coarse-grained PYGAMD track | GROMACS all-atom bridge |
|---|---|---|
| Particle resolution | One bead per residue/nucleotide | Every atom, including hydrogens |
| Force field | AH/DH models, reduced units | CHARMM36 + TIP3P water model |
| Solvent treatment | Implicit (Debye-Hückel screening) | Explicit water (SPC216 packing), 0.15 M salt |
| Engine interface | Python `gala` API | `gmx` CLI driven via `subprocess.run` |
| Output format | XML snapshots | GRO / XTC / EDR / LOG with checkpointing |

Sources: [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L70-L104), [single_protein.py](pygamd_v_me_50_meal/simulation_runner/single_protein.py#L36-L50), [Protein_RNA_run.py](pygamd_v_me_50_meal/Protein_RNA_run.py#L38-L42)

## The GromacsMDRunner Class

The entire bridge lives in one module with a single public class. The constructor takes a PDB path and an optional `mdps_dir` override, and immediately performs three setup actions: it classifies the molecule by residue-name scanning (Biopython's `PDBParser`), derives a working directory named after the PDB filename stem placed *sibling* to the input file, and globs all `*.mdp` templates from the packaged `all_atom_mdp` directory. The CHARMM36 force field directory is expected at `pygamd_v_me_50_meal/gromacs/charmm36.ff/` — referenced at construction time but **not present in the repository tree**, making manual provisioning mandatory before first use.

```mermaid
classDiagram
    class GromacsMDRunner {
        +str pdb_file
        +str molecule_type
        +str pdb_dir
        +list mdp_files
        +str charmm36_ff_dir
        +analyze_molecule_type(pdb_file) str
        +change_content_by_line(file, line_idx, new_content)
        +build_simulation_box()
        +run_simulation(temperature, gpu_id, mdrun_steps)
    }
    class CLI ["__main__.py CLI dispatch"] {
        -gromacs_pdb
        -gromacs_pdb_dir
        -gromacs_t
        -gromacs_gpu
        -gromacs_steps
    }
    CLI --> GromacsMDRunner : instantiates and drives
    GromacsMDRunner --> all_atom_mdp : copies MDP templates
    GromacsMDRunner --> charmm36ff : deploys force field into workdir
    GromacsMDRunner --> gmx : subprocess.run per stage
```

Molecule classification inspects the first matching residue encountered in the structure against three residue sets, with detection order fixed as protein → RNA → DNA. DNA is detectable but has no dedicated execution branch, so a DNA-only PDB would skip `pdb2gmx` entirely and fail downstream.

| Category | Residue names recognized | Detection result |
|---|---|---|
| Protein | ALA, ARG, ASN, ASP, CYS, GLN, GLU, GLY, HIS, ILE, LEU, LYS, MET, PHE, PRO, SER, THR, TRP, TYR, VAL | `"protein"` |
| RNA | A, U, C, G, ADE, URA, CYT, GUA | `"rna"` |
| DNA | DA, DT, DC, DG | detected, **no run branch implemented** |
| None of the above | — | `None` |

Sources: [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L12-L24), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L26-L58)

## System Preparation: `build_simulation_box`

This method automates the standard solvation workflow in a single pass. It creates the working directory, wipes it with `rm -f` (a POSIX shell dependency), copies the input PDB in as `protein.pdb`, deploys a full copy of `charmm36.ff` and all MDP templates into the directory, then chains six `gmx` calls. Critically, `os.chdir` moves the process into the working directory and **never returns** — every subsequent method assumes this is the current working directory. For RNA structures, `pdb2gmx` runs with `-ter` and scripted interactive answers (`4\n6\n`) to resolve terminal choices, and index construction inverts default group 1 (`!1`) so thermostat groups can couple the RNA against everything else.

```mermaid
flowchart TD
    A["Input PDB<br/>single file or batch dir"] --> B{"analyze_molecule_type<br/>Bio.PDB residue scan"}
    B -->|protein| C["pdb2gmx<br/>-ff charmm36 -water tip3p -ignh"]
    B -->|rna| D["pdb2gmx -ter<br/>answers: 4 then 6"]
    C --> E["editconf<br/>cubic box, centered, d = 1.2 nm"]
    D --> E
    E --> F["solvate<br/>spc216.gro, updates topol.top"]
    F --> G["grompp ions.mdp → genion<br/>SOD / CLA, 0.15 M, -neutral, group SOL"]
    G --> H["make_ndx<br/>protein: q · RNA: !1 + q"]
    H --> I["Minimization<br/>minim.mdp, steepest descent"]
    I --> J["NVT 100 ps<br/>v-rescale, POSRES"]
    J --> K["NPT 100 ps<br/>Parrinello-Rahman"]
    K --> L["Production MD<br/>default 100 ns, C-rescale"]
```

| Stage command | Inputs | Purpose | Notable settings |
|---|---|---|---|
| `gmx pdb2gmx` | `protein.pdb` | Build topology + protonated structure | `-ff charmm36 -water tip3p -ignh`; RNA adds `-ter` |
| `gmx editconf` | `protein.gro` | Center and box the solute | `-bt cubic -d 1.2` (nm padding) |
| `gmx solvate` | `newbox.gro` | Fill box with water | `spc216.gro`; solute/water counts added to `topol.top` |
| `gmx grompp` | `ions.mdp` | Preprocess for ion placement | output `ions.tpr` |
| `gmx genion` | `ions.tpr` | Replace water with salt ions | `-pname SOD -nname CLA -conc 0.15 -neutral`; `SOL` piped via stdin |
| `gmx make_ndx` | `solv_ions.gro` | Generate `index.ndx` | stdin-driven group selection per molecule type |

Sources: [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L70-L83), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L86-L121)

## Equilibration and Production: `run_simulation`

The runtime method executes four sequential `grompp`/`mdrun` pairs. Energy minimization and the production run are launched with 16 OpenMP threads (`-nt 16 -ntmpi 16`), while NVT and NPT add `-gpu_id` for GPU offload. Before each `grompp`, the MDP templates are patched in place by the `change_content_by_line` helper, which rewrites a single line by **1-based line index**. Note the error-handling asymmetry: all `grompp` calls use `check=True` (fail fast with logs written to `grompp_*.log`), the final production `mdrun` also uses `check=True`, but the minimization `mdrun` at line 130 does not — a failed minimization surfaces only at the next stage.

| Patch target | Template line (1-based) | Parameter | Trigger condition | Written value |
|---|---|---|---|---|
| `nvt.mdp` | 31 | `tc-grps` | molecule type is RNA | `RNA !RNA` |
| `nvt.mdp` | 33 | `ref_t` | `temperature != 300.0` | `{temperature} {temperature}` |
| `npt.mdp` | 31 | `tc-grps` | molecule type is RNA | `RNA !RNA` |
| `npt.mdp` | 33 | `ref_t` | `temperature != 300.0` | `{temperature} {temperature}` |
| `mdrun.mdp` | 3 | `nsteps` | always | `{mdrun_steps}` with computed duration annotation |

The production duration is derived at runtime as `mdrun_steps * 0.002 * 1e-3` nanoseconds (2 fs timestep), so the default 50,000,000 steps yields exactly 100 ns, matching the annotation pre-baked into the template. One subtlety for non-300 K runs: only the `ref_t` lines are patched — the Maxwell velocity-generation seed (`gen_temp = 300`) in `nvt.mdp` is left untouched, so initial velocities are always drawn at 300 K and the thermostat ramps to the target.

Sources: [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L61-L67), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L124-L167), [nvt.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/nvt.mdp#L30-L41)

## MDP Template Reference

The five templates in `all_atom_mdp/` follow the canonical GROMACS lysozyme tutorial structure — their `title` strings still read "OPLS Lysozyme" even though the runner applies CHARMM36 — with the production template (`mdrun.mdp`) diverging significantly toward modern CHARMM36 practice: force-switched vdW between 1.0–1.2 nm, 1.2 nm electrostatic cutoffs with PME, and the C-rescale barostat.

| Template | Stage | Integrator / length | Thermostat | Barostat |
|---|---|---|---|---|
| `ions.mdp` | Ion-prep preprocessing | steep, ≤ 50,000 steps, `coulombtype = cutoff` | none | none |
| `minim.mdp` | Energy minimization | steep, ≤ 50,000 steps, `emtol` 1000 kJ/mol/nm | none | none |
| `nvt.mdp` | NVT equilibration | md, 100 ps (dt 2 fs), POSRES on | v-rescale, τ 0.1 ps, 300 K, `Protein Non-Protein` | none |
| `npt.mdp` | NPT equilibration | md, 100 ps (dt 2 fs), POSRES on | v-rescale | Parrinello-Rahman, 1 bar, τ 2.0 ps |
| `mdrun.mdp` | Production | md, nsteps set at runtime (default 100 ns) | v-rescale, τ 1.0 ps, `Water non-Water` | C-rescale, isotropic, τ 5.0 ps |

Production output cadence: `nstxout-compressed = 50000` writes a compressed trajectory frame every 100 ps (50,000 × 2 fs), `nstenergy` every 2 ps, and `nstlog` every 200 ps. Full-precision coordinates, velocities, and forces dump at 1000 ps intervals (`nstxout/nstvout/nstfout = 500000`), so the practical trajectory product is `md.xtc` at 10 frames/ns.

Sources: [mdrun.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/mdrun.mdp#L1-L41), [nvt.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/nvt.mdp#L1-L41), [npt.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/npt.mdp#L30-L44), [minim.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/minim.mdp#L1-L14), [ions.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/ions.mdp#L1-L14)

## CLI Usage

The bridge is the only programmatic entry point — the Semantic Kernel agent layer (see [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel)) exposes analysis tools only and does not register any GROMACS function, so automation must go through the installed command (`vssk50` / `vssk50_en`). The dispatch branch runs **before** the `-p` path-resolution logic, meaning GROMACS invocations never require a system directory context.

```bash
# Single structure, defaults: 300 K, GPU 0, 100 ns
vssk50 -gromacs_pdb /path/to/structure.pdb

# Custom temperature and GPU
vssk50 -gromacs_pdb structure.pdb -gromacs_t 310.0 -gromacs_gpu 1

# Batch mode: every .pdb file in the directory, sequentially
vssk50 -gromacs_pdb_dir /path/to/pdb_dir -gromacs_steps 25000000
```

| CLI flag | Type / default | Effect |
|---|---|---|
| `-gromacs_pdb` | path, none | Full workflow on one PDB; runs then exits |
| `-gromacs_pdb_dir` | directory, none | Batch mode: every `.pdb` file processed sequentially |
| `-gromacs_t` | float, 300.0 | Target temperature in K; patches `ref_t` in NVT/NPT |
| `-gromacs_gpu` | string, "0" | GPU id forwarded to `mdrun` for NVT/NPT/MD |
| `-gromacs_steps` | int, 50,000,000 | Production steps; × 2 fs = 100 ns at default |

In batch mode, because `build_simulation_box` leaves the process inside each per-PDB working directory, the CLI loop compensates by restoring the original working directory (`os.chdir(pwd)`) after each simulation. Directory iteration uses `os.listdir`, which does not guarantee deterministic ordering across platforms.

Sources: [__main__.py](pygamd_v_me_50_meal/__main__.py#L182-L196), [__main__.py](pygamd_v_me_50_meal/__main__.py#L278-L299), [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L8-L30)

## Environment Requirements and Deployment Notes

Four dependencies gate first execution. GROMACS binaries (`gmx`) must be on `PATH` for every stage; Biopython provides `Bio.PDB` for residue classification; the GPU stages require GROMACS built with GPU support matching the `-gromacs_gpu` id; and the CHARMM36 force field directory must exist at the module-relative path before `build_simulation_box` copies it into each working directory.

> [!TIP]
> The `charmm36.ff/` directory referenced at constructor line 23 is absent from the repository tree. You must download it (e.g., from CHARMM-GUI's force-field distribution) and place it at `pygamd_v_me_50_meal/gromacs/charmm36.ff/`; otherwise `shutil.copytree` raises on the first run.

> [!TIP]
> All MDP customizations are line-index patches (lines 31, 33, and 3, converted 1-based). If you edit the templates in `all_atom_mdp/`, preserve those line positions exactly — inserting or removing lines silently redirects patches onto the wrong parameters.

Produced artifacts accumulate in the per-PDB working directory alongside the deployed force field and templates:

| Artifact | Producer stage | Contents |
|---|---|---|
| `protein.pdb`, `topol.top`, `protein.gro` | `pdb2gmx` | Protonated structure + CHARMM36 topology |
| `newbox.gro` → `solv.gro` → `solv_ions.gro` | `editconf` / `solvate` / `genion` | Boxed, solvated, neutralized coordinates |
| `index.ndx` | `make_ndx` | Thermostat/analysis group definitions |
| `em.gro` | minimization | Energy-minimized starting structure |
| `nvt.gro/.cpt`, `npt.gro/.cpt` | equilibration | Equilibrated states with checkpoints for restart chaining |
| `md.tpr`, `md.xtc`, `md.gro`, `md.log`, `md.edr` | production | 10 frames/ns trajectory plus energies and logs |
| `grompp_*.log`, `solvate.log`, `edit_conf.log`, `genion.log` | stage wrappers | Redirected stdout/stderr for failure diagnosis |

Sources: [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L17-L23), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L96-L114), [mdrun.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/mdrun.mdp#L3-L10)

## Troubleshooting Guide

| Symptom | Root cause (code evidence) | Remedy |
|---|---|---|
| `copytree` failure on first run | `charmm36.ff/` not provisioned at `pygamd_v_me_50_meal/gromacs/` | Place CHARMM36 force field directory at the module-relative path |
| `gmx: command not found` | All stages invoke `gmx` via `subprocess.run` relying on `PATH` | Install GROMACS or activate its environment first |
| DNA-only PDB skips topology generation | `build_simulation_box` branches only on `protein`/`rna`; `dna` detection has no branch | Provide a branch or convert residues before bridging |
| `grompp` fails at NVT for RNA systems | `tc-grps = RNA !RNA` must match groups in the `!1`-generated `index.ndx` | Inspect `index.ndx` group names; adjust `make_ndx` input or templates |
| Minimization failure passes silently | `mdrun_minim` (line 130) lacks `check=True`, unlike production (line 167) | Check `grompp_minim.log` and `em.log`; NVT `grompp` will fail on a bad `em.gro` |
| Non-300 K run starts from 300 K velocities | Only `ref_t` lines patched; `gen_temp = 300` in `nvt.mdp` line 40 untouched | Manually set `gen_temp` in the template for elevated-temperature starts |
| Thread oversubscription on smaller nodes | Hard-coded `-nt 16 -ntmpi 16` for minimization and production | Edit lines 129/164 for your hardware |

Sources: [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L86-L94), [run_gromacs_from_pdb.py](pygamd_v_me_50_meal/gromacs/run_gromacs_from_pdb.py#L124-L167), [nvt.mdp](pygamd_v_me_50_meal/gromacs/all_atom_mdp/nvt.mdp#L39-L41)

## Next Steps

With the bridge understood as a CLI-driven, template-patched automation of the standard CHARMM36 workflow, natural continuations in this documentation are:

- [Amino Acid Constants and Parameter Reference](18-amino-acid-constants-and-parameter-reference) — the parameter constants underlying the coarse-grained models you may want to reconcile against CHARMM36 results
- [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handline-placeholder) — post-processing concepts that apply to any trajectory analysis workflow
- [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel) — the preceding Extended Capabilities page, explaining why GROMACS deliberately remains CLI-only outside the agent's tool registry
