

Every TOPO run is deliberately **self-contained**: all files it produces land in a single folder, and each file answers one specific question about the simulation. This page explains what those files are, where they come from in the code, how to read the state log, and how to load trajectories for analysis. It is your foundation for every tutorial and analysis workflow that follows — after reading it, you will be able to tell at a glance whether a run is healthy and how to feed its outputs into visualization or analysis tools.

## One Run, One Folder

A run triggered with `topo-mdrun -f md.ini` writes everything into one directory set by the `output_dir` setting (default `traj/`), with files named after `outname` (default `traj`). The runner calls `cfg.prepare_output_dir()` before building the system, so the folder exists before the first file is written. All downstream file paths — `.dcd`, `.log`, `.psf`, checkpoint, final PDB, run metadata — are derived from this single pair of settings.

**Important**: each run *overwrites* the contents of the run folder. To keep several runs side by side, point each at its own folder (for example `output_dir = runs/P0CX28_T300`) or change `outname`.

Sources: [outputs.rst](docs/usage/outputs.rst#L4-L5), [outputs.rst](docs/usage/outputs.rst#L55-L59), [mdrun.py](topo/mdrun/mdrun.py#L67-L70)

## The Files a Run Produces

The output pipeline is shared by every run mode. The engine builds the system and dumps topology, attaches three reporters during the run (checkpoint, trajectory, state log), and finalizes with a last-conformation PDB and a closed-out metadata record:

```mermaid
flowchart LR
    A["md.ini"] --> B["topo-mdrun"]
    B --> C["build_system"]
    B --> D["setup_simulation"]
    B --> E["run_protocol"]
    B --> F["finalize_simulation"]
    C --> P1[".psf topology"]
    C --> P2["&lt;pdb&gt;_CA.pdb native reference"]
    D --> R1["runinfo.write_run_start"]
    R1 --> P3["_runinfo.log"]
    E --> REP["attach_reporters"]
    REP --> P4[".dcd trajectory"]
    REP --> P5[".log state log"]
    REP --> P6[".chk checkpoint"]
    F --> P7["_final.pdb"]
    F --> R2["runinfo.write_run_end"] --> P3
```

After a run completes, the folder contains:

| File | Format | Contents / use | Written by |
|------|--------|----------------|------------|
| `<outname>.dcd` | binary | Trajectory: coordinates every `nstxout` steps. Open with VMD, MDAnalysis, or mdtraj (load alongside the `.psf`). | `DCDReporter` |
| `<outname>.log` | text | State log: step, time, energies, temperature, speed, ETA — every `nstlog` steps. Fixed-width and machine-parsable. | `topoReporter` |
| `<outname>.psf` | text | Topology of the CA model (atoms, masses, charges, bonds). Required to load the `.dcd` in analysis tools. | ParmEd dump in `build_system` |
| `<outname>.chk` | binary | Checkpoint: full dynamical state (positions **and** velocities), every `nstchk` steps. Used to restart. | `CheckpointReporter` |
| `<outname>_final.pdb` | text | Last conformation (CA PDB). Reuse as `init_position` to seed a follow-up run. | `finalize_simulation` |
| `<pdb_prefix>_CA.pdb` | text | Native structure coarse-grained to alpha carbons, in the same bead order as the `.dcd` — use it as the RMSD/alignment reference. | `build_system` |
| `<outname>_runinfo.log` | text (INI) | Run provenance: package versions, hardware, GPU, timing, coordinate/velocity sources. | `topo.utils.runinfo` |

Sources: [outputs.rst](docs/usage/outputs.rst#L13-L40), [engine.py](topo/engine.py#L76-L89), [engine.py](topo/engine.py#L213-L265), [engine.py](topo/engine.py#L268-L284)

**Conditional files** appear only for specific settings:

| File | When written | Why |
|------|--------------|-----|
| `<outname>_multi.psf` | `n_copies > 1` | Combined multi-chain topology matching the multi-copy `.dcd` (the plain `.psf` stays single-chain). |
| `<outname>_quench.dcd` / `.log` | `anneal = yes` | Quench-phase trajectory and log, kept separate from production so the hot phase never contaminates your production ensemble. |
| `<pdb_prefix>_stride.dat` | first model build | Cached STRIDE hydrogen-bond output, written next to the input PDB (not in the run folder); reused automatically later, delete to force regeneration. |

Sources: [outputs.rst](docs/usage/outputs.rst#L42-L53), [engine.py](topo/engine.py#L91-L93), [mdrun.py](topo/mdrun/mdrun.py#L86-L107)

> [!TIP]
> The checkpoint stores the *full dynamical state* — positions and velocities — not just coordinates. That is why a restarted run continues exactly where it left off, and why reporters are attached with `append=True` on restart: the `.log` and `.dcd` are appended to, never truncated, so a multi-stage run stays one continuous record.

## The State Log Format (`.log`)

The `.log` is written by `topoReporter`, a subclass of OpenMM's `StateDataReporter` tuned for readability and easy parsing. Compared with the stock reporter it adds two formatting controls: `precision` (floating-point columns get a fixed number of decimals instead of full `repr` precision) and `width` (every column is padded to a fixed width, `max(len(header), width)`, so columns line up even when a header is long). The header is written as a `#` comment line and columns are separated by **two spaces** — aligned to the human eye yet still machine-parsable:

```text
#         Step       Time (ps)   Potential Energy (kJ/mole)   Kinetic Energy (kJ/mole)   ...   Temperature (K)   Speed (ns/day)   Time Remaining
          1000           15.0                   -1234.5678                    312.4567   ...          301.2345         123.4567       0:01:23
          2000           30.0                   -1241.0021                    305.1180   ...          299.8765         124.0012       0:01:10
```

Default columns: step, time (ps), potential energy, kinetic energy, total energy, temperature, speed (ns/day), and estimated time remaining; energies are in kJ/mol. Optionally, passing a TOPO system object (`sbmObject`) appends one energy column per force group — useful for seeing which term of the force field dominates.

The reporter behavior is controlled by four md.ini settings:

| Setting | Default | Effect |
|---------|---------|--------|
| `nstlog` | — | Steps between log lines. |
| `nstxout` | — | Steps between trajectory frames (also the default for `nstchk`). |
| `nstchk` | `nstxout` | Steps between checkpoints; independent of the trajectory frequency. |
| `log_precision` | `4` | Decimals for float columns; `None` gives OpenMM's full `repr` precision. |
| `log_width` | `14` | Minimum column width for alignment; `None` disables fixed-width padding. |

Sources: [topo_reporter.py](topo/reporter/topo_reporter.py#L13-L55), [topo_reporter.py](topo/reporter/topo_reporter.py#L75-L120), [outputs.rst](docs/usage/outputs.rst#L62-L89), [engine.py](topo/engine.py#L246-L265)

### Parsing the Log in Python

Don't split log lines on single whitespace — multi-word headers like `Potential Energy (kJ/mole)` would break. Use the companion reader instead: it splits the header on runs of two-or-more spaces, respects the fixed-width layout, and returns a `{column_name: [values...]}` dict with numeric columns as floats and the rest as strings:

```python
import numpy as np
from topo.reporter.topo_reporter import readOpenMMReporterFile

data = readOpenMMReporterFile("traj/traj.log")
step = np.array(data["Step"])
pe   = np.array(data["Potential Energy (kJ/mole)"])
temp = np.array(data["Temperature (K)"])
print("mean T:", round(temp.mean(), 1), "K")
```

This is the recommended way to plot energy or temperature vs. time, and your quickest health check: a healthy run holds temperature near `ref_t` with non-exploding potential energy.

Sources: [topo_reporter.py](topo/reporter/topo_reporter.py#L151-L179), [outputs.rst](docs/usage/outputs.rst#L91-L111)

## The Run-Provenance Record (`_runinfo.log`)

`<outname>_runinfo.log` is an INI-like side channel written by `topo.utils.runinfo`. It **does not affect the simulation** — it only records *how* and *where* a run was produced, which matters for reproducibility and for debugging performance differences between machines. The file is a banner plus aligned `key : value` sections, written in a deliberate order: everything except the final section is flushed **before** the run starts, so even a crashed run leaves a "what was attempted" record behind.

| Section | Written | Contents |
|---------|---------|----------|
| `[run]` | before the run | Start timestamp, restart flag, steps planned, control-file and checkpoint paths, initial coordinate and velocity sources (checkpoint vs. `init_position` vs. `pdb_file`, Boltzmann velocities at `ref_t`). |
| `[software]` | before the run | Python, NumPy, ParmEd, OpenMM versions. |
| `[hardware]` | before the run | Hostname, OS, CPU count, requested threads, selected OpenMM platform (plus an accelerator summary line on GPU runs). |
| `[gpu]` | GPU runs only | CUDA device name, driver/runtime versions, precision, and a best-effort `nvidia-smi` snapshot. Every lookup degrades gracefully to "not available" rather than raising. |
| `[result]` | appended at the end | Status, wall-clock elapsed time, final step count, simulated time, and the path to the final structure. |

Keep this file with your trajectory: it answers "what exactly did I run, on what hardware, from which coordinates?" long after the job is gone. (The CSP synthesis runner reuses the same module in *folded* mode — one shared file with a labeled section per synthesis stage.)

Sources: [runinfo.py](topo/utils/runinfo.py#L1-L27), [runinfo.py](topo/utils/runinfo.py#L54-L109), [runinfo.py](topo/utils/runinfo.py#L204-L240), [runinfo.py](topo/utils/runinfo.py#L243-L276), [engine.py](topo/engine.py#L185-L204)

## Loading a Trajectory for Analysis

The `.psf` + `.dcd` pair is designed for MDAnalysis (or mdtraj/VMD). A multi-copy run loads the combined `_multi.psf` topology instead; to align against the native state, load the CA-resolution native structure (same bead order as the `.dcd`) as the reference:

```python
import MDAnalysis as mda
u = mda.Universe("traj/traj.psf", "traj/traj.dcd")     # single chain
print(u.atoms.n_atoms, "CA beads,", len(u.trajectory), "frames")

# multi-copy run: use the combined topology
u_multi = mda.Universe("traj/traj_multi.psf", "traj/traj.dcd")
```

```python
from MDAnalysis.analysis import align, rms
ref = mda.Universe("traj/P0CX28_clean_CA.pdb")          # native, CA resolution
u   = mda.Universe("traj/traj.psf", "traj/traj.dcd")
R = rms.RMSD(u, ref, select="name CA").run()            # RMSD vs. native per frame
```

From there, compute radius of gyration or the native-contact score *Q*. For multi-copy runs, split the combined DCD into per-copy trajectories first with `topo.split_chains`.

Sources: [outputs.rst](docs/usage/outputs.rst#L135-L163), [tutorials/A3_restart_and_outputs/README.md](tutorials/A3_restart_and_outputs/README.md#L91-L97)

## Putting It Together: A Run's Lifecycle in Files

```mermaid
flowchart TD
    S["Start run"] --> W1[".psf + native CA .pdb written<br/>(build time)"]
    W1 --> W2["_runinfo.log: run/software/hardware/gpu sections<br/>(crash-safe: exists before stepping)"]
    W2 --> R{"Every nstlog / nstxout / nstchk steps"}
    R --> L[".log appended (fixed-width state log)"]
    R --> D[".dcd frame appended"]
    R --> K[".chk overwritten with full state"]
    K --> X{"Run interrupted?"}
    X -- "yes" --> RS["Restart: load .chk,<br/>append to .log/.dcd —<br/>one continuous record"]
    RS --> F
    X -- "no" --> F["Finalize: save .chk,<br/>write _final.pdb,<br/>append [result] to _runinfo.log"]
    F --> A["Analyze: MDAnalysis on .psf+.dcd,<br/>parse .log with readOpenMMReporterFile"]
```

![P0CX28 continued trajectory](https://github.com/vuqv/topo/blob/main/tutorials/A3_restart_and_outputs/img/process.gif?raw=true)

*The practical result of the append-on-restart design: stage 1 (0→5 000 steps) continued from the checkpoint to 10 000 steps reads back as one unbroken trajectory. Tutorial A.3 walks through this two-stage run end-to-end.*

Sources: [engine.py](topo/engine.py#L213-L265), [tutorials/A3_restart_and_outputs/README.md](tutorials/A3_restart_and_outputs/README.md#L27-L44)

> [!TIP]
> The two-space column separator is the machine-parsing *contract* of the `.log`. It is what lets `readOpenMMReporterFile` keep multi-word headers intact while splitting data rows on plain whitespace — so if you ever write your own parser, split the header on `\s{2,}` and the rows on `\s+`, exactly as the reader does.

## Where to Go Next

This page is your map of what lands on disk. The natural next steps, depending on your goal:

- **Continue a run or recover an interrupted job** → [Restart & Checkpointing](12-restart-and-checkpointing), hands-on in Tutorial A.3 ([Tutorial Roadmap](4-tutorial-roadmap)).
- **Tune how often and how precisely outputs are written** → the full control-file reference in [md.ini Configuration Reference](11-md-ini-configuration-reference).
- **Analyze what you produced** → fold-state and stability metrics in [Native Contact Q Analysis](25-native-contact-q-analysis), chirality checks in [Mirror & Chirality Detection](26-mirror-and-chirality-detection), or [Quick Start](2-quick-start) if you haven't run your first simulation yet.