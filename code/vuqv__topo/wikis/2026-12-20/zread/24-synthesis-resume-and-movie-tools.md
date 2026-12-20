

A production co-translational synthesis run is hours to days of wall time, and its output is not a single trajectory but hundreds of short per-residue segments with different atom counts. This page documents the two tools that make such runs practical: the **resume machinery** (`topo.csp.resume`) that recovers an interrupted synthesis at residue granularity, and the **movie stitcher** (`topo.csp.movie`, exposed as `topo-csp-movie`) that turns the fragmented per-residue output into a single VMD-playable growing-chain animation.

Sources: [resume.py](/topo/csp/resume.py#L1-L32), [movie.py](/topo/csp/movie.py#L1-L33), [pyproject.toml](/pyproject.toml#L27-L44)

## Why These Tools Exist: Two Lifecycle Problems

The synthesis drivers (`topo-csp` for the explicit CG ribosome, `topo-cylinder` for the analytic tunnel) execute `for L in range(L0, L_max+1)` — one folder per nascent length, each synthesizing a full protein one residue at a time. Two consequences follow. First, the run is longer than a typical scheduler slot and exposed to node failure, so it needs crash recovery that does not restart from `L0`. Second, every length `L` folder holds a trajectory with exactly `L` beads, so segments cannot be concatenated directly — a VMD molecule requires a constant atom count.

The design insight, stated in the module docstrings, is that **almost nothing crosses a residue boundary**: the only state carried from residue `L` to `L+1` is the previous residue's final coordinates (already on disk as `traj_final.pdb`) and the pre-drawn kinetic schedule (already on disk as `dwell_times.dat`). Because both artifacts exist for other reasons, resume needs no heavyweight simulation checkpoint — it only needs to record *how far the run got*.

Sources: [resume.py](/topo/csp/resume.py#L1-L32), [movie.py](/topo/csp/movie.py#L1-L9), [synthesis_resume.md](/docs/usage/synthesis_resume.md#L1-L22)

## Architecture: Two Tools, One Output Contract

Both tools are consumers of the same on-disk output contract: `L_<L>/` folders at the output root, plus post-synthesis `stall/` and `ejection/` phases. The resume driver writes and interprets these artifacts during the run; the movie stitcher reads them afterward — including on a resumed run, since it simply reads whatever `L_<L>/` segments are present.

```mermaid
flowchart TB
    subgraph driver["Synthesis driver (topo-csp / topo-cylinder)"]
        RESUME["topo.csp.resume"] -->|"writes once"| PLAN["dwell_times.dat<br/>immutable plan (#PTC header)"]
        RESUME -->|"append + flush"| LOG["progress.log<br/>mutable status (RUNNING/DONE)"]
        RESUME -->|"stage 3 writes"| FINAL["L_&lt;L&gt;/traj_final.pdb<br/>seed conformation"]
    end
    subgraph artifacts["Output root artifacts"]
        PLAN
        LOG
        FINAL
        SEG["L_&lt;L&gt;/traj_s&lt;1,2,3&gt;.dcd<br/>or flat L_&lt;L&gt;/traj.dcd"]
    end
    subgraph movie_tool["Movie stitcher (topo-csp-movie)"]
        DETECT["_is_csp_layout()<br/>auto-detect layout"] --> CORE["stitch_segments()<br/>shared padding core"]
        CORE --> OUT["movie.psf + movie.dcd + movie.tcl"]
        RIBO["--ribosome PDB"] --> OUT
        TUN["--tunnel cylinder.ini"] --> OUT
    end
    FINAL -->|reload as seed| RESUME
    SEG --> DETECT
    PLAN -.->|resume re-reads, never rewrites| RESUME
    LOG -.->|resume replays last status| RESUME
    OUT --> VMD["vmd -e movie.tcl<br/>(run from inside outdir)"]
```

Sources: [resume.py](/topo/csp/resume.py#L49-L86), [movie.py](/topo/csp/movie.py#L64-L58), [synthesis_visualization.md](/docs/usage/synthesis_visualization.md#L14-L44)

## The Resume Mechanism: Residue-Granular Recovery

Resume is built on three small, human-readable artifacts, deliberately avoiding any serialized RNG or OpenMM-level checkpoint for the synthesis loop:

| Artifact | Role | Written | Read |
|---|---|---|---|
| `dwell_times.dat` | The immutable **plan**: per-residue step counts + `#PTC` restraint geometry | Once at fresh start, never rewritten | On every resume |
| `progress.log` | The mutable **status**: `L_XXX RUNNING` / `L_XXX DONE` lines | Appended and flushed per unit | On resume |
| `L_<L>/traj_final.pdb` | The **seed**: previous residue's final coordinates | By stage 3 of each residue | By `load_final_pdb` |

The resume unit is the residue; per-stage resume is intentionally out of scope, and there is no serialized RNG state anywhere — the schedule file *is* the materialized RNG output.

Sources: [resume.py](/topo/csp/resume.py#L1-L32), [synthesis_resume.md](/docs/usage/synthesis_resume.md#L49-L106)

### The immutable plan: `dwell_times.dat`

`write_schedule` is called **once** before the main loop. Beyond the legacy data rows (`L, codon, t_total, t1/t2/t3, steps1/2/3`), it emits a machine-readable `#PTC` header block carrying the optimized PTC restraint geometry — `a_target`, `p_target` (A-/P-site 3-vectors) and the tunnel-wall plane `wall_x` — at full `repr()` float precision, so resume can skip the expensive SLSQP PTC solve entirely. The inverse `read_schedule` reconstructs `(rows, a_target, p_target, wall_x)` and raises `ValueError` if the `#PTC` header is absent, meaning the file is not resume-capable. The cylinder runner has its own simpler variant (`CylSchedRow`: one dwell/steps pair per row, no `#PTC` header) because its tunnel geometry is cheap and deterministic from config.

A key guard is `schedule_covers`, which asserts the persisted schedule spans exactly `L0..L_max` — resuming with a larger `L_max` is rejected with an actionable `SystemExit` ("Extending a run is a fresh run"), since extension would need RNG draws past the materialized schedule.

Sources: [resume.py](/topo/csp/resume.py#L121-L258), [resume.py](/topo/csp/resume.py#L261-L338), [test_resume.py](/tests/csp/test_resume.py#L40-L88)

### The mutable status: `progress.log`

Progress tracking uses a schema-tagged, append-only log (`# csp progress log -- schema 1`). Each unit gets a `RUNNING` line when it starts and a `DONE` line only after all its work is on disk; the short append-and-flush in `append_progress` is effectively atomic on POSIX, making the `DONE` line the crash-safe **commit point**. `read_progress` parses the log into a `Progress` object where last status wins per unit, exposing `last_done_residue` (highest completed `L`) and `running_units` (the in-flight unit at crash time).

```mermaid
flowchart TD
    START["Re-invoke topo-csp on existing outdir"] --> KNOB{"resume knob"}
    KNOB -->|"no / --fresh"| FRESH["Start over: truncate progress.log"]
    KNOB -->|"auto (default)"| EXISTS{"progress.log present?"}
    EXISTS -->|no| FRESH
    EXISTS -->|yes| READ["read_progress()<br/>last status per unit"]
    KNOB -->|"yes"| EXISTS2{"progress.log present?"}
    EXISTS2 -->|no| ERR["Error: not resumable"]
    EXISTS2 -->|yes| READ
    READ --> DROP["drop_running_units():<br/>rmtree the ≤1 RUNNING unit"]
    DROP --> VERIFY["verify_completed_units():<br/>every L0..last_done has traj_final.pdb"]
    VERIFY -->|missing| ABORT["Abort, naming first missing length"]
    VERIFY -->|all present| SEED["load_final_pdb(L_last_done)"]
    SEED --> CONTINUE["Continue at max(DONE)+1,<br/>schedule re-read from dwell_times.dat"]
```

Sources: [resume.py](/topo/csp/resume.py#L344-L418), [resume.py](/topo/csp/resume.py#L421-L486), [synthesis_resume.md](/docs/usage/synthesis_resume.md#L68-L107)

### Guarantees, and the presence guard

The resume contract is precise. **Guaranteed**: the kinetic schedule is identical to an uninterrupted run (the file is byte-identical across interruption), and conformational continuity holds because resume reloads the last `DONE` residue's final structure at 0.001 nm PDB precision — far below the model's thermal noise. **Not guaranteed**: bit-reproducible MD micro-trajectories, because the Langevin thermostat and velocity initialization draw from OpenMM's unseeded platform RNG, and stage 1 re-seeds and re-minimizes every residue regardless. A corollary worth knowing: since the schedule is *loaded* rather than redrawn, a changed `random_seed` on resume cannot corrupt the tail — the RNG is never consulted again.

The **presence guard** (`verify_completed_units`) closes the gap between recorded intent and disk reality: `progress.log` may say `DONE`, but a scratch purge could have deleted the folder. Resume verifies every length `L0..last_done` still has its `traj_final.pdb` and aborts naming the first missing length, rather than silently continuing and leaving a permanent hole in the assembled trajectory.

> [!TIP]
> Resume and restart are deliberately different mechanisms at different levels: `resume =` is driver-level (topo.csp.resume, residue-granular, drops and redoes the interrupted unit), while `restart =` is engine-level (OpenMM checkpoint `traj.chk`, velocity-continuous, used to *extend* the post-synthesis ejection free run by raising `ejection_steps`). Leave `resume = auto` and you get requeue survival for free; reach for `restart = yes` only when the finished chain has not fully left the ribosome.

Sources: [synthesis_resume.md](/docs/usage/synthesis_resume.md#L110-L200), [resume.py](/topo/csp/resume.py#L421-L452), [resume.py](/topo/csp/resume.py#L489-L501)

## The Movie Stitcher: Growing-Chain Playback

`topo.csp.movie` solves the heterogeneous-segment problem with a single core. `stitch_segments` takes an ordered list of `(label, n_atoms, psf, dcd)` tuples, sizes the movie topology to the widest segment (`N = max n_atoms` = final length), and pads every frame up to `N` by parking not-yet-synthesized beads at `SENTINEL_A = 99999.0 Å` — far enough that the VMD selection `x > 9000` isolates them cleanly for per-frame hiding. The result is three files written to the output root: a single `movie.psf`, a back-to-back `movie.dcd`, and a ready-to-run `movie.tcl`.

Notably, the stitch core is crash-tolerant in the same spirit as the resume machinery: a segment whose DCD is unreadable (still being written, or truncated by a crash) is **skipped with a warning** rather than aborting the whole movie, so you can stitch a run mid-flight as a quick check.

Sources: [movie.py](/topo/csp/movie.py#L44-L191), [synthesis_visualization.md](/docs/usage/synthesis_visualization.md#L19-L45)

### Two layouts, one core, auto-detection

The stitcher handles both runners' output layouts through thin discovery wrappers around the shared core:

| | CSP 3-stage layout | Flat per-length layout |
|---|---|---|
| Runner | `topo-csp` (explicit ribosome) | `topo-cylinder` (analytic tunnel) |
| Per-residue files | `traj_s<1,2,3>.dcd` + shared `traj.psf` | single `traj.dcd` + `traj.psf` |
| Discovery | `find_stage_segments` | `find_lengths` + `find_post` |
| Stitcher | `stitch_movie` | `stitch_length_movie` |
| Playback | grows **stage by stage** (A-site arrival → settle → translocate) | one segment per length |
| Post phases | `stall/`, `ejection/` appended | `stall/`, `ejection/` appended |

The CLI (`main`) auto-detects: if any `L_*/traj_s*.dcd` exists (`_is_csp_layout`) it stitches per-stage, otherwise per-length. Both layouts share a subtle robustness path in `_pick_traj`: a coarse `nstout` can leave a stage's DCD **empty** (0 bytes, headerless), so the stitcher prefers a non-empty `.dcd`, falls back to the runner-always-written `<outname>_final.pdb` snapshot (for stage 3 / post phases), and quietly drops 0-byte DCDs that would otherwise raise premature-EOF errors in the reader.

Sources: [movie.py](/topo/csp/movie.py#L287-L398), [movie.py](/topo/csp/movie.py#L454-L582), [movie.py](/topo/csp/movie.py#L585-L669), [test_movie_layout.py](/tests/csp/test_movie_layout.py#L24-L74)

### The generated VMD script and scenery overlays

`_write_tcl` emits a script that loads the movie by **basename** (so it must be launched from inside the output directory: `cd <outdir> && vmd -e movie.tcl`), renders beads as `VDW 1.5` colored by residue ID (a growing gradient) plus a licorice backbone trace, and — for the default `sentinel` parking — re-evaluates the `not (x > 9000)` hiding selection each frame via `selupdate`. It fits the camera to the last frame (where nothing is parked, so the sentinel never zooms the view out), rewinds, and sets orthographic projection on a white background.

Model-specific scenery is added with one flag: `--tunnel cylinder.ini` appends the analytic exit tunnel (bore tube, red PTC cap, grey exit-wall annulus) drawn to match the forces the chain actually felt, while `--ribosome ribosome_trunc.pdb` copies the truncated CG ribosome next to the movie and loads it as a separate, static translucent bead cloud the chain grows through.

> [!TIP]
> The most common failure mode is documented in both the docs and the generated script header: running `vmd -e <outdir>/movie.tcl` *from the parent folder* loads the scenery but fails to find the trajectory, because the script loads `movie.psf`/`movie.dcd` by basename. Always `cd` into the output directory first.

Sources: [movie.py](/topo/csp/movie.py#L194-L284), [synthesis_visualization.md](/docs/usage/synthesis_visualization.md#L35-L79)

## CLI & API Reference

The console entry points registered for this page's tools, alongside the runners they serve:

| Command | Entry point | Purpose |
|---|---|---|
| `topo-csp -f csp.ini` | `topo.csp.protocol:csp` | Explicit CG-ribosome runner (resumable) |
| `topo-cylinder -f cylinder.ini` | `topo.csp.cylinder:cylinder` | Analytic-tunnel runner (resumable) |
| `topo-csp-movie -o synth_out` | `topo.csp.movie:main` | Stitch trajectories into a VMD movie |

Sources: [pyproject.toml](/pyproject.toml#L27-L44)

`topo-csp-movie` arguments and the resume knobs they interact with:

| Option | Default | Effect |
|---|---|---|
| `-o / --out-root` | required | Synthesis run output root containing `L_<L>/` folders |
| `--prefix` | `movie` | Basename for `{psf,dcd,tcl}` outputs |
| `--park` | `sentinel` | `sentinel` parks future beads far away (hidden per frame); `cterm` stacks them on the C-terminus (no hiding, small bead cluster) |
| `--outname` | `traj` | Must match the per-segment basename the runner used |
| `--ribosome` | None | Static CG ribosome PDB overlay (explicit-ribosome runs) |
| `--tunnel` + `--wall-outer` | None | Draw the analytic exit tunnel from `cylinder.ini` (cylinder runs; default wall radius = bore + 3 nm) |

Resume-side configuration (in `csp.ini` / `cylinder.ini`): `resume = auto|yes|no` (default `auto`: resume iff `progress.log` exists; CLI overrides `--no-resume` / `--fresh`) and `restart = no|yes` (default `no`: opt-in OpenMM-checkpoint continuation of the ejection phase).

Sources: [movie.py](/topo/csp/movie.py#L606-L669), [synthesis_resume.md](/docs/usage/synthesis_resume.md#L26-L47), [synthesis_visualization.md](/docs/usage/synthesis_visualization.md#L81-L92)

## Verification: What the Tests Pin Down

Both toolchains have fast, MD-free unit suites that guard their contracts. `tests/csp/test_resume.py` verifies the schedule round-trip (step counts exact as ints, PTC geometry full float `repr` precision), that `wall_x = None` round-trips as `None` not `0.0`, that a legacy table without a `#PTC` header is rejected, plus the progress-log parse, presence guard, RUNNING-drop, and schedule-coverage logic. `tests/csp/test_movie_layout.py` builds synthetic `L_<L>/` trees with marker files and asserts layout detection, consolidated segment ordering (`L=1 s1, s2, s3, L=2 s1, ...`), the stage-3 fallback to `traj_final.pdb`, quiet skipping of 0-byte DCDs, and that a residue without a shared `traj.psf` is skipped entirely.

Sources: [test_resume.py](/tests/csp/test_resume.py#L1-L13), [test_resume.py](/tests/csp/test_resume.py#L40-L100), [test_movie_layout.py](/tests/csp/test_movie_layout.py#L1-L21)

## Next Steps

For the physics and full option reference behind the runners these tools serve, see [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models), [Codon Kinetics & Timing](20-codon-kinetics-and-timing), [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner), and [Analytic Tunnel Runner](22-analytic-tunnel-runner). For preparing the ribosome PDB and codon tables consumed by `--ribosome`, see [Ribosome Prep & Codon Tables](23-ribosome-prep-and-codon-tables); for step-by-step walkthroughs of both synthesis workflows, see the tutorials [B1 Translation Cylinder](4-tutorial-roadmap) and [B2 Ribosome Synthesis](4-tutorial-roadmap).