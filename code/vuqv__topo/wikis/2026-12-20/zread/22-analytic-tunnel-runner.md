

The **Analytic Tunnel Runner** (`topo.csp.cylinder`) grows a protein co-translationally through a *pure boundary condition* instead of a simulated ribosome: a cylindrical bore of radius `r` drilled through an infinite wall ("a hole in an infinite wall"). It is a parallel module to the explicit coarse-grained ribosome runner — same O'Brien codon kinetics, same shared MD machinery — but with no ribosome beads, no tRNA tether, and no A→P translocation, so **each residue is a single MD segment**. The result is a fast, jam-free synthesis engine in which the nascent chain extrudes N-terminus-first through the bore and folds co-translationally once it clears the exit. This page covers the confinement force, the single-segment timing model, the run loop, configuration, resume semantics, and visualization; the companion tutorial lives at `tutorials/B1_translation_cylinder/`.

![Full protein synthesis and ejection through the analytic tunnel](https://github.com/vuqv/topo/blob/main/tutorials/B1_translation_cylinder/img/process.gif?raw=true)

Sources: [cylinder.py](topo/csp/cylinder.py#L1-L28), [B1 README](tutorials/B1_translation_cylinder/README.md#L1-L15), [pyproject.toml](pyproject.toml#L38-L40)

## Position in the Synthesis Stack

The module is deliberately structured as a *thin delta* over tested infrastructure. `topo.csp.core` is a library of per-length MD building blocks (build-once-subset contacts, coordinate seeding, restraint, minimize/run/finalize) with no CLI of its own; both high-level runners consume it. The explicit runner (`topo.csp.protocol`, CLI `topo-csp`) calls `run_length` three times per residue — once per elongation sub-stage — against rigid ribosome scenery. The cylinder runner swaps only two things: the confinement (an analytic force instead of ribosome beads + a planar tunnel wall) and the timing (one segment per residue instead of three). The timing maths itself is shared verbatim from `topo.csp.kinetics`, and persistence/resume comes from `topo.csp.resume`. The package exposes the runner as the `topo-cylinder` console command (`topo-cylinder = "topo.csp.cylinder:cylinder"`) plus `python -m topo.csp.cylinder -f cylinder.ini`.

```mermaid
graph TD
    K["topo.csp.kinetics<br/>codon tables · FPT sampling · s → steps"]
    CORE["topo.csp.core<br/>precompute_contacts · build_length_model<br/>cold_start_positions · add_cterm_restraint"]
    PROTO["topo.csp.protocol<br/>topo-csp · 3 sub-stages / residue<br/>+ ribosome beads · tRNA tether"]
    CYL["topo.csp.cylinder<br/>topo-cylinder · 1 segment / residue<br/>+ analytic tunnel force"]
    RES["topo.csp.resume<br/>dwell_times.dat · progress.log"]
    ENG["topo.engine<br/>setup · reporters · finalize"]

    K --> PROTO
    K --> CYL
    CORE --> PROTO
    CORE --> CYL
    RES --> CYL
    RES --> PROTO
    ENG --> CORE
```

Sources: [cylinder.py](topo/csp/cylinder.py#L28-L55), [core.py](topo/csp/core.py#L1-L30), [pyproject.toml](pyproject.toml#L23-L42), [README.md](topo/csp/README.md#L31-L42)

## The Physics of Confinement: A Hole in an Infinite Wall

The entire ribosome is expressed as one `CustomExternalForce` over every nascent bead, implemented in `add_tunnel_cylinder`. A bead is penalised by its penetration depth into the forbidden solid region **S** — everything outside the bore up to the exit face, plus the closed PTC end:

```
S   = { x < x_exit AND d > r } ∪ { x < x_lo },   d = |(y,z) − (y0,z0)|
U   = ktun·max(0, pen)²  +  ktun·min(0, x − x_lo)²
pen = (rounded) min( x_exit − x , d − r )        # 0 outside S; > 0 inside S
```

A bead escapes S via whichever face is nearer: the bore wall (`d − r`) gives a radial inward push that keeps the in-tunnel chain extended, while the exit face (`x_exit − x`) gives a +x push, so a cytosol bead can only re-enter the tunnel *through* the bore, never off-axis. The 90° inner corner at the mouth `(x_exit, r)` is rounded by a fillet of radius `rho` (`pround = rho − sqrt((rho−qx)² + (rho−qd)²)` selected via `step` functions), making the potential continuous — and therefore the MD stable. Geometry is fully determined by six numbers in `CylinderParams`:

| parameter | INI key | default | meaning |
|-----------|---------|---------|---------|
| `tunnel_radius_nm` | `tunnel_radius` | `0.9` nm | bore radius (~3 CG beads wide) |
| `tunnel_length_nm` | `tunnel_length` | `10.0` nm | bore length; `x_exit = x_lo + length` |
| `tunnel_x_lo_nm` | `tunnel_x_lo` | `0.0` nm | closed PTC end |
| `tunnel_center_nm` | `tunnel_center` | `(0, 0)` nm | tunnel axis `(y0, z0)`; axis = X |
| `tunnel_k` | `tunnel_k` | `8368` kJ/mol/nm² | wall stiffness (= 20 kcal/mol/Å²) |
| `tunnel_mouth_round_nm` | `tunnel_mouth_round` | `0.2` nm | mouth-corner fillet radius |

Sources: [cylinder.py](topo/csp/cylinder.py#L56-L125), [cylinder.py](topo/csp/cylinder.py#L127-L144), [cylinder_synthesis.md](docs/usage/cylinder_synthesis.md#L47-L82)

> [!TIP]
> The wall-stiffness global parameter is deliberately named `ktun` rather than `k`: OpenMM shares global parameters *by name* across all forces and rejects conflicting default values, so a generic `k` would collide with the C-terminus position restraint's own `k` global in the same system.

## Single-Segment Timing: Same Kinetics, No Translocation

Each residue's MD length still comes from its codon: `topo.csp.kinetics` reads the mRNA codons, maps them through a per-codon mean-time table to intrinsic first-passage times, draws each dwell from an exponential distribution about that mean (seeded RNG), and compresses seconds → integration steps via `scale_factor` and `dt`. The cylinder driver draws this schedule **once up front**, persists it as the immutable `dwell_times.dat` plan (with codon, sampled dwell in seconds, and step count per residue), and prints the exact total planned step count before the first MD step. The single difference from the explicit protocol is arithmetic, not physics: the whole codon dwell is one segment rather than a three-way split — there is no A→P translocation to model, so the stage-partition keys are inert.

| aspect | Explicit runner (`topo-csp`) | Analytic tunnel (`topo-cylinder`) |
|--------|------------------------------|-----------------------------------|
| Ribosome representation | Rigid mass-0 CG beads (PDB scenery) | Analytic cylindrical bore (force only) |
| MD segments per residue | 3 (peptidyl transfer / translocation / tRNA wait) | 1 (whole codon dwell) |
| C-terminus control | Restraint switching A-anchor → P-anchor | Fixed harmonic restraint at PTC `(x_lo, y0, z0)` |
| tRNA tether | Forced off (restraint path) | Never exists |
| Ribosome electrostatics & EV | Debye–Hückel + per-residue surface | Absent (smooth fixed-radius wall) |
| `ribosome_traffic` / `initiation_rate` correction | Applied to intrinsic times | Accepted in INI but silently ignored |
| `time_stage_1` / `time_stage_2` | Partition the codon dwell | Inert (no effect on the total) |

The C-terminus is held on the tunnel axis at the PTC with stiffness `restraint_k` (default 83680 kJ/mol/nm²). Each *new* residue is seeded not at the restraint point but one equilibrium peptide bond (`CG_BOND_LENGTH_NM = 0.381` nm) deeper toward the closed PTC end — `seed_point = cterm_seed − 0.381 · TUNNEL_AXIS` — so the new L-1↔L bond starts at its equilibrium length rather than collapsed onto the previous C-terminus; the restraint plus the closed-end wall then lift it onto the PTC while the older chain ratchets outward. This is the analytic-tunnel analogue of the explicit protocol's A/P-site offset, and it is what lets a rigid `AllBonds` constraint build stay stable.

Sources: [cylinder.py](topo/csp/cylinder.py#L339-L351), [cylinder.py](topo/csp/cylinder.py#L423-L441), [kinetics.py](topo/csp/kinetics.py#L1-L28), [core.py](topo/csp/core.py#L63-L71), [cylinder_synthesis.md](docs/usage/cylinder_synthesis.md#L84-L105)

## Anatomy of a Run

`run_cylinder_synthesis` executes a four-phase lifecycle. First, geometry is derived deterministically from the params (no expensive solve to persist) and the full native structure gets its one-time contact precompute (`precompute_contacts` — STRIDE/heavy-atom analysis never re-runs per length). Second, the schedule decision: a fresh start draws and persists the plan; a resume re-reads it verbatim so the interrupted run continues with a *kinetically identical* schedule. Third, the main loop runs one MD segment per residue via `run_length`, which builds the length-L nascent-only System (injecting the precomputed L×L contact subset), seeds coordinates (cold start lays residues extended along +x from the PTC; later lengths stack the previous `traj_final.pdb` under the new residue), attaches the restraint + tunnel force, and delegates minimize/run/finalize to `topo.engine`. Fourth, the optional post-synthesis phases reuse the same `run_length` with tailored arguments.

```mermaid
flowchart TD
    A[Read cylinder.ini<br/>read_cylinder_config] --> B{resume policy<br/>auto / yes / no}
    B -->|fresh| C[Draw schedule from seeded RNG<br/>write dwell_times.dat + progress.log]
    B -->|resume| D[Re-read schedule verbatim<br/>verify traj_final.pdb per length<br/>drop in-flight residue]
    C --> E["Loop L = L0 .. L_max<br/>run_length: build → seed → restrain<br/>→ add_tunnel_cylinder → minimize → step"]
    D --> E
    E --> F{stall_steps > 0?}
    F -->|yes| G["stall/ : hold at PTC<br/>restraint ON"]
    F -->|no| H{ejection_steps > 0?}
    G --> H
    H -->|yes| I["ejection/ : free run<br/>restraint OFF, tunnel stays ON<br/>only exit is +x through the bore"]
    H -->|no| J[Done]
    I --> J
```

Two details distinguish the post-synthesis phases. **Stall** keeps the C-terminus restraint ON — mimicking ribosome stalling at the PTC — while **ejection** releases it so the finished protein diffuses free; the tunnel force remains active during both, so the only escape route is the +x exit. Ejection has an explicit opt-in continuation: `restart = yes` extends a prior ejection from its checkpoint toward the *cumulative* `ejection_steps` target (a stale checkpoint can never be continued after a fresh synthesis, because `do_resume` gates the restart), whereas the default re-runs the whole free run from step 0.

Output layout is one folder per length plus phase folders and the two bookkeeping files:

```text
<outdir>/
├── L_<L>/                  # per residue: traj.dcd, traj_final.pdb, traj.log,
│                           # seed.pdb, native_1_<L>.pdb, traj.psf
├── stall/                  # optional post-synthesis hold (restraint ON)
├── ejection/               # optional post-synthesis free run (restraint OFF)
├── dwell_times.dat         # immutable per-residue schedule (the plan)
└── progress.log            # append-only L_XXX / stall / ejection RUNNING·DONE status
```

Sources: [cylinder.py](topo/csp/cylinder.py#L311-L400), [cylinder.py](topo/csp/cylinder.py#L455-L560), [cylinder.py](topo/csp/cylinder.py#L157-L299), [cylinder_synthesis.md](docs/usage/cylinder_synthesis.md#L141-L172)

## Configuring `cylinder.ini`

A flat `key = value` list under one `[OPTIONS]` section, parsed by `read_cylinder_config` into a `CylinderConfig`. Required: `pdb_file` and `domain_def` (the contact-nscale definition), plus `mrna` and a `codon_times` *table path* unless `codon_times` is a positive number of seconds (uniform timing). Notably, there is **no `ribosome` key** — a value that would be meaningless here, since the tunnel geometry comes entirely from the `tunnel_*` keys. Reserved mRNA keywords `fastest` / `slowest` / `median` auto-generate a synonymous-codon mRNA (fastest/slowest/median-dwell codon per residue) next to the PDB via `topo.csp.synth_mrna`; retired keys (`trans_times`, `uniform_ta`, `uniform_mfpt`) raise errors pointing at the single `codon_times` key. A table filename must not be a bare number, because a numeric value is always interpreted as a uniform time in seconds.

| key group | keys | notes |
|-----------|------|-------|
| inputs | `pdb_file`, `domain_def`, `stride_output_file`, `outdir`, `L0`, `L_max` | `L_max` blank → full residue count; precomputed STRIDE skips running the binary |
| kinetics (shared with CSP) | `mrna`, `codon_times`, `scale_factor`, `time_stage_1/2`, `random_seed`, `max_steps_per_stage`, `min_steps_per_stage` | `time_stage_1/2` accepted but inert; `*_steps_per_stage` clamps are demo/testing tools |
| integrator / MD | `dt`, `ref_t`, `tau_t`, `nstout`, `device`, `ppn`, `constraints`, `restraint_k`, `minimize` | `constraints` `None` (flexible) or `AllBonds` (rigid) both supported |
| tunnel geometry (cylinder-only) | `tunnel_radius`, `tunnel_length`, `tunnel_x_lo`, `tunnel_center` (`"y0,z0"`), `tunnel_k`, `tunnel_mouth_round` | define the analytic bore; no structure input |
| post-synthesis | `stall_steps`, `ejection_steps`, `resume`, `restart` | run in order stall → ejection; `restart` governs ejection checkpoint continuation |

The CLI wraps the config with three overrides: `-o/--outdir`, `--device CPU|GPU`, and `--no-resume`/`--fresh` (forces `resume = no`, ignoring any interrupted run). Units are OpenMM defaults — nm, ps, kJ/mol, K — with in-vivo dwell times in seconds.

Sources: [cylinder.py](topo/csp/cylinder.py#L585-L665), [cylinder.py](topo/csp/cylinder.py#L712-L755), [cylinder.py](topo/csp/cylinder.py#L847-L905), [kinetics.py](topo/csp/kinetics.py#L36-L100)

## Resume & Movie

Resume is residue-granular and schedule-faithful. Re-invoking `topo-cylinder` on an interrupted `outdir` (default `resume = auto`) re-reads `dwell_times.dat` — no RNG redraw — verifies every prior length's `traj_final.pdb` exists on disk (a missing one aborts with an actionable message rather than leaving a silent hole), drops the at-most-one in-flight residue, and reloads the seed conformation from the last completed length. `resume = yes` requires a resumable run or exits; `resume = no` always starts fresh. The guarantee is the kinetic schedule plus conformational continuity — not bit-reproducible micro-trajectories (the thermostat RNG is unseeded). Extending `L_max` is a fresh run, since the schedule is fixed at first launch.

Because the tunnel is a pure force with no beads to render, visualization has to *draw* the geometry it enforced. `tunnel_tcl(config_file)` parses the same `cylinder.ini` that drove the run and emits a self-contained VMD `graphics` snippet — a transparent blue bore tube, a red filled disk for the closed PTC cap, and a translucent grey annulus for the infinite exit-face wall (hole = bore), converted nm → Å to match the stitched trajectory. It is wired into the movie pipeline by the `--tunnel` flag and consumed either way:

```bash
cd tutorials/B1_translation_cylinder
topo-cylinder -f cylinder.ini                 # -> synth_out/
topo-csp-movie -o synth_out --tunnel cylinder.ini
cd synth_out && vmd -e movie.tcl              # run from synth_out/ so files resolve
# equivalent in-folder wrapper:
python make_movie_cylinder.py -o synth_out -f cylinder.ini
```

Sources: [cylinder.py](topo/csp/cylinder.py#L399-L448), [cylinder.py](topo/csp/cylinder.py#L787-L845), [B1 README](tutorials/B1_translation_cylinder/README.md#L82-L111), [cylinder_synthesis.md](docs/usage/cylinder_synthesis.md#L164-L172)

## Physical Scope & When to Use It

The bore reproduces **geometric confinement only**, and the documentation is explicit about what that omits relative to the explicit-bead model. There is no ribosome↔nascent electrostatics — the real exit tunnel is strongly electronegative, and that Debye–Hückel field is entirely absent. There is no per-residue excluded-volume surface: no constriction site, no vestibule, no curvature — whereas the *E. coli* tunnel is curved, ~8 nm long, and varies ~0.5–1 nm in radius. And there is no A→P translocation: the C-terminus stays restrained at the PTC rather than migrating one register per residue. Consequently the two runners are comparable only in the *mean* per-residue dwell time, not in confinement chemistry — folding observables (folding order, Q-vs-length, radius of gyration) should not be compared across models without accounting for the missing terms.

| | choose `topo-cylinder` | choose `topo-csp` |
|---|---|---|
| exploration speed | ✔ fast, never jams on bead clashes | slower (beads + 3× segments) |
| tunnel-wall charge effects | ✘ absent | ✔ rRNA phosphate electrostatics |
| tunnel shape (constriction / vestibule / curvature) | ✘ straight uniform bore | ✔ per-residue surface |
| translocation-coupled forces | ✘ fixed PTC restraint | ✔ A→P anchor switch |
| geometry–kinetics studies of co-translational folding | ✔ first tool | ✔ |

The runnable reference is Tutorial B.1: the 106-residue P0CX28 grown through the default tunnel (r = 0.9 nm, length 10 nm, `tunnel_k` 8368), with per-codon timing from the *E. coli* 310 K dwell table, demo clamps capping each residue at 2000 steps (delete for production), and a 300 000-step ejection long enough for the protein to clear the bore and fold in the cytosol.

Sources: [cylinder_synthesis.md](docs/usage/cylinder_synthesis.md#L107-L140), [B1 README](tutorials/B1_translation_cylinder/README.md#L40-L77), [cylinder.ini](tutorials/B1_translation_cylinder/cylinder.ini#L46-L71)

## Where to Go Next

The timing maths (codon → exponential FPT → integration steps, `scale_factor` compression, synonymous-codon mRNA generation) is shared with the explicit protocol and derived in full on the kinetics page: [Codon Kinetics & Timing](20-codon-kinetics-and-timing). The bead-based counterpart — ribosome scenery, tRNA tether, A/P anchor switching, and the three-stage loop — is documented in [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner), with the shared control-file keys in [md.ini Configuration Reference](11-md-ini-configuration-reference) context and prep of ribosome structures and codon tables in [Ribosome Prep & Codon Tables](23-ribosome-prep-and-codon-tables). For extending an interrupted run of *either* runner, see [Restart & Checkpointing](12-restart-and-checkpointing) and the stitching/movie tools in [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools); the physical backdrop of both models is in [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models).
