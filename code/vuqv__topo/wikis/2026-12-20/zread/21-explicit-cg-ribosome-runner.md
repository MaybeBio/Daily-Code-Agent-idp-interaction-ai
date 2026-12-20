

This page is the implementation-level deep dive into **`topo-csp`** — the Continuous Synthesis Protocol (CSP) runner that grows a nascent protein **residue by residue, codon by codon, on an explicit coarse-grained ribosome**. It covers the runner's outer loop (`topo.csp.protocol`), the per-length MD engine it drives (`topo.csp.core.run_length`), and the rigid-ribosome scenery module (`topo.csp.ribosome`) that supplies the ~4,600-bead truncated 50S + tRNA model, the PTC anchors, the tRNA tether, the tunnel wall, and the optional flexible exit-loop. Codon *timing* details are delegated to [Codon Kinetics & Timing](20-codon-kinetics-and-timing); how the ribosome PDB itself is produced is covered in [Ribosome Prep & Codon Tables](23-ribosome-prep-and-codon-tables); the cylinder-replacement variant is [Analytic Tunnel Runner](22-analytic-tunnel-runner).

![residue-by-residue synthesis of 4c5c](https://github.com/vuqv/topo/blob/main/tutorials/B2_ribosome_synthesis/4c5c/img/process.gif?raw=true)
*Synthesis on the ribosome: the chain (coloured beads) grows through TOPO's coarse-grained ribosome (translucent grey); already-emerged N-terminal residues fold while the C-terminus is still being added inside.*

## Architecture: A Thin Loop Over a Reusable Engine

CSP is deliberately a **thin outer loop**. The per-length MD work — building the length-`L` model, seeding coordinates, restraints, running one stage under the stability guard, build-once-subset contacts — lives in the shared low-level engine `topo.csp.core` (`run_length`, `RunParams`); the rigid-ribosome scenery and tunnel wall live in `topo.csp.ribosome`; the codon-to-step timing lives in `topo.csp.kinetics`. The protocol module adds only the kinetics and the **three-`run_length`-calls-per-residue loop**. Nothing about the force field or OpenMM plumbing is re-implemented at the runner level. This same engine is reused by the analytic-tunnel runner, which is the only architectural difference between the two synthesis models.

```mermaid
flowchart TB
    INI["csp.ini"] --> CLI["topo-csp CLI<br/>(topo.csp.__main__)"]
    CLI --> PROT["protocol.run_continuous_synthesis<br/>(thin outer loop)"]
    KIN["kinetics<br/>codon &rarr; steps (pure Python)"] --> PROT
    RES["resume<br/>schedule + progress log"] <--> PROT
    PROT -->|"3 &times; per residue"| RUNLEN["core.run_length<br/>build / seed / restrain / minimize / run"]
    RUNLEN --> RIBO["ribosome module<br/>load_ribosome &middot; append_ribosome<br/>add_trna_tether &middot; add_tunnel_wall"]
    RIBO --> SYS["OpenMM System<br/>(nascent + mass-0 scenery)"]
    RUNLEN --> OUT["synth_out/L_&lt;L&gt;/<br/>traj_s1..3.dcd, traj_final.pdb"]
    PROT --> OUT2["dwell_times.dat + progress.log"]
```

| Module | Responsibility | Key API |
|--------|----------------|---------|
| `topo.csp.protocol` | 3-stage outer loop, stall/ejection phases, resume decisions | `run_continuous_synthesis` |
| `topo.csp.core` | Per-length MD primitive: build, seed, restrain, minimize, run | `run_length`, `RunParams`, `precompute_contacts`, `optimal_ptc_targets` |
| `topo.csp.ribosome` | Rigid scenery + all ribosome↔nascent force wiring | `load_ribosome`, `append_ribosome`, `add_trna_tether`, `add_tunnel_wall`, `append_flexible_l24_loop` |
| `topo.csp.kinetics` | Codon dwell → exponential draw → MD steps | `build_codon_time_lists`, `stage_steps` |
| `topo.csp.resume` | Persisted schedule + crash-safe progress units | `read_schedule`, `write_schedule` |

Sources: [continuous_synthesis.md](docs/usage/continuous_synthesis.md#L17-L23), [core.py](topo/csp/core.py#L1-L40), [protocol.py](topo/csp/protocol.py#L1-L47)

## The Rigid Ribosome Scenery Model

The runner always loads the supplied truncated CG ribosome PDB via `load_ribosome`, which parses every `ATOM`/`HETATM` record, derives a bead type, and looks up its collision radius `Rmin/2` and charge from `model_parameters["topo"]` — **no external `.cor`/`.psf`/`.prm` files are needed**. Bead typing is minimal: protein Cα beads (atom name `CA`) look up by residue name; RNA beads look up by atom name with trailing digits stripped (`P`, `R`, `BR1`/`BR2` → `BR`). RNA beads use O'Brien's per-type radii; ribosomal-protein Cα beads use O'Brien's per-amino-acid sidechain values (`OBRIEN_SC_RMIN_2_NM`, derived from the same `model_parameters` table so there is a single source of truth). Coordinates are converted Å→nm. Crucially, this scenery table applies **only to the rigid ribosome** — the mobile nascent chain uses its own per-residue Karanicolas-Brooks radii (see the excluded-volume section below).

```mermaid
classDiagram
    class Ribosome {
        +ndarray coords_nm  (M,3)
        +List Rmin_2_nm
        +List charges
        +List names / resnames / resids / segids
        +int n
    }
    class load_ribosome {
        +parse ATOM/HETATM
        +_bead_type(name, resname)
        +lookup model_parameters
    }
    load_ribosome --> Ribosome : returns
    append_ribosome --> Ribosome : consumes
    add_trna_tether --> Ribosome : R/P/BR2 beads
    optimal_ptc_targets --> Ribosome : anchors + radii
```

The `Ribosome` dataclass is the single object threaded through the whole runner: `protocol` loads it **once** at startup and passes it into every `run_length` call, where it feeds three consumers — `append_ribosome` (scenery + forces), the PTC geometry solve (`optimal_ptc_targets`), and the tRNA-tether bead lookups (`anchor_coord` / `bead_system_index`).

Sources: [ribosome.py](topo/csp/ribosome.py#L146-L208), [ribosome.py](topo/csp/ribosome.py#L74-L88), [ribosome.py](topo/csp/ribosome.py#L99-L143), [protocol.py](topo/csp/protocol.py#L152-L158)

## Wiring the Ribosome into the System: `append_ribosome`

`append_ribosome` mutates the built nascent model in place and performs five coordinated steps:

1. **Rigid particles** — the ribosome beads are appended at indices `L..N-1` with **mass = 0**. OpenMM does not integrate mass-0 particles, so they stay frozen without any special constraint handling (the nascent chain uses flexible bonds by default and the ribosome has none, so no distance constraint ever involves a mass-0 particle).
2. **Contact force protection** — each ribosome bead gets a dummy `id = 0` `addParticle` entry (never read) so the `L×L` native-contact table stays nascent-only, and the force's interaction group is restricted to `{nascent}×{nascent}`. The IDR Ashbaugh-Hatch force, when present, receives the same dummy entries because every `CustomNonbondedForce` must hold one parameter per system particle.
3. **Yukawa electrostatics** — ribosome charges (rRNA phosphates −1e, charged residues ±1e) are added and the force is restricted to `{nascent}×{nascent}` + `{nascent}×{ribosome}`; intra-ribosome electrostatics are never computed (they are constant for rigid scenery).
4. **NC↔ribosome excluded volume** — a dedicated `CustomNonbondedForce` reproducing O'Brien's **12-10-6** form `ε[13(R/r)¹² − 18(R/r)¹⁰ + 4(R/r)⁶]` with ε = 0.000132 kcal/mol and the **sum** combination rule `R_ij = Rmin/2_i + Rmin/2_j`, cutoff 2.0 nm / switch 1.8 nm, group `{nascent}×{ribosome}`. An earlier topo version used a pure `ε(σ/r)¹²` with an average rule that was ~1000× too soft — the current form is calibrated as a set against O'Brien's reference and is deliberately applied to *every* nascent bead, disordered or not.
5. **Topology** — one OpenMM chain per ribosome `segID`, beads grouped into residues by `(segID, resid)`.

The nascent side's per-bead radii come from `nascent_rmin_2`: **Option A** (default) passes the structure-derived per-residue Karanicolas-Brooks radii precomputed by `protocol`; **Option B** (when `None`, i.e. `nascent_ev_radii = per_aa`) falls back to the per-AA `OBRIEN_SC_RMIN_2_NM` table.

| Force | Form | Interaction group | Purpose |
|-------|------|-------------------|---------|
| Native contacts (Gō) | `L×L` precomputed table | `{nascent}×{nascent}` (restricted only if unset) | folding toward native structure |
| IDR Ashbaugh-Hatch | per-residue χ scaling | `{idr}×{idr}` + `{idr}×{folded}` | disordered-region physics |
| Yukawa electrostatics | screened charges | `{nascent}×{nascent}` + `{nascent}×{ribosome}` | salt-bridge/charge effects |
| NC↔ribosome EV | 12-10-6, sum rule, ε = 0.000132 kcal/mol | `{nascent}×{ribosome}` | tunnel walls + ribosome surface |
| Tunnel wall | `k·min(x−x₀,0)²` | all nascent beads | one-sided −x barrier |
| tRNA tether | bond + 2 angles + improper + backbone angle | C-terminus ↔ A76 beads | PTC hold + orientation |

> [!TIP]
> OpenMM takes the **union** of a force's interaction groups. `append_ribosome` therefore restricts the contact force only when it has *no* interaction groups yet (the fully-folded case) — adding `{nascent}×{nascent}` to a force that already carries the narrower folded/IDR partition would silently re-admit the partitioned-away pairs, which would then be evaluated by two forces at once with no error raised (ribosome.py L268-L284).

Sources: [ribosome.py](topo/csp/ribosome.py#L211-L356), [ribosome.py](topo/csp/ribosome.py#L263-L299), [ribosome.py](topo/csp/ribosome.py#L301-L351), [ribosome.py](topo/csp/ribosome.py#L1-L29)

## PTC Geometry: Anchors, Targets, and the Tunnel Wall

Three pieces of geometry are derived from the ribosome structure before the loop starts, and — on a fresh start — are solved **once** and persisted into the `dwell_times.dat` header so a resumed run re-uses them verbatim (no RNG, no re-optimization):

- **Anchors**: the P-anchor (`PtR` resid 76 bead `R`) and A-anchor (`AtR` resid 76 bead `R`), located by `anchor_coord`, which raises if the bead is absent or non-unique.
- **Restraint targets** (`a_target`, `p_target`): `optimal_ptc_targets` solves an SLSQP minimization (60 deterministic multistart orientations) of O'Brien's soft restraint energy — the A/P tRNA bond lengths (0.427/0.476 nm), orienting angles (k = 104.6 kJ/mol/rad²), plus the ribosome excluded volume — subject to the **peptide bond as the only hard constraint** (0.381 nm). Seeding the new residue at `a_target` while the previous one rests at `p_target` makes the always-present peptide bond start at equilibrium length, which is what lets rigid `AllBonds` constraints seed cleanly at the 15 fs timestep. The seed excluded volume uses a deliberately conservative constant nascent radius of 0.5 nm (larger than any amino acid's true `Rmin/2`), so the new bead lands clear of the ribosome wall for *every* residue type.
- **Tunnel-wall plane**: `x₀ = min(a_target.x, p_target.x)` — the lower C-terminus hold plane (≈ 1.05 nm for the tutorial ribosome). The wall itself is a one-sided half-harmonic `CustomExternalForce`, `U = k·min(x−x₀, 0)²` with k = 8368 kJ/mol/nm² (20 kcal/mol/Å²). It exists because the truncated ribosome has no density on the −x synthesis-interface side; without it the nascent chain could drift backward into the unreal void below the PTC. The plane is auto-derived per supplied ribosome PDB, so it never goes stale — it is not a config knob.

Sources: [protocol.py](topo/csp/protocol.py#L160-L171), [protocol.py](topo/csp/protocol.py#L234-L271), [core.py](topo/csp/core.py#L129-L186), [ribosome.py](topo/csp/ribosome.py#L90-L96), [ribosome.py](topo/csp/ribosome.py#L527-L561), [continuous_synthesis.md](docs/usage/continuous_synthesis.md#L109-L124)

## The C-Terminus Restraint: Position Restraint vs. tRNA Tether

The current C-terminal bead must be held at the PTC and translocated A→P once per residue. The INI key `trna_tether` selects between two mechanisms that drive the *same* A→P stage schedule:

| Aspect | Position restraint (`trna_tether = no`, default) | O'Brien tRNA tether (`trna_tether = yes`) |
|--------|---------------------------------------------------|--------------------------------------------|
| Mechanism | single harmonic spring to the A/P target *point*, `U = k·\|r−r₀\|²`, k = 83680 kJ/mol/nm² | full bonded geometry to tRNA residue 76 (A76): bond + 2 orienting angles + improper + backbone angle |
| Orientation control | position only | fixes the chain's bearing in the A76 frame, aiming it down the tunnel |
| Translocation | `r₀` switches a→a→p across the stages | re-tether to the P-site *beads* (`PtR`) instead of `AtR` |
| Requirements | A/P target points only | well-formed tRNA in the PDB (`AtR`/`PtR`, resid 76, beads `R`/`P`/`BR2`; A76 must be a purine) |
| Stiffness | 200 kcal/mol/Å² | bond 200 kcal/mol/Å²; angles/improper 25 kcal/mol/rad² |

The tether attaches only to A76 — the 3′-terminal adenosine where the amino acid esterifies; all other tRNA residues remain rigid excluded-volume scenery. Its resting geometry per site:

| Term | Connectivity | A-site (`AtR`) | P-site (`PtR`) |
|------|--------------|----------------|----------------|
| bond | `N → R` | 0.427 nm | 0.476 nm |
| angle | `N–R–P` | 106° | 117° |
| angle | `N–R–BR2` | 127° | 130° |
| improper | `N–R–P–BR2` (periodic, on \|θ−θ₀\|) | 128° | −161° |
| backbone | `prev–N–R` (double-Gaussian) | bistable backbone-angle potential across the peptide–tRNA junction | |

> [!TIP]
> OpenMM's built-in `HarmonicBondForce`/`HarmonicAngleForce` evaluate `E = ½k(x−x₀)²`, while the tether's improper, tunnel wall and position restraint are `CustomForces` with no implicit ½. `add_trna_tether` therefore passes **2·k** to the built-in forces so all four tether terms realize the same O'Brien nominal stiffness — keep this convention consistent if you change the constants (ribosome.py L493-L511).

Sources: [ribosome.py](topo/csp/ribosome.py#L426-L524), [ribosome.py](topo/csp/ribosome.py#L43-L72), [continuous_synthesis.md](docs/usage/continuous_synthesis.md#L163-L237)

## The Three-Stage Elongation Loop

The heart of the runner: for each nascent length `L`, `protocol` calls `run_length` **three times**, one per kinetic sub-stage of the biological elongation cycle. Each sub-stage is a short simulation writing its own `traj_s<s>.dcd` into the shared `L_<L>/` folder; stage 3's final structure (persisted as `traj_final.pdb`) seeds residue `L+1`'s stage 1. The step counts `(s1, s2, s3)` were drawn once from seeded exponential distributions over the codon dwell times and frozen in the schedule before the loop begins.

```mermaid
sequenceDiagram
    participant P as protocol loop (residue L)
    participant R as core.run_length
    participant B as ribosome module
    Note over P: steps (s1, s2, s3) from schedule
    P->>R: Stage 1 — peptidyl transfer (s1 steps)
    R->>B: append_ribosome + tether(AtR, prev→PtR) + wall
    Note over R: seed new bead at a_target,<br/>bonded to L−1, minimize, run
    R-->>P: final coords f1 (in memory)
    P->>R: Stage 2 — translocation onset (s2 steps)
    Note over R: continue from f1, still A-site,<br/>minimization skipped (already relaxed)
    R-->>P: final coords f2 (in memory)
    P->>R: Stage 3 — translocation + wait (s3 steps)
    R->>B: re-tether to PtR beads (this move IS translocation)
    R-->>P: traj_final.pdb → seed for L+1, commit "DONE"
```

| Stage | Biological process | Simulation action | C-terminus held at | Mean dwell |
|-------|--------------------|-------------------|--------------------|------------|
| 1 | Peptidyl transfer; chain moves to A-site tRNA | new bead `L` placed one equilibrium peptide bond from `L−1`, bonded, minimize, run | A-target (P-target if cold start) | 0.34 ms |
| 2 | Translocation onset (EF-G ratcheting) | continue from stage 1, still at A; minimization skipped | A-anchor | 4.20 ms |
| 3 | Translocation completes + wait for next aa-tRNA | switch hold A→P, run MD while chain relaxes/folds | P-anchor | remainder = next codon's τ − stage 1 − stage 2 |

In tether mode the per-stage wiring is: stage 1 **double-tethers both ends** of the fresh peptide bond (new residue at `AtR`, previous at `PtR`) so the bond starts at equilibrium PTC geometry; stage 2 keeps the new residue at A and releases the previous; stage 3 re-tethers the new residue to `PtR` — the minimize + MD carrying it A→P *is* the translocation. At cold start (`L0`, no previous residue) the first residue is tethered at the P-site in all stages. Progress is crash-safe: each residue is marked `RUNNING` before stage 1 and `DONE` only after all three stages are on disk, so an interrupted run drops the single in-flight residue and continues from the last commit.

Sources: [protocol.py](topo/csp/protocol.py#L293-L362), [protocol.py](topo/csp/protocol.py#L307-L332), [continuous_synthesis.md](docs/usage/continuous_synthesis.md#L139-L161), [continuous_synthesis.md](docs/usage/continuous_synthesis.md#L228-L260)

## Inside `run_length`: The Per-Stage Engine

`run_length` is the per-stage primitive, and its contract explains the stability properties of the whole runner. For nascent length `L` it: (1) builds the TOPO Gō model on native residues `1..L`, injecting the precomputed `L×L` contact subset (the full `N×N` map is computed **once** by `precompute_contacts` — STRIDE and heavy-atom analysis are never re-run per length); (2) seeds coordinates — cold start lays residues extended along the tunnel axis (+x) from the P-anchor one CG bond (0.381 nm) apart, otherwise residues `1..L−1` come from the previous final and the new residue sits at `a_target`; (3) restrains **only residue L**; (4) minimizes, draws Boltzmann velocities at 310 K, runs the requested steps under the **per-stage stability guard**, and returns the final nascent coordinates.

The stability guard addresses a real failure mode: a newly formed stiff Gō well can diverge at the 15 fs timestep (potential energy → ~10¹³ kJ/mol). Rather than O'Brien's rigid-bond avoidance, topo detects a diverging stage (`STABILITY_POTE_LIMIT_KJ = 1e9`) and re-runs it with a **halved timestep and proportionally more steps** — up to 6 halvings — which stabilizes integration while preserving the physical dwell exactly (`dwell = n_steps × dt`). A successful run therefore shows no `[stability]` lines in the log.

| Constant | Value | Role |
|----------|-------|------|
| `CG_BOND_LENGTH_NM` | 0.381 nm | cold-start bead spacing / equilibrium peptide bond |
| `RESTRAINT_K_KJ` | 83680 kJ/mol/nm² | C-terminus position restraint |
| `STABILITY_POTE_LIMIT_KJ` | 1.0×10⁹ kJ/mol | divergence threshold (sane CG stages: 10¹–10⁴) |
| `STABILITY_MAX_ATTEMPTS` | 6 | max timestep halvings |
| integration | Langevin, 310 K, τ_t = 0.05 /ps, dt = 0.015 ps | thermostat |

Sources: [core.py](topo/csp/core.py#L19-L40), [core.py](topo/csp/core.py#L80-L105), [continuous_synthesis.md](docs/usage/continuous_synthesis.md#L125-L137), [tutorials/B2_ribosome_synthesis/README.md](tutorials/B2_ribosome_synthesis/README.md#L61-L66)

## The Flexible Exit-Tunnel Loop (`ribo_free_mask`)

By default the entire ribosome is frozen, but `ribo_free_mask` can free a residue range of the exit-tunnel-lining protein (E. coli **L24**, eukaryotic **L26**) so its β-hairpin can breathe against the nascent chain. `append_flexible_l24_loop` (called *after* `append_ribosome`) upgrades the masked range from inert mass-0 scenery to a mobile topo-style structure-based loop: (1) bonded terms (harmonic bond, Gaussian angle, periodic torsion) built via a throwaway `TopoSystem` on the all-atom chain and transplanted with index remapping — boundary terms `lo−1↔lo` and `hi↔hi+1` are included so the loop is **self-anchored** to frozen neighbours via flexible bonds (a constraint on a mass-0 particle would be illegal); (2) native contacts from `build_nonbonded_interaction` as an explicit per-pair 12-10-6 `CustomBondForce` — the bond form sidesteps OpenMM's shared-exclusion-list constraint across `CustomNonbondedForce`s; (3) per-AA mass on the freed beads (anchors stay mass-0); (4) excluded-volume interaction groups `{free}×{free}` and `{free}×{frozen ribosome}` added to the stashed `_ribo_nc_force` handle, with each freed bead's radius replaced by its structure-derived per-residue value and all bonded/native-contact pairs excluded from *every* `CustomNonbondedForce` (identical lists are a CPU-platform requirement).

Sources: [ribosome.py](topo/csp/ribosome.py#L564-L649), [ribosome.py](topo/csp/ribosome.py#L651-L799), [continuous_synthesis.md](docs/usage/continuous_synthesis.md#L127-L131)

## Running It: Schedule, Outputs, and Validation

A fresh start solves the PTC geometry, draws the full kinetic schedule from a seeded RNG, and persists both to `dwell_times.dat` before any MD — the immutable plan. Post-synthesis, two optional phases complete the protocol: **stall** (finished chain held at the PTC, restraint/tether still ON) and **ejection** (free run releasing the chain; its `traj_final.pdb` is the validation artifact showing the chain clear of the tunnel).

```bash
cd tutorials/B2_ribosome_synthesis/4c5c
topo-csp -f csp_debug.ini     # smoke run, L = 1 → 8  → synth_out_debug/
topo-csp -f csp_val.ini       # full length, L = 1 → 306 → synth_out/
topo-csp-movie -o synth_out --ribosome ribosome_trunc.pdb
cd synth_out && vmd -e movie.tcl
```

| Output artifact | Content |
|-----------------|---------|
| `synth_out/L_<L>/traj.psf`, `native_1_L.pdb` | shared topology + built-once native-contact subset |
| `synth_out/L_<L>/traj_s{1,2,3}.dcd` | per-stage trajectories |
| `synth_out/L_<L>/traj_final.pdb` | stage-3 final — seed for `L+1`, resume target |
| `synth_out/dwell_times.dat` | immutable schedule + PTC-geometry header |
| `synth_out/progress.log` | append-only resume commit log |
| `synth_out/stall/`, `synth_out/ejection/` | post-synthesis phases (resume-aware units) |

The tutorial ships two validated systems — `4c5c` (306 residues, multidomain, the main validation case) and `P0CX28` (106 residues, single-domain) — each with its `ribosome_trunc.pdb`, `*_mrna.txt`, `trans_times.txt`, and `domain.yaml`. Validation is operational: no `[stability]` lines in the log, and an ejection structure that does not penetrate the ribosome. The explicit-ribosome system carries ~4,600 scenery beads, so a GPU is recommended.

Sources: [tutorials/B2_ribosome_synthesis/README.md](tutorials/B2_ribosome_synthesis/README.md#L33-L79), [docs/usage/continuous_synthesis.md](docs/usage/continuous_synthesis.md#L27-L44), [protocol.py](topo/csp/protocol.py#L368-L399)

## Explicit Ribosome vs. Analytic Tunnel: Choosing a Runner

Both runners share the same engine (`run_length`), the same codon-resolved kinetics, and the same three-stage protocol; they differ only in what stands in for the ribosome. The explicit runner reproduces O'Brien's calibrated ribosome↔nascent physics (12-10-6 excluded volume with per-bead radii, real electrostatics, PTC tRNA geometry) at the cost of ~4,600 extra beads; the analytic runner replaces the scenery with a cylindrical bore for cheaper runs. Full comparison and usage of the latter: [Analytic Tunnel Runner](22-analytic-tunnel-runner); deeper mechanics of the force field: [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models); schedule persistence and the movie stitcher: [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools).

| Dimension | Explicit CG ribosome (this page) | Analytic tunnel ([22-analytic-tunnel-runner](22-analytic-tunnel-runner)) |
|-----------|----------------------------------|----------------------------------------------|
| Scenery | truncated CG 50S + tRNAs, ~4,600 mass-0 beads from `ribosome_trunc.pdb` | analytic cylindrical bore |
| NC↔wall interaction | per-bead 12-10-6 EV + Yukawa electrostatics | analytic wall potential |
| PTC geometry | A/P anchors + SLSQP-optimized targets + optional tRNA tether | simplified hold geometry |
| Cost | GPU recommended | cheaper |
| Validation case | Tutorial B.2 (4c5c, L = 1→306) | Tutorial B.1 |

**Suggested next steps**: see the timing mathematics in [Codon Kinetics & Timing](20-codon-kinetics-and-timing); then learn how to build or truncate your own ribosome PDB in [Ribosome Prep & Codon Tables](23-ribosome-prep-and-codon-tables); finish with resume workflows and VMD movie stitching in [Synthesis Resume & Movie Tools](24-synthesis-resume-and-movie-tools).
