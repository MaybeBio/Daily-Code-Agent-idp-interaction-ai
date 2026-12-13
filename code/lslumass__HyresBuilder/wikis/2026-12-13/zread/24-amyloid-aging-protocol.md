

The Amyloid Aging Protocol covers the end-to-end workflow for constructing multi-layer amyloid fibrils from cryo-EM templates and simulating their **progressive structural consolidation** — "aging" — under the HyRes coarse-grained force field. Physically, aging models how mature fibrils lock their backbone hydrogen bonds into an **in-register parallel β-sheet arrangement**, stiffening the fibril core over time. In code, the protocol is split across three cooperating components: `scripts/AmyloidFibrilBuilder.py` (structure construction and CG conversion), `HyresBuilder/Aging.py` (the in-register hydrogen-bond force), and `HyresBuilder/addRestraints.py` (amyloid-aware core stabilization). This page documents the pipeline, the force physics, and the integration points an advanced developer needs to run or extend the protocol.

Sources: [Aging.py](HyresBuilder/Aging.py#L1-L37), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L1-L34), [addRestraints.py](HyresBuilder/addRestraints.py#L1-L31)

## Protocol Pipeline Overview

The protocol is a staged pipeline: each stage produces the artifact consumed by the next, and the final stage hands control to the standard HyRes simulation runner. Before reading the diagram, note that **"layer stacking"** means replicating the top cryo-EM layers along the fibril axis by rigid-body alignment, and **"loop modeling"** means filling residues unobserved in the cryo-EM map with MODELLER — both are detailed in later sections.

```mermaid
flowchart TD
    A["PDB + CIF + FASTA<br/>(RCSB download)"] --> B["get_protof_number()<br/>parse CIF: strands / layers"]
    B --> C["build_long_core()<br/>stack nlayer layers via alignment"]
    C --> D["add_missing_loops()<br/>MODELLER AutoModel + special_patches"]
    D --> E["add_backbone_hydrogen()<br/>place N-H atoms geometrically"]
    E --> F["Convert2CG.at2cg()<br/>all-atom → HyRes CG model"]
    F --> G["prepare_run_script()<br/>inject posre_amyloid into run script"]
    G --> H["utils.setup(params, modification)<br/>modification = Aging.inRegisterHB"]
    H --> I["Relax (optional) → Minimize<br/>→ Equilibrate (dt=0.1 fs)"]
    I --> J["Production MD<br/>dt=8 fs, DCD/log/chk reporters"]
```

Every arrow is a verifiable function call or file handoff. The construction stages (A–G) run offline in a single CLI invocation; the simulation stages (H–J) execute in the generated run script.

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L630-L717), [run_latest.py](scripts/run_latest.py#L59-L93)

## Stage A — Fibril Construction from a PDB Template

`AmyloidFibrilBuilder` automates template acquisition, protofilament counting, and axial elongation. **Protofilament counting** works by parsing the mmCIF dictionary with `gemmi`: the strand composition comes from `_entity_poly.pdbx_strand_id`, the layer count from the maximum of `_struct_sheet.number_strands`, and `nprotof = n_strand / n_layer`. The class aborts if the entry is not a homotypic fibril (multiple entity types). **Chain ordering** ranks chains by the Z-coordinate of their center of mass (fibril axis convention: Z is longitudinal), preserving the original PDB order within each layer so stacking stays consistent.

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L103-L131), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L133-L172)

**Core elongation** (`build_long_core`) is an iterative align-and-copy loop. It selects the top `2·nprotof` chains, treats the first `nprotof` as the reference layer and the next `nprotof` as the mobile layer, then for each of `nlayer` iterations: aligns the mobile layer onto the reference via MDAnalysis `align.alignto`, extracts the newly aligned top layer, reassigns chain IDs (alternating `A`/`B` for single-protofilament fibrils, or alphabet-cycled IDs for multi-protofilament ones), and appends the frame to the output PDB. The alternating A/B ID scheme matters downstream — MODELLER uses it to name segments, and restraint selection depends on it.

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L174-L247), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L218-L244)

**Missing-loop modeling** (`add_missing_loops`) first writes a MODELLER P1 alignment (`create_alignment_file`): the `miss` record holds one gapped sequence per chain (`'-'` at unobserved residues, read from the CIF `_pdbx_unobs_or_zero_occ_residues` loop), and the `fill` record holds the full FASTA sequence repeated for every chain of every layer. MODELLER's `AutoModel` then fills the gaps, with a `special_patches` override that renames each chain to its alternating `A`/`B` segment ID and **renumbers residues from 1** — a detail the aging force later depends on (see the `cond = delta(di - ai)` registration condition below). Optimization uses the slow library schedule, 500 variable-target iterations, `refine.slow` MD, `ncycles` repeat optimizations, and DOPE/GA341 assessment.

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L287-L345), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L347-L395)

### Builder CLI parameters

| Flag | Default | Meaning |
|---|---|---|
| `pdb_id` (positional) | — | RCSB entry, e.g. `6msm` |
| `--nlayers` / `-n` | 40 | Layers stacked along the fibril axis |
| `--nprotof` / `-p` | auto | Protofilaments per layer (auto-parsed from CIF if omitted) |
| `--ncycles` / `-c` | 5 | MODELLER repeat-optimization cycles |
| `--output` / `-o` | `conf.pdb` | Final HyRes CG PDB |
| `--terminal` / `-t` | `neutral` | Terminus charge state: `neutral`, `charged`, `NT`, `CT` |
| `--work-dir` / `-w` | `.` | Working directory for all I/O |
| `--nohyres` | off | Skip backbone-H addition + CG conversion |

The `--terminal` option maps directly to the terminus states covered in [Mutations & Terminus States](13-mutations-and-terminus-states), and the `at2cg` conversion is documented in [All-Atom to CG Conversion](11-all-atom-to-cg-conversion).

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L630-L656), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L709-L716)

## Stage B — Backbone Hydrogens and CG Conversion

The post-MODELLER structure (`fill.B99990001.pdb`) undergoes two transformations when `--nohyres` is not set. First, `add_backbone_hydrogen` inserts backbone H atoms on every N of every non-proline residue, positioning each H at 1.01 Å along the bisector of the C(prev)→N and N→CA vectors. Chain breaks are detected independently of chain IDs (a new segment starts at a chain-ID change *or* a residue-numbering jump), so the H-placement geometry never spans a break. Prolines are skipped because they lack backbone NH — the same rule the aging force applies (below).

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L397-L481), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L563-L605)

This step is not cosmetic: **the HyRes CG model retains backbone H beads, and the aging force requires an explicit H atom on every donor**. Without this pre-insertion, `inRegisterHB` would silently build an empty donor list and add no force. The H-added structure is then converted via `Convert2CG.at2cg(..., terminal=args.terminal, cleanup=True)` into the simulation-ready `conf.pdb`.

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L708-L714)

> [!TIP]
> The `age` parameter in `inRegisterHB` is baked into the force expression as a **compile-time constant** (`epsilon = {eps_hb.value_in_unit(...)}` at construction), not an OpenMM global parameter. A staged aging ramp therefore requires rebuilding the force with a new `age` value followed by `sim.context.reinitialize(preserveState=True)` — mutating the existing force in-place is not possible.

## The Aging Force — `Aging.inRegisterHB`

The core physical model of this protocol is a single `CustomHbondForce` named `inRegister HBForce`. **Prerequisite**: OpenMM's `CustomHbondForce` evaluates donor–acceptor pairs where a donor is defined by (heavy atom, H atom) and an acceptor by its own atom, with a per-pair energy expression evaluated only within a cutoff. The aging force exploits this by tagging every donor with its residue index (`di`) and every acceptor with the residue index of its paired H (`ai`), then gating the interaction with `cond = delta(di - ai)` — the pair contributes energy **only when donor and acceptor share the same residue index**, i.e., when strands are in register.

Sources: [Aging.py](HyresBuilder/Aging.py#L45-L64), [Aging.py](HyresBuilder/Aging.py#L108-L123)

The energy expression combines a 12–10 hydrogen-bond radial profile, an angular term, and the registration gate:

```text
U = ε · (5·(σ/r)^12 − 6·(σ/r)^10) · step(cos3) · cos3 · delta(di − ai)
r    = distance(a1, d1)      # acceptor O ··· donor N distance
cos3 = −cos(φ)^3             # φ = angle(a1, d2, d1)  → N–H···O angle
σ    = 0.29 nm               # equilibrium H-bond distance
ε    = age kcal/mol          # aging strength, converted internally to kJ/mol
```

The 12–10 profile has its minimum at `r = σ = 0.29 nm` and, because the functional form is a standard smooth H-bond potential, it adds zero force when the `step(cos3)` angular gate is closed (the term requires a near-linear N–H···O geometry). Atom collection is topology-driven: for each residue whose index appears in `res_list` and whose name is not `PRO`, N atoms become donor heavy atoms, H atoms become donor hydrogens, and O atoms become acceptors. The force runs with a 0.45 nm pair cutoff.

Sources: [Aging.py](HyresBuilder/Aging.py#L94-L107), [Aging.py](HyresBuilder/Aging.py#L109-L126)

### Force parameter summary

| Parameter | Value / Type | Role |
|---|---|---|
| `system` | `openmm.System` | Modified in place; force appended via `addForce` |
| `top` | `openmm.app.Topology` | Source of N/H/O atoms and residue indices |
| `res_list` | `list[int]` | Residue indices forming the H-bonded fibril core |
| `age` | `float`, default `1.0` (kcal/mol per bond) | Scales ε; controls aging degree |
| σ (built-in) | 0.29 nm | H-bond equilibrium distance |
| cutoff (built-in) | 0.45 nm | Donor–acceptor pair cutoff |

Sources: [Aging.py](HyresBuilder/Aging.py#L66-L88), [Aging.py](HyresBuilder/Aging.py#L105-L117)

> [!TIP]
> The self-pair exclusion (`addExclusion(idx, idx)`) removes only the *same-residue* donor–acceptor pair within one chain; cross-chain N–O pairs at identical residue indices remain fully active. This is exactly why MODELLER's `special_patches` renumbering (residues start at 1 per chain) is a hard prerequisite — registration is tested numerically via `delta(di − ai)`, so any residue-numbering offset between chains breaks the force silently.

### Invoking aging through the `modification` hook

`utils.setup` builds the HyRes system and accepts an optional `modification` callable invoked after the built-in forces are added — the documented pattern is to wrap all extra forces in one function and pass it as `modification=mod`. The aging force plugs in as follows:

```python
from openmm.app import PDBFile
from HyresBuilder import utils, Aging

pdb = PDBFile("conf.pdb")

def age_fibril(system):
    core = list(range(10, 40))                      # fibril core residue indices
    Aging.inRegisterHB(system, pdb.topology, core, age=2.0)

params.dt = ...                                     # standard params namespace
system, sim = utils.setup(params, modification=age_fibril)
sim.context.reinitialize(preserveState=True)        # required after post-setup force injection
```

The `reinitialize(preserveState=True)` call is mandatory whenever forces are added after `setup` — it is documented directly in the runner's inline guidance and applies equally to restraints injected by the builder script.

Sources: [utils.py](HyresBuilder/utils.py#L42-L60), [run_latest.py](scripts/run_latest.py#L49-L64)

## Stage C — Amyloid-Aware Core Stabilization

A freshly built fibril contains two structurally distinct populations: the **cryo-EM-resolved core** (observed residues) and **MODELLER-modeled loops** (unobserved, low-confidence). The protocol's stability strategy restrains or freezes the core while leaving loops free. `posre_amyloid` reads `alignment.ali`, extracts the per-chain gapped sequences between the first two `>` records, validates that the block count matches the PDB chain count (aborting otherwise), collects the CA index of every non-`'-'` residue, and delegates to `posres_CAs` — a `CustomExternalForce` with harmonic springs `kpos·((x−x₀)²+(y−y₀)²+(z−z₀)²)` at 200 kJ/mol/nm².

Sources: [addRestraints.py](HyresBuilder/addRestraints.py#L136-L195), [addRestraints.py](HyresBuilder/addRestraints.py#L38-L93)

The script generator `prepare_run_script` automates wiring: it copies the working run script and injects the restraint call (`addRestraints.posre_amyloid(system, PDBFile(args.pdb), 'alignment.ali')` plus a state-preserving context reinitialize) immediately after the sentinel line beginning `### insert restaint here ###`, producing `run_latest_restraint.py`. Note that the sentinel is an insertion *contract*: the builder searches for it in `{work_dir}/run_latest.py`, so a working copy carrying the sentinel must exist before the builder runs.

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L613-L628), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L716)

### Restraint strategy comparison

| Function | Mechanism | Applies to | Cost | Drift guarantee |
|---|---|---|---|---|
| `posre_amyloid` | Harmonic springs, k = 200 kJ/mol/nm² | CA atoms of non-`'-'` core residues | Force evaluation per step | Soft (spring-limited) |
| `freeze_amyloid` | `setParticleMass(atom, 0)` | **All** atoms of core residues | Zero (no integration) | Absolute |
| `comres_xyz` | `CustomCentroidBondForce`, k = 500 | COM of chosen group, 3D, PBC-aware | Low | Group-level only |
| `comres_2d` | `CustomCentroidBondForce`, k = 1000 | COM in a chosen plane (e.g. `xy`), one axis free | Low | Group-level, 2D |

`freeze_amyloid` is the cheaper and stricter option — zero-mass particles never integrate — while `comres_2d` is designed for fibril orientations where axial drift is acceptable but lateral position must be pinned. General (non-amyloid) restraint tooling, including DSSP-based domain restraints, is covered in [Positional & Domain Restraints](22-positional-and-domain-restraints).

Sources: [addRestraints.py](HyresBuilder/addRestraints.py#L197-L251), [addRestraints.py](HyresBuilder/addRestraints.py#L256-L364)

## Running the Aged System

The generated run script follows the standard HyRes schedule: energy minimization (500,000 iterations, tolerance 0.01), a 10,000-step equilibration at `dt = 0.0001 ps` (0.1 fs — deliberately small to survive imperfect CG geometries), then production at `dt = 0.008 ps` (8 fs) with DCD/PDB/log/checkpoint reporters. For fibrils with residual atom overlaps after CG conversion, the soft-core pre-relaxation primitive `Relax.relax_simulation` can be inserted before minimization — it replaces divergent nonbonded terms with a bounded soft repulsion (default σ = 0.18 nm) and is described fully in [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation).

Sources: [run_latest.py](scripts/run_latest.py#L33-L40), [run_latest.py](scripts/run_latest.py#L74-L93), [Relax.py](HyresBuilder/Relax.py#L1-L20)

A representative end-to-end session:

```bash
# 1. Build 40-layer, 2-protofilament fibril from 6msm and convert to HyRes
python AmyloidFibrilBuilder.py 6msm -n 40 -p 2 -c 5 -o conf.pdb -t neutral -w .

# 2. Run the restraint-injected aging simulation
python run_latest_restraint.py -c conf.pdb -p conf.psf -o aged -b 30 30 200 -t 303
```

Long production runs can be continued losslessly with checkpoint resume (rebuilding the identical system, then `sim.loadCheckpoint`); trajectory post-processing options are catalogued in [Backmapping & Analysis Scripts](27-backmapping-and-analysis-scripts).

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L637-L641), [run_latest.py](scripts/run_latest.py#L20-L29), [run_resume.py](scripts/run_resume.py#L51-L57)

## Module Interaction Map

For extension work, the dependency topology is shallow and strictly layered: the builder script orchestrates; the package provides force-field, conversion, restraint, and aging primitives; the runner composes everything through `utils.setup`.

```mermaid
graph LR
    subgraph scripts
        AFB["AmyloidFibrilBuilder.py<br/>(orchestrator + CLI)"]
        RUN["run_latest.py / run_latest_restraint.py"]
    end
    subgraph HyresBuilder
        C2C["Convert2CG"]
        AR["addRestraints<br/>posre_amyloid / freeze_amyloid"]
        UT["utils.setup<br/>modification hook"]
        AG["Aging.inRegisterHB"]
        RL["Relax.relax_simulation"]
    end
    subgraph OpenMM
        CHB["CustomHbondForce"]
        CEF["CustomExternalForce"]
        SYS["System / Simulation"]
    end
    AFB --> C2C
    AFB --> AR
    AFB --> RUN
    RUN --> UT
    RUN --> RL
    UT --> SYS
    UT -.->|modification(system)| AG
    AG --> CHB
    AR --> CEF
    AR -.->|uses alignment.ali| AFB
```

The dashed paths are the two injection surfaces: `modification` for custom forces (aging) and the script sentinel for restraints. Force-construction mechanics for both surfaces are treated in [Custom OpenMM Force Construction](14-custom-openmm-force-construction), and the overall setup flow in [System Setup Pipeline](19-system-setup-pipeline).

Sources: [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L12-L26), [utils.py](HyresBuilder/utils.py#L49-L52)

## Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| Aging force has no effect (absent from force list) | Backbone H atoms missing pre-conversion, or `res_list` empty | Run the `--nohyres`-off path so `add_backbone_hydrogen` executes; verify `res_list` matches CG residue indices |
| In-register bonds form on wrong strand pairs | Residue numbering not aligned across chains | Ensure MODELLER `special_patches` renumbering ran (residues start at 1 per chain) |
| `Unconsistent chain number!` during restraint setup | `alignment.ali` blocks ≠ PDB chain count | Rebuild the alignment with matching `-n`/`-p` values; regenerate `conf.pdb` |
| Restraints injected too late or `NameError` | Sentinel `### insert restaint here ###` missing from working `run_latest.py` | Add the sentinel inside the setup section of the working copy before running the builder |
| NaN energies at minimization | Overlaps from stacked layers or modeled loops | Insert `Relax.relax_simulation(sim, system)` before `minimizeEnergy` |
| Proline-heavy core appears unstiffened | Expected behavior | PRO lacks backbone NH and is excluded from both donor collection and H placement |

Sources: [addRestraints.py](HyresBuilder/addRestraints.py#L176-L179), [Aging.py](HyresBuilder/Aging.py#L94-L103), [AmyloidFibrilBuilder.py](scripts/AmyloidFibrilBuilder.py#L613-L628), [Relax.py](HyresBuilder/Relax.py#L1-L20)

## Where to Go Next

Within the simulation-workflow track, the natural continuation is [Running Production MD](20-running-production-md) for reporter and integrator configuration, [Positional & Domain Restraints](22-positional-and-domain-restraints) for generalizing the restraint scheme to non-fibril assemblies, and [Umbrella Sampling Workflow](25-umbrella-sampling-workflow) for quantifying fibril stability with PMFs. For a bottom-up understanding of the forces the aging module sits beside, see [Custom OpenMM Force Construction](14-custom-openmm-force-construction) and [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions).
