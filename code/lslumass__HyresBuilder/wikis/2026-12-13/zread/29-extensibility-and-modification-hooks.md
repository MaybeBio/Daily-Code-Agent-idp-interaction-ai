

HyresBuilder is engineered around a deliberately small extension surface: rather than exposing a plugin registry or class hierarchy, it funnels all customization through **in-place mutation of the OpenMM `System` object** at well-defined pipeline stages. This page documents every verified hook — the `modification` callable injected into force field builders, the restraint helper library designed to be consumed through it, configuration-dictionary parameter surfaces, data-driven residue tables, and the file-resolution layer that governs bundled force fields. All patterns here assume an advanced working knowledge of OpenMM force classes (`CustomForce` family) and the CHARMM PSF/parameter pipeline covered in [Custom OpenMM Force Construction](14-custom-openmm-force-construction).

Sources: [FFs.py](HyresBuilder/FFs.py#L60-L66), [__init__.py](HyresBuilder/__init__.py#L16-L22)

## The Extension Surface at a Glance

The package's `__init__.py` exposes only version metadata — no eager imports and no global state — which forces every integration to happen at the **submodule and function-signature level**. The verifiable extension points form four layers: (1) the `modification` callable accepted by all force field builders in `FFs.py`; (2) the `Restraints.py` helper library built explicitly for consumption inside that hook; (3) dictionary-keyed configuration surfaces (`DH_params`, the `metabolome` residue table); and (4) the `load_ff` model-name resolver that maps logical model names to bundled `.inp` files. Each layer operates at a different stage of the build pipeline, so choosing the right hook depends on *when* your change must take effect.

```mermaid
flowchart TD
    A["Customization requirement"] --> B{"What must change?"}
    B -->|"Add/remove forces at build time"| C["modification callable"]
    B -->|"New base-pair / stacking potential"| D["New builder function<br/>(follow rG4sFF pattern)"]
    B -->|"New residue / molecule type"| E["Bundle .inp files + extend load_ff"]
    B -->|"New CG metabolite"| F["Extend Metabolome residue dict"]
    C --> C1["Restraints.py helpers"]
    C --> C2["Raw OpenMM Custom*Force"]
    E --> E1["CharmmParameterSet composition"]
```

| Extension layer | Location | Mechanism | Execution stage |
|---|---|---|---|
| `modification` callable | `FFs.py` builders | Callback receiving `System` | After built-in forces, before legacy-force removal |
| Restraint library | `Restraints.py` | 8+ helper functions on `System` | Called inside `modification` |
| `DH_params` keys | `FFs.py` / `utils.py` | Dict-driven formula templating | During force construction |
| `metabolome` dict | `Metabolome.py` | Data-driven bonded parameters | Metabolite force generation |
| `load_ff` resolver | `utils.py` | Model name → `.inp` paths | Parameter-set assembly |

Sources: [FFs.py](HyresBuilder/FFs.py#L60-L66), [utils.py](HyresBuilder/utils.py#L49-L56), [Restraints.py](HyresBuilder/Restraints.py#L20-L38), [Metabolome.py](HyresBuilder/Metabolome.py#L18-L26)

## The `modification` Callable Hook

The module docstring of `FFs.py` dedicates an explicit **Extensibility** section to this hook: every top-level builder accepts an optional callable that receives the `System` object "after all built-in forces have been registered but before `NonbondedForce` is removed," and the intended uses are positional restraints, experimental potentials, or any custom force — without editing the module. The invocation is a two-line guard, `if callable(modification): modification(system)`, executed identically in `buildSystem` (L745–747), `rG4sSystem` (L1126–1128), and `buildMgSystem` (L1807–1809). The contract is minimal by design: the callable receives one argument (the `System`), returns nothing, and mutates in place.

Sources: [FFs.py](HyresBuilder/FFs.py#L60-L66), [FFs.py](HyresBuilder/FFs.py#L128-L134), [FFs.py](HyresBuilder/FFs.py#L745-L747)

The **timing** of the hook is the critical semantic. Because it fires before the builder deletes the stock `NonbondedForce` and `HarmonicAngleForce`, your hook can still query the nonbonded force for its cutoff distance and `NonbondedMethod` to configure new custom forces consistently — exactly the pattern the library itself uses internally (e.g., `pairGG.setNonbondedMethod(nbforce.getNonbondedMethod())`). In `buildSystem` and `buildMgSystem`, force-group assignment (`force.setForceGroup(i)` for each force in order) happens **after** the hook runs, so any force your hook adds is automatically folded into per-force energy decomposition via `Context.getState(getEnergy=True, groups={i})`. In `rG4sSystem`, by contrast, the function returns immediately after removing the legacy forces without assigning groups — a behavioral difference you must account for when decomposing energies.

```mermaid
sequenceDiagram
    participant U as User script
    participant S as setup / direct call
    participant B as FFs builder
    participant H as modification(system)
    U->>S: params + modification=my_hook
    S->>B: psf, system, DH_params, modification
    B->>B: ReB angles, DH electrostatics, 1-4, H-bonds, stacking, pairing
    B->>H: system — NonbondedForce still present
    H->>B: system.addForce(...) — custom forces injected
    B->>B: remove NonbondedForce + HarmonicAngleForce
    B->>B: unique ForceGroup per force (buildSystem, buildMgSystem)
    B-->>U: System ready for Simulation/Context
```

| Builder in `FFs.py` | Signature | Hook forwarded | Force groups assigned |
|---|---|---|---|
| `buildSystem` | `(psf, system, DH_params, modification=None)` | Yes (L745–747) | Yes (L753–756) |
| `rG4sSystem` | `(psf, system, DH_params, modification=None)` | Yes (L1126–1128) | **No** (returns at L1133) |
| `buildMgSystem` | `(psf, system, DH_params, modification=None)` | Yes (L1807–1809) | Yes (L1815–1818) |
| `rG4sFF.rG4sSystem` (legacy) | `(psf, system, ffs)` | **Not implemented** | No |

> [!TIP]
> Forces added inside the `modification` hook in `buildSystem` receive a force-group index automatically because group enumeration runs after the hook (L753–756). If you need per-force energy decomposition for your injected potential, do **not** set groups inside the hook — let the builder assign them, and record the index your force lands at by counting `system.getForces()` before the builder's removal step shifts indices.

Sources: [FFs.py](HyresBuilder/FFs.py#L745-L756), [FFs.py](HyresBuilder/FFs.py#L1126-L1133), [FFs.py](HyresBuilder/FFs.py#L1807-L1818), [FFs.py](HyresBuilder/FFs.py#L820-L821), [rG4sFF.py](HyresBuilder/rG4sFF.py#L63-L74)

## First-Party Hook Consumers: The Restraints Library

`Restraints.py` exists specifically to be called from inside the `modification` hook (or directly on a built system). Its module docstring enumerates the restraint families: per-atom positional springs, backbone positional restraints, DSSP-identified folded-domain CA restraints, center-of-mass positional and distance restraints, and native-contact domain-integrity bonds in both chain-ID and PSF-segment-ID variants. The lowest-level function, `positional_restraint(system, indx_pos_Kcons_list)`, builds a `CustomExternalForce` with the energy expression `kp*periodicdistance(x, y, z, x0, y0, z0)^2` — the `periodicdistance` choice is what makes the restraint PBC-compatible in NPT/NVT boxes. The selection helpers `get_atom_indices_coordinates` and `get_COM` transparently remap alphabetic PDB chain IDs to MDTraj's internal sequential numbering, so your hook code can use `chainid A`-style selections verbatim.

| Function | Force class | Typical use inside `modification` |
|---|---|---|
| `positional_restraint` | `CustomExternalForce` (periodic) | Pin individual atoms to reference coordinates |
| `bb_positional_restraint` | `CustomExternalForce`, `Kcons=400` default | Bulk-restrain all backbone CA/N/C/O |
| `CA_positional_restraint` | `CustomExternalForce` + DSSP | Restrain only helix/strand CA atoms |
| `COM_positional_restraint` | `CustomCentroidBondForce` | Spring on a group's center of mass |
| `COM_relative_restraint` | Harmonic COM–COM distance | Hold two domains at fixed separation |
| `domain_3D_restraint` | `HarmonicBondForce` on native CA–CA pairs | Preserve folded-domain internal geometry |
| `segment_3D_restraint` | Same, PSF segment-ID based | Segment-scoped variant for staged builds |

A minimal, verifiable composition looks like this — the restraint function is invoked exactly where the builder contract expects it:

```python
from HyresBuilder import utils, HyresBuilder.Restraints as rst

def pin_folded_core(system):
    idx, coords = rst.get_atom_indices_coordinates('ref.pdb', 'name CA and chainid A')
    restraints = [(int(i), c, 400) for i, c in zip(idx, coords)]
    rst.positional_restraint(system, restraints)

system, sim = utils.setup(params, modification=pin_folded_core)
```

Sources: [Restraints.py](HyresBuilder/Restraints.py#L20-L38), [Restraints.py](HyresBuilder/Restraints.py#L153-L193), [Restraints.py](HyresBuilder/Restraints.py#L64-L109)

## Configuration-Level Extension Points

Before reaching for a code hook, check whether your modification is already a **parameter**: the builders are driven by dictionaries whose keys are interpolated directly into OpenMM energy-expression strings. `DH_params` requires `'dh'` (Debye–Hückel screening length), `'lmd'` (protein–RNA charge-scaling λ), and `'er'` (relative dielectric); `rG4sSystem` additionally consumes `'GG'` — the G-quartet Hoogsteen well depth in kcal/mol, read at L1075 as `DH_params['GG']*unit.kilocalorie_per_mole` and documented in `rG4s_setup` as a value to "adjust to fit the experimental Tm." The Debye–Hückel force also classifies every particle via per-particle class tags: phosphate `'P'` atoms get `(la, lb) = (0, 1)`, Mg/Ca ions get `(0, -1)`, and all other beads default to `(2, 2)` — meaning any exotic bead type you introduce silently receives protein-class electrostatic treatment unless you extend the classification.

| Key | Type | Consumer | Physical meaning |
|---|---|---|---|
| `dh` | `Quantity` (nm) | All builders | Debye–Hückel screening length |
| `lmd` | float | All builders | λ scaling of P–Mg²⁺ / protein–RNA charge interactions |
| `er` | float | All builders | Relative dielectric constant (temperature-corrected via `cal_er`) |
| `GG` | float (kcal/mol) | `rG4sSystem`, `rG4s_setup(GG=3.0)` | G–G Hoogsteen pair well depth |
| `ion_type` | `Quantity` | Legacy `rG4sFF.rG4sSystem` | Same G–G strength under the old key name |

At the file level, `load_ff(model)` in `utils.py` is the single resolver mapping logical model names to bundled CHARMM topology/parameter pairs, located via `importlib.resources` so paths survive any installation layout. Supported keys are `Protein`, `RNA`, `DNA`, `rG4s`, `ATP`, plus `AGs` and `Metabolite`; note that `rG4s` deliberately reuses `top_RNA_mix.inp` with the dedicated `param_rG4s.inp` — topology sharing with a parameter overlay is the established pattern for adding a new model variant. Adding your own model is a two-part change: a new branch returning your file pair, and passing the resulting paths into `CharmmParameterSet` at system-creation time.

Sources: [FFs.py](HyresBuilder/FFs.py#L1074-L1075), [FFs.py](HyresBuilder/FFs.py#L892-L919), [utils.py](HyresBuilder/utils.py#L77-L143), [utils.py](HyresBuilder/utils.py#L503-L563), [utils.py](HyresBuilder/utils.py#L125-L127)

## Extending the Force Field Itself: The rG4s Exemplar

When a change cannot be expressed as added forces or new parameters — for instance, a new base-pairing geometry — the repository's own `rG4sFF.py` is the reference implementation of a **force field extension**. It clones the shared builder skeleton (ReB angles → Debye–Hückel → 1–4 corrections → stacking) and then swaps the standard G–U wobble term for two dedicated `CustomHbondForce` objects (`GGpairForce1` for the NB–ND Hoogsteen contact, `GGpairForce2` for NC–NC), each with dihedral and angular gating, self-pair exclusions, and nearest-neighbor exclusions derived from residue indices. The G–G strength is tunable through `ffs['ion_type']` without touching the formula. This clone-and-specialize pattern — reusing the electrostatic/angle architecture, replacing only the chemistry-specific pair terms — is the sanctioned route for new potentials, and the resulting builder can still accept the `modification` hook if you copy the two-line invocation guard.

For **new coarse-grained metabolites**, the extension is purely data-driven: `Metabolome.py` holds a reference `metabolome` dictionary in which each residue name maps to four sub-dictionaries (`bonds`, `angles`, `dihedrals`, `impropers`) with kcal-based constants and Å-based equilibrium values. The module docstring states the workflow plainly — "bonded parameters are first generated based on the parameter file, and then modulated" — so a new metabolite is added as one dictionary entry following the `'NCA'`/`'2HG'` schema, paired with entries in the bundled `top_metabolome.inp`/`param_metabolome.inp` files.

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L308-L356), [rG4sFF.py](HyresBuilder/rG4sFF.py#L40-L46), [Metabolome.py](HyresBuilder/Metabolome.py#L1-L4), [Metabolome.py](HyresBuilder/Metabolome.py#L18-L40)

## Late Binding After Context Creation

Not every modification belongs at build time. The bundled example `add_positional_restraints.py` demonstrates the **post-Context** pathway: it selects structured CA atoms with a DSSP run on an MDAnalysis universe, constructs a `CustomExternalForce` with a global `kg = 400 kJ/mol/nm` constant, adds particles from current coordinates, then calls `sim.context.reinitialize(preserveState=True)` — the mandatory step that pushes force changes into an already-created `Context` without discarding positions and velocities. This route complements the build-time hook: use `modification` for forces that must exist before relaxation/production, and late binding for staged protocols that release or apply restraints mid-run (the staged-relaxation sequence itself is covered in [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation) and [Positional & Domain Restraints](22-positional-and-domain-restraints)).

Sources: [examples/add_positional_restraints.py](examples/add_positional_restraints.py#L14-L25)

## Legacy Caveats and Version Notes

Two precision points before you commit to a hook. First, the standalone legacy module `rG4sFF.py` documents a `modification` parameter in its docstring (L74) but its actual signature is `rG4sSystem(psf, system, ffs)` — no hook parameter, no invocation guard — so the non-functional docstring is stale; route rG4 work through `FFs.rG4sSystem` (which implements the hook and takes `'GG'` instead of `'ion_type'`). Second, the general `setup` function's docstring illustrates `setup(params, modification=my_mod)` (L259–L266), while the call site at L478 invokes `buildSystem(psf, system, DH_params)` without forwarding; `rG4s_setup` demonstrably forwards the hook end-to-end (L503 → L596). When you need guaranteed hook delivery in a mixed HyRes/iConRNA system, verify the forwarding in your installed revision — or bypass the convenience wrapper and call `buildSystem(psf, system, DH_params, modification=my_hook)` directly, which is the composition the library itself performs.

> [!TIP]
> Because builders mutate the `System` in place and re-index forces only at the end, never cache force indices across the `modification` boundary — index positions shift when the builder removes `NonbondedForce` and `HarmonicAngleForce` after your hook returns (removal uses `sorted([...], reverse=True)` precisely to keep earlier indices valid during deletion).

Sources: [rG4sFF.py](HyresBuilder/rG4sFF.py#L63-L74), [rG4sFF.py](HyresBuilder/rG4sFF.py#L360-L363), [utils.py](HyresBuilder/utils.py#L259-L266), [utils.py](HyresBuilder/utils.py#L478), [utils.py](HyresBuilder/utils.py#L503-L596), [FFs.py](HyresBuilder/FFs.py#L749-L751)

## Where to Go Next

The hooks documented here sit on top of the force-construction machinery detailed in [Custom OpenMM Force Construction](14-custom-openmm-force-construction), whose solution-condition parameters (`dh`, `er`, `lmd`) are derived in [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions). To study the clone-and-specialize builder pattern in full, continue with [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension); for the complete restraint workflow built on these hooks, see [Positional & Domain Restraints](22-positional-and-domain-restraints), and for the metabolite table extension path, [Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors).