

Under periodic boundary conditions (PBC), a simulation box stores each particle with coordinates inside the primary cell — meaning a protein chain that diffuses across a wall is abruptly "teleported" to the opposite side, and any molecule spanning the boundary appears as two disconnected fragments. Before any structural metric (Rg, RMSD, contact maps, density profiles) can be computed, trajectory frames must therefore be **extracted from the XML trajectory format**, **sliced into per-molecule chains**, and **unwrapped or rebuilt so that geometric continuity is restored**. This page documents the `CoordinatesProcessor` subsystem that performs exactly this: the chain-level unwrapping pipeline, the condensate-level PBC reconstruction algorithm, ion stripping, elastic-network bond pruning, and the parallel execution model that ties them together.

This is the mandatory first stage of the Post-Simulation Analysis pipeline — every downstream analyzer in this repository consumes its output artifacts.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L23-L77), [Functions.py](pygamd_v_me_50_meal/Functions.py#L162-L183), [agent.py](pygamd_v_me_50_meal/agent/agent.py#L58-L70)

## Architectural Position: The Analysis Funnel's Entry Point

The processor sits at the junction between raw simulation output and all analyzers. It ingests trajectory frames written by the PYGAMD engine (named `particles*.xml`, `monomer*.xml`, or `simulation*.xml` — enforced by `check_xml_start_tag`), and emits a portfolio of derived directories that downstream calculators address by convention rather than configuration. Note that the topology side of this contract (how the system name string encodes molecule counts and lengths) is fully specified in [System Naming and Topology Convention](10-system-naming-and-topology-convention); here we focus on the coordinate side.

```mermaid
flowchart LR
    A[Raw XML frames<br/>particles*.xml] -->|shutil.move on init| B[xml/]
    B --> C{remove_enm?}
    C -->|yes| D[Strip ENM bonds<br/>regex C&lt;i&gt;-C&lt;j&gt;]
    D --> E
    C -->|no| E[abstract_coordinates_normal<br/>Pool 4 workers]
    E --> F[chain_xyz/<br/>wrapped dicts]
    E --> G[chain_xyz_unwrapping/<br/>unwrapped dicts]
    E --> H[xml_unwrapping/<br/>.reimage.xml]
    H --> I{remove_ions_zhy?}
    I -->|yes| J[remove_ions<br/>xml_unwrapping_remove_ions/]
    I -->|no| K
    J --> L{remove_condensate_pbc?}
    K --> L
    L -->|yes| M[pre_process clustering<br/>+ move_chain_into_box]
    M --> N[xml_remove_pbc_condensate*/<br/>.new.xml]
    N --> O[chain_xyz_remove_pbc_condensate/]
    L -->|no| P[Done]
    O --> P
```

The two conditional branches — ion removal and condensate PBC removal — form a decision matrix that produces the five-directory layout described below. Every stage after frame ingestion runs inside a `multiprocessing.Pool(processes=4)` with `tqdm` progress reporting, a consistent parallelism pattern applied to all four heavy loops (`remove_enm_bonds_from_xml`, `abstract_coordinates_normal`, `remove_ions`, `remove_pbc_condensate`).

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L231-L278), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L362-L401), [utils.py](pygamd_v_me_50_meal/utils.py#L26-L29)

## Input Contract: The `Data` Singleton and Box Geometry

`CoordinatesProcessor.__init__` requires two inputs: a `path` to the simulation output directory and a `Data` instance. `Data` is a singleton (`__new__` returns `_instance`) whose constructor parses the directory name — e.g., `40A-256+20B-512` — with the regex `(\d+)([a-zA-Z\d]+)(?:-(\d+))?` into `mol_class_dict`, a structure of the form `{molecule_type: [count, chain_length, [start_index, end_index]]}`, plus a validated `particle_num` total. Unknown molecule types fall back to the hardcoded `length_dict` (cGAS: 522, MED1: 627, Na/Cl: 1, …) or prompt the user interactively.

The processor uses `mol_class_dict` as its **chain-slicing table**: positions are consumed sequentially, taking `length` consecutive particles per molecule, `count` times per type. This is why the `<position num=...>` attribute is validated against `data.particle_num` with a hard `ValueError` — index arithmetic would silently corrupt every downstream analysis if the frame and the naming-derived topology disagree.

Box geometry is read **once**, from the first frame matching `*0.xml`, via `XMLDataExtractor.get_box_size()`, which parses the `lx`, `ly`, `lz` attributes of the `<box>` element. The implicit assumption — verified by the constructor's logic but worth stating explicitly — is that the box is orthorhombic and constant across all frames, since a single `[lx, ly, lz]` list drives every PBC computation in the pipeline.

> [!TIP]
> Because `Data` is a singleton keyed on first construction, re-running an analysis on a *different* system directory within the same Python process will reuse stale `mol_class_dict`/`particle_num` values. The LLM agent layer mitigates this by constructing `Data(path)` fresh inside each kernel function invocation, but long-lived interactive sessions must not rely on it.

Sources: [data.py](pygamd_v_me_50_meal/data.py#L9-L70), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L58-L77), [xml_data_extractor.py](pygamd_v_me_50_meal/file_processor/xml_data_extractor.py#L9-L11)

## Directory Conventions: The Filesystem as Interface

The processor establishes a fixed directory vocabulary in `__init__` and communicates with the rest of the analysis package purely through these paths. Downstream calculators (Rg, RMSD, contact maps) hardcode references to these names — there is no configuration surface for relocating them.

| Directory | Producer | Contents | Consumed by |
|---|---|---|---|
| `xml/` | `__init__` (moves raw frames in) | Original trajectory frames `*0.xml` | ENM removal, `abstract_coordinates_normal`, `abstract_coordinates_condensate_pbc` |
| `xml_unwrapping/` | `abstract_coordinates_normal` | `*.reimage.xml` — rewritten frames with unwrapped positions, `image`/`velocity` tags deleted | Ion removal, condensate PBC stage |
| `chain_xyz/` | `abstract_coordinates_normal` | Python `str(dict)` per frame: wrapped positions keyed by molecule type | Rg, RMSD, RMSF calculators |
| `chain_xyz_unwrapping/` | `abstract_coordinates_normal` | Same dict shape, chain-unwrapped | Contact map, end-to-end distance |
| `xml_unwrapping_remove_ions/` | `remove_ions` | `.reimage.xml` frames with ion rows blanked and `natoms` decremented | Condensate PBC stage (ion-containing systems) |
| `xml_remove_pbc_condensate/` (+`_remove_ions` variant) | `remove_pbc_condensate` | `*.reimage.new.xml` — condensate-rebuilt frames | Mass density distribution, condensate re-extraction |
| `chain_xyz_remove_pbc_condensate/` | `abstract_coordinates_condensate_pbc` | Per-frame dicts of rebuilt condensate positions | Density-type condensate analyses |
| `xml_init/` | `utils.backup_folder` | Safety copy of `xml/` before ENM bond stripping | Restore-on-rerun |

Two defensive behaviors protect this contract: `create_folder(..., overwrite=True)` deletes and recreates output directories on each run of `cal_xyz` (making the pipeline idempotent for its own outputs), and the ENM-removal path backs up `xml/` to `xml_init/` first, because bond stripping **mutates the only copy** of the trajectory frames in place.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L29-L46), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L250-L251), [utils.py](pygamd_v_me_50_meal/utils.py#L15-L52)

## Stage 1 — Elastic Network Bond Pruning

Coarse-grained models built by the [PDB-to-XML System Builder](6-pdb-to-xml-system-builder) may include elastic network (ENM) bonds, which are irrelevant — or actively harmful — for certain analyses. `remove_enm_bonds_from_xml` performs a surgical, line-level edit of every `<bond>` element: each bond line is matched against the regex `C\d+-C\d+`, and non-matching lines are retained. Only bonds whose type label looks like `C12-C13` (carbon–carbon backbone/ENM style) are dropped; chemically-typed bonds (`A-A`, harmonic terms, etc.) survive untouched.

Three control paths determine whether this stage runs, depending on the caller:

| Path | `remove_enm` argument | Behavior |
|---|---|---|
| Interactive CLI | `None` (default) | Prompts the user via `message.json` bilingual text: "是否需要移除弹性键？(y/n)" |
| Scripted/agent | `True` | Force removal without prompt |
| Scripted/agent | `False` | Skip silently |

When enabled, `cal_xyz` first calls `utils.backup_folder` to copy `xml/` → `xml_init/`, then dispatches the stripping across 4 worker processes with a cyan `tqdm` bar labeled "Removing elastic bonds...".

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L76-L97), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L240-L247), [message.json](pygamd_v_me_50_meal/pygamd_analysis/message.json#L59-L64)

## Stage 2 — Chain Extraction and Minimum-Image Unwrapping

This is the core stage, implemented in `abstract_coordinates_normal` and executed once per frame. The algorithm proceeds in four phases:

**Phase 1 — Parse and validate.** The `<position>` element's text is read line-by-line into an `(N, 3)` float array (with `\n\n` sequences collapsed first). The element's `num` attribute must equal `data.particle_num` or the frame is rejected with a `ValueError` — fail-fast rather than producing misaligned chain slices.

**Phase 2 — Slice into molecules.** Positions are consumed as a queue against `mol_class_dict`: for each type, `count` chains of `length` particles each. The result is a nested dict `positions[type][chain_idx][bead_idx] = [x, y, z]` — this exact nested-list shape is what `eval(open(file).read())` in downstream tools like `abstract_centroid` expects, establishing `chain_xyz/` as a de-facto serialization format.

**Phase 3 — Per-chain wrappedness test.** For each chain, `Functions.is_chain_wrapped` compares consecutive-bead displacement vectors `deltas = p[i] - p[i-1]` against their minimum-image equivalents `deltas - L·round(deltas/L)`. If the discrepancy in any axis exceeds `threshold × box_length` (default 0.5, i.e., half a box), the chain is flagged as crossing a boundary. The logic: in a physically bonded chain, true bond lengths are far shorter than half the box, so any bond whose minimum-image distance differs materially from the stored one must have been wrapped.

**Phase 4 — Unwrap or pass through.** Flagged chains are processed by `Functions.unwrap_chain`, which reconstructs continuity by integrating minimum-image increments: bead 0 is anchored at its stored position, and each subsequent bead is placed at `unwrapped[i-1] + (delta - L·round(delta/L))`. Unflagged chains are copied verbatim — a deliberate optimization, since unwrapping is idempotent for already-continuous chains but costs a Python loop per bead.

```mermaid
flowchart TD
    A["positions array (N,3)<br/>from &lt;position&gt; XML element"] --> B{"num == data.particle_num?"}
    B -->|no| X["ValueError — abort frame"]
    B -->|yes| C["Slice by mol_class_dict:<br/>count × length per type"]
    C --> D["For each chain:<br/>is_chain_wrapped?"]
    D -->|"jump > 0.5·L"| E["unwrap_chain:<br/>p[i] = p[i-1] + Δ - L·round(Δ/L)"]
    D -->|continuous| F["copy as-is"]
    E --> G["Write chain_xyz_unwrapping/"]
    F --> G
    C --> H["Write chain_xyz/<br/>(original wrapped)"]
    E --> I["Rewrite .reimage.xml:<br/>unwrapped &lt;position&gt;, drop image/velocity"]
    F --> I
```

The same function also emits a **rewritten frame**: the unwrapped positions replace the `<position>` element, `natoms` is refreshed, and the `<image>` and `<velocity>` elements are deleted from the configuration. This produces the `.reimage.xml` frames that the later stages (ion removal, condensate rebuild) parse — meaning the unwrapping result is not just an analysis artifact but the substrate for all further geometry work.

> [!TIP]
> `unwrap_chain` is a **drift-accumulating** algorithm: each bead's error relative to its true position equals the accumulated rounding error of all previous minimum-image corrections. For stiff coarse-grained chains this is negligible, but for very long chains or large boxes, prefer validating against bond-length statistics (see [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics)) before trusting absolute coordinates.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L100-L158), [Functions.py](pygamd_v_me_50_meal/Functions.py#L143-L160), [Functions.py](pygamd_v_me_50_meal/Functions.py#L162-L183), [Functions.py](pygamd_v_me_50_meal/Functions.py#L206-L208)

## Stage 3 — Ion Stripping (Optional, `remove_ions_zhy`)

For systems containing explicit ions (types `Na`, `K`, `Cl`, `Li` as classified in the naming convention), `remove_ions` operates on the `.reimage.xml` frames. Rather than deleting atoms by index arithmetic on coordinates alone, it uses the third slot of `mol_class_dict` entries — the `[start, end)` index range computed by `Data` — to blank ion rows **simultaneously across all seven per-particle tags**: `position`, `type`, `mass`, `charge`, `body`, `image`, `velocity`. Blanked lines are filtered out, each tag's `num` attribute is recomputed, and `configuration/@natoms` is decremented.

This all-or-nothing tag synchronization is what keeps the XML self-consistent: a position-only deletion would leave `mass`/`charge` arrays misindexed relative to `type`, corrupting every subsequent parse. The output lands in `xml_unwrapping_remove_ions/` and becomes the preferred input for the condensate stage when ions are present.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L204-L228), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L262-L270)

## Stage 4 — Condensate-Level PBC Reconstruction

Chain unwrapping fixes intra-molecular continuity but not inter-molecular geometry: in a biomolecular condensate, many chains form one aggregate, and chains at the aggregate's edge may be wrapped to opposite sides of the box. `remove_pbc_condensate` rebuilds the whole condensate as a coherent object using a three-layer algorithm implemented across `Functions.pre_process`, `move_chains_towards_com`, and `move_chain_into_box`.

```mermaid
flowchart TD
    A["Collect chains, excluding ions<br/>(Na, K+, Cl, Br, I-)"] --> B["move_chains_towards_com:<br/>per axis try shifts 0, +L, -L<br/>keep shift minimizing COM distance<br/>to first chain"]
    B --> C["Sort chains by COM distance<br/>to condensate seed"]
    C --> D{"Distance delta > 4?"}
    D -->|yes at index i| E["Split: chains [0:i) = one condensate<br/>recurse pre_process on rest"]
    D -->|no| F["All chains = single condensate"]
    E --> G["adjust_centroid_to_box:<br/>shift group COM into [-L/2, L/2]"]
    F --> G
    G --> H["Record max_group_core<br/>(mean of largest group)"]
    H --> I["move_chain_into_box per chain:<br/>subtract core, then ±L shifts<br/>until COM within box"]
    I --> J["np.vstack → new positions<br/>write *.reimage.new.xml"]
```

The key insight of `pre_process` is that it turns PBC reconstruction into an implicit **clustering problem**: after pulling all chains toward the first chain's center-of-mass using only whole-box translations, spatially-coherent condensate members end up with near-identical COMs, while genuinely distant free chains show a sudden jump in the distance sequence. A gap threshold of `distance > 4` separates clusters; the recursion handles systems with multiple condensates. The largest cluster's mean position (`max_group_core`) is then subtracted from every chain before re-imaging, so the dominant condensate lands centered in the box.

Note the asymmetry in the ion list between stages: ion removal targets `["Na", "K", "Cl", "Li"]` while condensate reconstruction skips `["Na", "K+", "Cl", "Br", "I-"]` — a subtle inconsistency worth knowing when extending support to new ion species.

The stage is completed by `abstract_coordinates_condensate_pbc`, which re-slices the rebuilt `.reimage.new.xml` frames back into the per-molecule dict format and writes `chain_xyz_remove_pbc_condensate/`, restoring shape compatibility with the analyzers.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L281-L359), [Functions.py](pygamd_v_me_50_meal/Functions.py#L327-L401), [Functions.py](pygamd_v_me_50_meal/Functions.py#L246-L274), [Functions.py](pygamd_v_me_50_meal/Functions.py#L302-L325)

## Interactive vs. Agent Variants

The package ships two near-identical implementations of the processor. The `CoordinatesProcessorAgent` variant (393 lines vs. 401) exists for one reason: **eliminating interactive `input()` calls**, which would deadlock an LLM-driven workflow. Comparing the constructors reveals the entire difference: the base class prompts for ENM removal when `remove_enm is None`, while the agent variant assigns `remove_enm_bonds_request = remove_enm` directly.

| Aspect | `CoordinatesProcessor` | `CoordinatesProcessorAgent` |
|---|---|---|
| ENM decision, `remove_enm=None` | Interactive `input()` prompt (bilingual via `message.json`) | Treated as falsy — skipped |
| ENM decision, explicit value | `"y"` / `"n"` mapping | Used as-is |
| Kernel exposure | Not exposed | Wrapped as `process_coordinates` kernel function |
| Method bodies | `cal_xyz`, unwrapping, ion removal, condensate rebuild | Byte-for-byte identical logic |

The agent entry point — documented in [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel) — enforces two workflow rules in its system prompt that directly concern this page: coordinates must be processed before any Contact Map/Rg/RMSD call (dependency rule), and mass-density requests must pass `remove_condensate_pbc=True` to `cal_xyz` (the density histogram is meaningless if the condensate is fragmented across the boundary).

Sources: [coordinates_processor_agent.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor_agent.py#L34-L39), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L48-L56), [pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L15-L31), [agent.py](pygamd_v_me_50_meal/agent/agent.py#L58-L70)

## Parallelism and Failure Model

All four heavy loops dispatch through `Pool(processes=4)` with `pool.imap` wrapped in `tqdm` for progress display. The per-file worker functions are self-guarding: each checks `check_xml_start_tag(file)` plus the expected suffix (`0.xml` for raw frames, `0.reimage.xml` for unwrapped frames) and returns silently on mismatch — so stray files in the directory never crash a run. This design makes the pool dispatch safe to feed unfiltered `os.listdir` results, which is exactly what `cal_xyz` and `remove_pbc_condensate_parallel` do.

Failure semantics differ by stage: the particle-count mismatch in `abstract_coordinates_normal` raises inside the worker and surfaces through the pool; the condensate stage instead prints a bilingual diagnostic ("Cannot find the XML file after removing PBC, please run the script to remove PBC first") and aborts gracefully when its prerequisite directory is missing — encoding the pipeline's stage ordering into runtime checks rather than API design.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L253-L260), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L362-L381), [utils.py](pygamd_v_me_50_meal/utils.py#L26-L29)

## PBC Primitive Reference

All boundary-condition mathematics is centralized in `Functions` as static methods, forming a layered toolkit consumed by the processor:

| Primitive | Input | Algorithm | Complexity | Used by |
|---|---|---|---|---|
| `is_chain_wrapped` | chain `(N,3)`, box, threshold=0.5 | Compare raw vs minimum-image bond deltas; flag jump > 0.5·L | O(N) | Stage 2 gating |
| `unwrap_chain` | chain `(N,3)`, box | Sequential minimum-image integration from bead 0 | O(N) | Stage 2 unwrapping |
| `move_chains_towards_com` | chains, reference COM, box | Per axis, test shifts {0, +L, −L}, keep distance-minimizing | O(chains) per axis | Stage 4 seeding |
| `adjust_centroid_to_box` | indexed chains, box | Iteratively shift group by ±L until COM in [−L/2, L/2] | O(3·shifts) | Stage 4 group centering |
| `move_chain_into_box` | chain, box, `max_group_core` | Subtract core, then per-axis ±L shifts until chain COM in box | O(3·shifts) | Stage 4 final placement |
| `chain_in_box` (utils) | chain, box | Boolean per-axis containment check | O(N·3) | Verification helper |

The compositional relationship matters: `unwrap_chain` operates on **bond increments** (restores continuity, may drift outside the box), while `move_chain_into_box`/`adjust_centroid_to_box` operate on **center-of-mass translations** (restore box containment, preserve internal geometry). Condensate reconstruction chains these two families — continuity first, clustering second, re-imaging third — which is why the stages must run in the documented order.

Sources: [Functions.py](pygamd_v_me_50_meal/Functions.py#L143-L183), [Functions.py](pygamd_v_me_50_meal/Functions.py#L246-L325), [utils.py](pygamd_v_me_50_meal/utils.py#L31-L38)

## Summary: Outputs Ready for Analysis

After `cal_xyz(remove_condensate_pbc=...)` completes, the system directory contains a complete, PBC-sanitized coordinate portfolio: wrapped and unwrapped per-molecule dictionaries for single-chain metrics, ion-free and condensate-rebuilt XML frames for aggregate metrics, and an extracted sequence file (`{system_name}_sequence.txt`, produced by `GetSequence` at the start of every run) for [Sequence Analysis: NCPR, Aromaticity, Hydrophobicity](14-sequence-analysis-ncpr-aromaticity-hydrophobicity). Consumers pick their substrate by requirement: shape-based metrics read the chain dictionaries; density profiles must use the condensate-PBC-removed variant.

Logical next steps in the catalog:

- [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics) — the primary consumers of `chain_xyz_unwrapping/`
- [Condensate Analyses: Contact Map, Density, Clustering](13-condensate-analyses-contact-map-density-clustering) — includes the mass-density workflow that mandates Stage 4
- [System Naming and Topology Convention](10-system-naming-and-topology-convention) — the naming grammar that drives `mol_class_dict` slicing
- [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel) — the agent-variant invocation path
