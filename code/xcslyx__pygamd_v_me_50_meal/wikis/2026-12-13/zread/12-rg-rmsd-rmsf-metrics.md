

This page documents the three structural-deviation calculators in `pygamd_v_me_50_meal/pygamd_analysis/`: the **radius of gyration (Rg)** for global compactness, **RMSD** for reference-based structural drift, and **RMSF** for per-residue flexibility. All three consume the same post-processed trajectory substrate (`chain_xyz_unwrapping/`) produced by the coordinate-extraction pipeline, and all three emit machine-readable `.log` files plus matplotlib PNG figures into a shared `draw_log/` directory. Each metric ships in two API flavors — an interactive CLI variant driven by `input()` prompts, and a constructor-parameterized `*Agent` variant designed for programmatic/LLM invocation.

## Metric Definitions and Physical Meaning

The three metrics answer complementary structural questions, and their mathematical definitions are implemented literally in the code:

| Metric | Question answered | Formula (as implemented) | Granularity |
|---|---|---|---|
| **Rg** | How compact is the chain? | $R_g = \sqrt{\sum_i m_i \lVert \mathbf{r}_i - \mathbf{r}_{cm}\rVert^2 \big/ \sum_i m_i}$ | One value per chain per frame |
| **RMSD** | How far has the structure moved from a reference? | $\text{RMSD} = \sqrt{\tfrac{1}{N}\sum_i \lVert \mathbf{r}_i^{aligned} - \mathbf{r}_i^{ref}\rVert^2}$ | One value per chain per frame |
| **RMSF** | Which residues fluctuate the most? | $\text{RMSF}(i) = \sqrt{\big\langle \lVert \mathbf{r}_i^{aligned}(t) - \mathbf{r}_i^{ref}\rVert^2 \big\rangle_t}$ | One value per residue (time-averaged) |

The Rg implementation is **mass-weighted**: residue masses are pulled from the extracted sequence file (`{system_name}_sequence.txt`) and used both to locate the center of mass and to weight the radial distances. Setting `calculate_mass=False` degrades this to an equal-weight (geometric) radius. RMSD and RMSF share a common preprocessing step — **Kabsch optimal superposition** — which removes rigid-body translation and rotation before any deviation is measured.

Sources: [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L51-L75), [rmsd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator.py#L62-L78), [rmsf_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsf_calculator.py#L57-L74)

## Architecture: From Trajectory to Metric

The three calculators sit at the end of the post-simulation pipeline. Each is a self-contained class following an identical template: read a directory of per-frame chain dictionaries → slice by equilibrium window (`balance_cut`) → apply the metric per chain per frame → serialize results → plot.

```mermaid
flowchart LR
    A["PYGAMD dump XMLs\n(xml/ directory)"] --> B["CoordinatesProcessor\nPBC unwrap + molecule split"]
    B --> C["chain_xyz_unwrapping/\n{mol_type: [frames of N×3 coords]}"]
    C --> D["RgCalculator\nmass-weighted compactness"]
    C --> E["RMSDCalculator\nKabsch-aligned deviation"]
    C --> F["RMSFCalculator\nper-residue fluctuation"]
    E -.->|reference XML| R["ref structure\n&lt;position&gt; block"]
    F -.->|reference XML| R
    D --> G["draw_log/\ndraw_Rg.log + PNG"]
    E --> H["draw_log/\ndraw_RMSD_ref_*.log + PNG"]
    F --> I["draw_log/\ndraw_RMSF_ref_*.log + PNG"]
```

The input contract is strict and shared. `CoordinatesProcessor.abstract_coordinates_normal` reads each trajectory frame's `<position>` block, partitions particles by molecule type using the `Data` singleton's `mol_class_dict`, detects boundary-crossing chains with `Functions.is_chain_wrapped`, and repairs them with `Functions.unwrap_chain` before writing `{mol_type: [per-molecule frame coordinate lists]}` as a Python-literal dict. The calculators reload these files with `eval(fp.read())` — a load path that requires the files to remain trusted, plain-text Python literals.

The `Data` class is a **singleton** that encodes the system topology from the directory name itself (see [System Naming and Topology Convention](10-system-naming-and-topology-convention)). It exposes the molecule registry (`mol_class_list`, `molecules`), per-type chain counts/lengths (`mol_class_dict`), and a built-in `length_dict` of known proteins (e.g., `cGAS: 522`, `MED1: 627`) that lets it validate particle counts without reading every frame.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L98-L171), [data.py](pygamd_v_me_50_meal/data.py#L19-L56), [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L77-L93), [Functions.py](pygamd_v_me_50_meal/Functions.py#L126-L165)

## Radius of Gyration (Rg)

`RgCalculator` measures compactness without any reference structure — the only one of the three with this property. Its `cal_rg` method resolves residue masses by re-reading `{system_name}_sequence.txt` (a dict keyed by molecule type, where each entry is a `(residue, mass)` pair, accessed as `i[1]`), slicing it to the requested domain, and then computing the mass-weighted second moment around the center of mass. A hard length check (`len(domain_sequence) != len(chain_xyz)`) aborts execution if the coordinate array and sequence fall out of sync.

Three configuration axes shape the output:

- **Molecule selection** — the user enters 1-based indices (e.g., `1,2`), mapped through `data.mol_class_list` to molecule type keys.
- **Domain restriction** — an input like `159-522` slices both the sequence and every chain's coordinate array as `x[159-1 : 522]`, enabling, e.g., folded-domain-only compactness for multidomain proteins.
- **Equilibrium window** — `balance_cut` (`"1000,2000"`, 1-based, inclusive) selects a contiguous slice of trajectory files, discarding the unequilibrated head of the run.

Results accumulate into a per-molecule-type list (`self.rg_results`), are serialized verbatim to `draw_log/draw_Rg.log`, and are rendered as a probability-density plot: a 40-bin histogram plus normalized density curve per molecule type, saved as `draw_log/draw_Rg_{mol}.png` at 300 DPI. Note the constructor calls `self.calculate()` unconditionally — instantiation *is* execution for the interactive variant.

Sources: [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L14-L49), [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L51-L75), [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L96-L119), [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L122-L152)

## RMSD — Reference-Based Deviation

`RMSDCalculator` requires a reference structure: an XML file containing a single configuration whose `<position>` block is parsed line-by-line by the static `get_init_pos` helper into an `N×3` array. Because the reference is matched positionally against each chain's coordinates, the reference must contain exactly one molecule's worth of residues in the expected order.

The per-frame deviation is computed in two stages. First, `Functions.kabsch_align` superposes the frame onto the reference: both structures are centroid-centered, the covariance matrix `q_centered.T @ p_centered` is decomposed via SVD, and the product `U @ Vt` is applied as the optimal rotation. Second, the sum of squared coordinate differences across all residues is averaged and square-rooted to yield one RMSD value per chain per frame.

The interactive flow mirrors Rg's (molecule selection, optional domain, optional `balance_cut` in `"START-END"` format), but results are keyed by reference: the log file is `draw_log/draw_RMSD_ref_{ref}.log` and each plot embeds the reference filename in its title, `draw_RMSD_{mol}_ref_{ref}.png`. Like Rg, output is a probability-density distribution rather than a time series — the design intent is ensemble statistics over many chains and frames, not a convergence trace.

Sources: [rmsd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator.py#L16-L59), [rmsd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator.py#L62-L96), [rmsd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator.py#L99-L139), [Functions.py](pygamd_v_me_50_meal/Functions.py#L102-L124)

## RMSF — Per-Residue Fluctuation Profile

`RMSFCalculator` inverts the aggregation axis: instead of reducing each frame to one number, it accumulates deviation **per residue** across all frames. Its static `cal_rmsf` performs the same Kabsch superposition as RMSD, then returns an array of per-residue squared displacements (`np.sum(difference ** 2, axis=1)`). The orchestration layer then time-averages: squared deviations from every frame are stacked and reduced with `np.sqrt(np.mean(..., axis=0))`, producing a single fluctuation amplitude per residue index.

Result initialization reflects this shape: when a domain is given, a zeros array of length `domain[1] - domain[0] + 1` is allocated per molecule; otherwise the array is sized from `data.length_dict[i]`. The final artifact is fundamentally different from the other two metrics — a **line profile over residue number** (`draw_log/draw_RMSF_{mol}_ref_{ref}.png`) where peaks identify flexible loops, termini, or disordered segments, and valleys mark structured cores.

Sources: [rmsf_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsf_calculator.py#L16-L74), [rmsf_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsf_calculator.py#L77-L113), [rmsf_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsf_calculator.py#L116-L159)

## Metric Comparison Matrix

| Dimension | Rg | RMSD | RMSF |
|---|---|---|---|
| Reference structure | Not required | Required (`-ref` XML) | Required (`-ref` XML) |
| Alignment preprocessing | None (com built internally) | Kabsch superposition | Kabsch superposition |
| Mass weighting | Optional (`calculate_mass`) | No | No |
| External dependency | `{system}_sequence.txt` | Reference XML | Reference XML |
| Output granularity | Per chain × frame | Per chain × frame | Per residue (time-avg) |
| Log file | `draw_Rg.log` | `draw_RMSD_ref_{ref}.log` | `draw_RMSF_ref_{ref}.log` |
| Plot type | PDF histogram (40 bins) | PDF histogram (40 bins) | Line profile vs. residue |
| Domain support | Yes (`START-END`) | Yes | Yes |
| Balance-cut syntax | `start,end` | `START-END` | `START-END` |
| Agent variant | `RgCalculatorAgent` | `RMSDCalculatorAgent` | None (CLI only) |
| Kernel function | `cal_rg` | `cal_rmsd` | Not exposed |

Sources: [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L114-L119), [rmsd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator.py#L134-L139), [rmsf_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsf_calculator.py#L134-L139)

## Two API Surfaces: Interactive vs. Agent

Every interactive prompt in the CLI variants has a corresponding constructor parameter in the `*Agent` variant — a deliberate decoupling so the LLM agent (see [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel)) can supply all configuration programmatically. The behavioral differences are architectural, not computational: the metric kernels (`cal_rg`, `cal_rmsd`, `cal_rmsf`) are line-for-line equivalent between variants.

| Aspect | Interactive (`rg_calculator.py`, `rmsd_calculator.py`, `rmsf_calculator.py`) | Agent (`rg_calculator_agent.py`, `rmsd_calculator_agent.py`) |
|---|---|---|
| Parameter injection | `input()` calls at construction | Typed constructor arguments |
| Execution timing | Auto-runs in `__init__` (Rg) or via explicit `calculate()` (RMSD/RMSF) | Explicit `calculate()` call, always deferred |
| Error handling | `exit(...)` on inconsistency | `assert` statements |
| Balance-cut edge case | Slices only `start..end` | `RMSDCalculatorAgent` additionally treats `end == -1` as "through the last frame" |
| Reference argument | Falls back to `input()` when `ref=None` | `assert self.ref` fails fast when absent |

`RMSFCalculator` accepts `ref` as a required parameter and defines `calculate()` separately, but has no `rmsf_calculator_agent.py` counterpart — its programmatic access path goes through the CLI class directly.

Sources: [rg_calculator_agent.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator_agent.py#L14-L43), [rmsd_calculator_agent.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator_agent.py#L15-L48), [rmsd_calculator_agent.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator_agent.py#L104-L112), [agent/pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L64-L138)

## CLI Workflow

From the command line, the three metrics are toggled by boolean flags and configured interactively. The reference structure for RMSD/RMSF can be supplied up front with `-ref`, which suppresses the corresponding prompt. All flags route through a single dispatch block after `Data` is instantiated from `-p`:

```mermaid
flowchart TD
    S["vssk50 -p /path/to/system"] --> F{Flags}
    F -->|"−rg (−rg_mass True/False)"| RG["RgCalculator(path, data,\ncalculate_mass)"]
    F -->|"−rmsd (−ref ref.xml)"| RD["RMSDCalculator(path, data,\nref).calculate()"]
    F -->|"−rmsf (−ref ref.xml)"| RF["RMSFCalculator(path, data,\nref).calculate()"]
    RG --> P["Interactive prompts:\nmolecule indices → domain → balance_cut"]
    RD --> P
    RF --> P
    P --> O["draw_log/*.log + *.png"]
```

A representative end-to-end sequence for RMSD on the first molecule type after frame 1000:

1. Run coordinate extraction first (`-xyz`), producing `chain_xyz_unwrapping/` — the calculators have no independent PBC handling and assume unwrapped input.
2. Prepare a single-molecule reference XML (e.g., from the initial frame) and pass it via `-ref reference.xml`.
3. Run `vssk50 -p /path/to/system -rmsd -ref reference.xml`, then answer the three prompts (molecule `1`, domain or blank, balance window such as `1000-2000`).
4. Collect `draw_log/draw_RMSD_ref_reference.log` (a Python-literal dict you can `eval` back into arrays) and the per-molecule PNG distributions.

The `-draw rmsd,rmsf` flag offers re-plotting from existing logs without recomputation, and `-agent` routes the same analyses through the Semantic Kernel plugin instead of prompts.

Sources: [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L137-L147), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L357-L365), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L206-L211), [\_\_main\_\_.py](pygamd_v_me_50_meal/__main__.py#L334-L336)

## Implementation Notes for Developers

> [!TIP]
> Kabsch alignment returns a **centroid-centered reference**, not the raw one: `kabsch_align` yields `p_centered` and `q_aligned`, so RMSD/RMSF are measured between two structures already translated to their centroids and optimally rotated. This is why the calculators apply no fitting of their own — but it also means the covariance uses `q_centered.T @ p_centered` with rotation `U @ Vt` and no determinant-based reflection guard, a detail worth knowing if you port the routine to chirality-sensitive applications.

> [!TIP]
> Check the wiring before extending the agent surface: the `cal_rmsd` kernel function in `agent/pygamd_analysis.py` instantiates the *interactive* `RMSDCalculator` with positional arguments `(path, ref, cal_class_rmsd, domain, balance_cut)` — but that class's signature is `__init__(path, data: Data, ref=None)`, so the `Data` slot receives the reference path string. The parameter-complete `RMSDCalculatorAgent` exists precisely for this call site but is not currently referenced there; RMSF likewise has no kernel function or agent variant, making it the CLI-only member of this metric family.

Beyond the wiring notes, three implementation constraints matter when integrating these classes into new tooling: (1) chain files are loaded via `eval()`, so the format is fixed to Python literals and should never be hand-edited into other syntaxes; (2) the Rg sequence lookup keys on `data.system_name`, derived from the trailing directory-name segment, so renaming a system directory silently breaks mass weighting (consistent with the naming rules in [System Naming and Topology Convention](10-system-naming-and-topology-convention)); (3) domain slicing is 1-based inclusive on both ends (`x[start-1 : end]`), and only a *single* contiguous domain is accepted by these three calculators, unlike the multi-domain comma-list supported by the contact-map tooling in [Condensate Analyses](13-condensate-analyses-contact-map-density-clustering).

Sources: [Functions.py](pygamd_v_me_50_meal/Functions.py#L102-L124), [agent/pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L118-L138), [rmsd_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rmsd_calculator.py#L16-L33), [data.py](pygamd_v_me_50_meal/data.py#L33-L35), [rg_calculator.py](pygamd_v_me_50_meal/pygamd_analysis/rg_calculator.py#L55-L62)

## Where to Go Next

- Upstream data preparation: [Coordinate Extraction and PBC Handling](11-coordinate-extraction-and-pbc-handling) explains how `chain_xyz_unwrapping/` is produced and why unwrapping is a prerequisite for these metrics.
- Naming and topology: [System Naming and Topology Convention](10-system-naming-and-topology-convention) defines the directory-name grammar the `Data` singleton parses into `mol_class_dict`/`length_dict`.
- Automation: [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel) covers the kernel-function layer (`cal_rg`, `cal_rmsd`) and the `-agent` entry point.
- Command syntax: [CLI Command Reference](3-cli-command-reference) enumerates all flags used above (`-p`, `-ref`, `-rg`, `-rg_mass`, `-rmsd`, `-rmsf`, `-draw`).
- Hands-on context: [First Simulation Walkthrough](4-first-simulation-walkthrough) shows the full generate → simulate → analyze loop in which these metrics are the final step.