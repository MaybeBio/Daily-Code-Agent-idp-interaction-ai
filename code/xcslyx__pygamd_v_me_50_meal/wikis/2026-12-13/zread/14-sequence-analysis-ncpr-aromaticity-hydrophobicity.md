

This page documents the sequence-level analysis subsystem of `pygamd_v_me_50_meal` — a post-simulation toolkit that converts coarse-grained trajectory metadata (sequence identity + per-residue mass) into publication-quality profiles of three descriptors central to biomolecular condensate research: **Net Charge Per Residue (NCPR)**, **aromaticity**, and **hydrophobicity**. Unlike the structure-based metrics covered in [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics), these descriptors depend only on sequence composition, yet they are computed *after* simulation because the sequence itself is extracted from the simulation system's XML topology. The module lives in `pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/` and follows a consistent facade-plus-three-analyzers architecture.

## Architectural Position: Why Sequence Analysis Lives in Post-Simulation

The sequence used for analysis is not an external input — it is recovered from the simulation system itself. This is the key architectural insight: the pipeline guarantees that what you analyze is *exactly* what was simulated, eliminating sequence/trajectory mismatches that plague workflows where sequences are copy-pasted from databases.

```mermaid
flowchart LR
    A["PYGAMD XML trajectory<br/>(type + mass tags)"] --> B["CoordinatesProcessor.cal_xyz()"]
    B --> C["GetSequence.xml2sequence()"]
    C --> D["{system}_sequence.txt<br/>(molecule-keyed seq dict)"]
    D --> E["SequenceAnalyzer facade"]
    E --> F["NCPRAnalyzer"]
    E --> G["AromaticAnalyzer"]
    E --> H["HydrophobicityAnalyzer"]
    F --> I["NCPR plot [-1, 1]"]
    G --> J["Aromaticity plot [0, 1]"]
    H --> K["Hydrophobicity plot [0, 1]"]
    L["constants.py<br/>HYDROPHOBICITY_LAMBDA<br/>AMINO_ACID_CHARGE"] -.-> F
    L -.-> H
    L -.-> M["Force field λ-matrix<br/>(Functions.cal_lambda_mat)"]
    M -.-> A
```

The dashed links matter: the same `HYDROPHOBICITY_LAMBDA` table feeds both the force-field parameterization (`Functions.cal_lambda_mat`) and the post-simulation hydrophobicity plot. The analysis therefore visualizes the *actual physical interaction parameter* of the model along the chain, not an arbitrary external scale.

Sources: [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L231-L238), [sequence_analyzer.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/sequence_analyzer.py#L1-L24), [Functions.py](pygamd_v_me_50_meal/Functions.py#L79-L92), [constants.py](pygamd_v_me_50_meal/constants.py#L9-L33)

## Sequence Extraction: The Entry Point

Two extractors exist in `sequence_extractor.py`. `pdb2sequence()` handles all-atom PDB inputs by mapping three-letter codes to one-letter codes (including the AMBER variant `HIE → H`), while `xml2sequence()` — the one wired into the pipeline — parses the `<type>` and `<mass>` elements of the initial PYGAMD XML frame. It then uses the singleton `Data.mol_class_dict` (format `{molecule_type: [count, length, [start_idx, end_idx]]}`) to slice the concatenated atom list into per-molecule sequences, pairing each residue type with its mass.

The pipeline invocation is the first action inside `CoordinatesProcessor.cal_xyz()`, before any coordinate unwrapping begins, and writes `{system_name}_sequence.txt` — the same filename convention that the analyzers' own `__main__` demo blocks read back via `eval()`. The system name (e.g., `hcGAS+MED1`) is parsed by `Data` using a regex against a built-in `length_dict` of known IDPs (hcGAS: 522, mcGAS: 507, MED1: 627, fuslcd: 162, …), prompting interactively for unknown molecule lengths.

Sources: [sequence_extractor.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_extractor.py#L14-L70), [coordinates_processor.py](pygamd_v_me_50_meal/pygamd_analysis/coordinates_processor.py#L231-L238), [data.py](pygamd_v_me_50_meal/data.py#L9-L45), [message.json](pygamd_v_me_50_meal/pygamd_analysis/message.json#L52-L58)

## NCPR Analysis: `NCPRAnalyzer`

NCPR quantifies local electrostatic character. The charge model is deliberately minimal — the same assignment used by the force field's `AMINO_ACID_CHARGE` table: **K, R → +1; D, E → −1; all other residues → 0**. Two sliding-window implementations are provided:

| Method | Edge behavior | Output length | Intended use |
|---|---|---|---|
| `sliding_ncpr(seq, window)` | Truncates (strict windows only) | `N − window + 1` | Reference/statistics |
| `sliding_ncpr_edge_adaptive(seq, window, pad_mode)` | Pads both sides with `window // 2` neutral alanines | `N` (position-aligned) | Plotting |

The edge-adaptive variant is what `plot_ncpr()` uses, which is why the x-axis spans the full residue range with window *centers* aligned to residue indices. Padding with alanine is charge-neutral, so terminal windows are diluted rather than biased — a physically sound choice for IDP termini.

Rendering is the most elaborate of the three analyzers. Because NCPR is signed, the code implements a `_split_segment_by_zero()` routine that interpolates the exact zero-crossing point of every line segment and splits it into a red (positive, `#E64B35`) and blue (negative, `#4DBBD5`) sub-segment, paired with translucent `fill_between` regions against the dashed zero line. Tick density adapts to sequence length (interval 10 / 20 / 50 / 100 / 200 for lengths ≤100 / ≤200 / ≤500 / ≤1000 / beyond), and global matplotlib rcParams enforce a publication style: Arial, tick direction `in`, ticks on all four axes, 300 DPI.

Sources: [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L27-L51), [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L54-L100), [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L103-L160), [constants.py](pygamd_v_me_50_meal/constants.py#L75-L79)

## Aromaticity Analysis: `AromaticAnalyzer`

Aromaticity is the fraction of **π-stacking-capable residues (F, W, Y)** within the window — a direct proxy for the cation-π interactions widely implicated in condensate formation. The implementation mirrors the NCPR structure exactly: a static strict-window method, an edge-adaptive method that pads with alanine (aromatic count 0, correctly diluting terminal windows), and a plot method returning `(fig, ax, values)`.

The visualization is deliberately simpler — a single purple line (`#8E44AD`, no zero-crossing logic needed since values are non-negative) with a translucent area fill. The same adaptive tick logic and publication rcParams are duplicated across analyzers, making the three modules independently usable without cross-imports beyond the facade.

Sources: [aromatic_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/aromatic_analysis.py#L35-L56), [aromatic_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/aromatic_analysis.py#L76-L118)

## Hydrophobicity Analysis: `HydrophobicityAnalyzer`

The hydrophobicity module diverges architecturally in two ways. First, it does not hardcode its scale — it imports `HYDROPHOBICITY_LAMBDA` from `constants.py`, the *same* normalized λ values (range 0–1; W: 0.995, Y: 0.995, F: 0.922 at the hydrophobic extreme; E: 0.006, K: 0.059 at the polar extreme) that drive the coarse-grained interaction matrix via `Functions.cal_lambda_mat()`. The table also covers terminal variants (`A1`/`A2` suffixes), distinct-particle-type variants (`AD`-style suffixes), and RNA/DNA beads (`Ph`, `Su`, `Arb`, `Ab`…), so nucleic-acid components in mixed systems are analyzable too. Unknown residues fall back to the λ-table mean rather than raising.

Second, edge handling differs: instead of padding, it uses `np.convolve(..., mode='valid')`, producing `N − window + 1` values, then offsets the x-axis by `window // 2` to re-align window centers. Rendering uses a `LineCollection` with the `coolwarm` colormap keyed to the hydrophobicity values themselves, plus a colorbar labeled `Hydrophobicity (λ)` and a fixed y-limit of [0, 1].

> [!TIP]
> Because `plot_hydrophobicity` plots the model's λ parameters, regions of high hydrophobicity in the plot are literally the strongest attractive sites of the simulation's interaction potential — use this plot to rationalize why certain sequence regions nucleate condensate cores in contact-map results (see [Condensate Analyses](13-condensate-analyses-contact-map-density-clustering)).

> [!TIP]
> Note the length asymmetry across the three analyzers: NCPR and aromaticity return full-length arrays (edge padding), while hydrophobicity returns `N − window + 1` (valid convolution). If you need aligned arrays for correlation analysis, slice the first two to `N − window + 1` or post-process the hydrophobicity output.

Sources: [hydrophobicity_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/hydrophobicity_analysis.py#L5-L35), [hydrophobicity_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/hydrophobicity_analysis.py#L38-L84), [constants.py](pygamd_v_me_50_meal/constants.py#L9-L33), [Functions.py](pygamd_v_me_50_meal/Functions.py#L79-L92)

## Unified Facade and API Summary

`SequenceAnalyzer` composes the three analyzers under a shared default window (15, also recorded in `constants.SEQUENCE_ANALYSIS_DEFAULT`) and exposes three delegating `plot_*` methods. All plot methods follow the same contract: return `(fig, ax, values)` and save to `save_path` at 300 DPI when provided.

| Component | File | Descriptor | Value range | Charged/aromatic/λ assignment | Plot encoding |
|---|---|---|---|---|---|
| `NCPRAnalyzer` | `ncpr_analysis.py` | Net charge per residue | [−1, 1] | K, R = +1; D, E = −1 | Red/blue segments split at zero + fill |
| `AromaticAnalyzer` | `aromatic_analysis.py` | Aromatic fraction | [0, 1] | F, W, Y = 1 | Single purple line + fill |
| `HydrophobicityAnalyzer` | `hydrophobicity_analysis.py` | Mean λ | [0, 1] | 20-residue λ table (+ termini, RNA/DNA beads) | coolwarm colormap + colorbar |
| `SequenceAnalyzer` | `sequence_analyzer.py` | Facade | — | Delegates with shared `window=15` | — |

All three analyzers accept `str` or `list` sequence input (the padding branches detect the type explicitly), and each file includes a runnable `__main__` demonstration that loads a `{protein}_sequence.txt` file — the exact artifact emitted by `GetSequence.xml2sequence()`.

Sources: [sequence_analyzer.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/sequence_analyzer.py#L1-L24), [constants.py](pygamd_v_me_50_meal/constants.py#L81-L83), [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L163-L170), [aromatic_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/aromatic_analysis.py#L120-L130)

## How-To: Complete Analysis Workflow

```mermaid
flowchart TD
    A["1. Run simulation → trajectory XML frames"] --> B["2. CoordinatesProcessor(path, data).cal_xyz()"]
    B --> C["3. Sequence auto-extracted:<br/>{system}_sequence.txt written"]
    C --> D{"4. Choose entry point"}
    D --> E["Facade: SequenceAnalyzer(window=15)"]
    D --> F["Direct: NCPRAnalyzer() /<br/>AromaticAnalyzer() /<br/>HydrophobicityAnalyzer()"]
    E --> G["5. plot_ncpr / plot_aromaticity /<br/>plot_hydrophobicity(seq, save_path)"]
    F --> G
    G --> H["6. Collect (fig, ax, values)<br/>PNG saved at 300 DPI"]
```

A minimal post-simulation usage, consuming the pipeline-produced sequence file:

```python
from pygamd_v_me_50_meal.pygamd_analysis.sequence_analysis.sequence_analyzer import SequenceAnalyzer

# File written automatically by CoordinatesProcessor.cal_xyz():
# e.g. "hcGAS+MED1_sequence.txt" -> str(dict) keyed by molecule type
raw = open("hcGAS+MED1_sequence.txt").read()
seq_dict = eval(raw)                      # {'hcGAS': [['M', mass], ...], 'MED1': [...]}
hcGAS_seq = [res[0] for res in seq_dict["hcGAS"]]

analyzer = SequenceAnalyzer(window=15)
fig1, ax1, ncpr   = analyzer.plot_ncpr(hcGAS_seq,        save_path="hcGAS_NCPR.png",   title="hcGAS NCPR")
fig2, ax2, arom   = analyzer.plot_aromaticity(hcGAS_seq, save_path="hcGAS_arom.png")
fig3, ax3, hydro  = analyzer.plot_hydrophobicity(hcGAS_seq, save_path="hcGAS_hydro.png")
```

| Parameter | Location | Default | Effect |
|---|---|---|---|
| `window` | Constructor + per-call override | 15 | Sliding-window size; per-call value wins if passed |
| `pad_mode` | Edge-adaptive methods | `'edge'` | Only honored for numeric-array input; str/list always pad with `'A'` |
| `color_pos` / `color_neg` | `NCPRAnalyzer.__init__` | `#E64B35` / `#4DBBD5` | Positive/negative segment colors |
| `color` | `AromaticAnalyzer.__init__` | `#8E44AD` | Aromaticity line color |
| `save_path` | All plot methods | `None` | When set, saves 300 DPI PNG |

One integration caveat: the LLM agent layer in `agent/pygamd_analysis.py` exposes `process_coordinates`, contact map, Rg, topology, and RMSD as kernel functions, but does **not** register a sequence-analysis function — sequence profiling is a library-level API invoked directly, though the agent's `process_coordinates` triggers sequence extraction as its side effect (see [LLM Agent with Semantic Kernel](16-llm-agent-with-semantic-kernel)).

Sources: [sequence_analyzer.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/sequence_analyzer.py#L7-L24), [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L38-L51), [sequence_extractor.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_extractor.py#L33-L70), [agent/pygamd_analysis.py](pygamd_v_me_50_meal/agent/pygamd_analysis.py#L1-L139)

## Design Patterns and Cross-Module Relationships

```mermaid
classDiagram
    class SequenceAnalyzer {
        -window: int = 15
        +plot_ncpr(seq, save_path, title, window)
        +plot_aromaticity(seq, save_path, title, window)
        +plot_hydrophobicity(seq, save_path, title, window)
    }
    class NCPRAnalyzer {
        -color_pos: str
        -color_neg: str
        +sliding_ncpr(seq, window)$
        +sliding_ncpr_edge_adaptive(seq, window)$
        +plot_ncpr(seq, save_path, title, window)
    }
    class AromaticAnalyzer {
        -color: str
        +sliding_aromaticity(seq, window)$
        +sliding_aromaticity_edge_adaptive(seq, window)$
        +plot_aromaticity(seq, save_path, title, window)
    }
    class HydrophobicityAnalyzer {
        -lambda_dict: dict
        +calculate_hydrophobicity(seq, window)
        +plot_hydrophobicity(seq, save_path, title, window)
    }
    class Constants {
        HYDROPHOBICITY_LAMBDA
        AMINO_ACID_CHARGE
        SEQUENCE_ANALYSIS_DEFAULT
    }
    SequenceAnalyzer --> NCPRAnalyzer : composes
    SequenceAnalyzer --> AromaticAnalyzer : composes
    SequenceAnalyzer --> HydrophobicityAnalyzer : composes
    HydrophobicityAnalyzer --> Constants : imports λ table
    NCPRAnalyzer ..> Constants : charge model parity
    Constants ..> Functions : cal_lambda_mat / cal_charge_dict
```

Three patterns are verifiable in the code. **Facade composition**: `SequenceAnalyzer` holds one instance of each analyzer and delegates every call, adding no logic of its own. **Template-method duplication**: NCPR and aromaticity share identical skeleton code (rcParams configuration, edge-adaptive padding, adaptive ticks, `LineCollection` assembly), differing only in value assignment and rendering color strategy — a deliberate trade-off favoring module independence over DRY. **Single-source constants**: all amino-acid property tables live in `constants.py`, guaranteeing that analysis descriptors and force-field parameters cannot drift apart.

| Aspect | NCPR / Aromaticity | Hydrophobicity |
|---|---|---|
| Edge strategy | Padding (alanine), length-preserving | Valid convolution, length-reducing |
| Scale source | Hardcoded residue sets | `constants.HYDROPHOBICITY_LAMBDA` |
| Sign handling | Zero-crossing segment splitting (NCPR) | Non-negative, colormap-encoded |
| Color semantics | Categorical (red/blue, purple) | Continuous (coolwarm + colorbar) |
| Unknown-residue policy | Treated as 0 | Mean λ fallback |

Sources: [sequence_analyzer.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/sequence_analyzer.py#L10-L15), [ncpr_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/ncpr_analysis.py#L14-L33), [hydrophobicity_analysis.py](pygamd_v_me_50_meal/pygamd_analysis/sequence_analysis/hydrophobicity_analysis.py#L7-L10), [constants.py](pygamd_v_me_50_meal/constants.py#L75-L83)

## Related amino-acid property reference

The complete per-residue tables — λ hydrophobicity values for all 20 amino acids plus terminus- and particle-type variants, charge assignments, and σ volumes — are cataloged in the dedicated reference page [Amino Acid Constants and Parameter Reference](18-amino-acid-constants-and-parameter-reference). For how these λ values are consumed during model building rather than analysis, continue to [Coarse-Grained Force Field Models](7-coarse-grained-force-field-models); to see how the extracted sequences pair with structure-based metrics, proceed to [Rg, RMSD, RMSF Metrics](12-rg-rmsd-rmsf-metrics).
