

This page is your entry point to **ThermoIDP** — a system that predicts whether a single-letter change in a protein's sequence makes the protein more or less likely to clump together in water. It does this using only published amino-acid chemistry tables from 1978–1999, with **zero neural network training and zero required Python libraries**. Here you will learn what problem it solves, what its three runtimes are, how the pieces fit together, and where to go next.

Sources: [README.md](/README.md#L13-L24), [pyproject.toml](/pyproject.toml#L27)

![ThermoIDP Disordered-Protein Clumping Physics & Zero-Shot AI Fusion](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/main/docs/figures/thermoidp_hero.svg?raw=true)

## What Is ThermoIDP?

Most proteins fold into one rigid 3D shape, but roughly a third of human proteins are **intrinsically disordered proteins (IDPs)** — they stay loose and flexible in water, like strands of wet yarn. That flexibility helps cells send signals, but it carries a risk: in diseases like Alzheimer's (Amyloid-β42), ALS (TDP-43), and Parkinson's (α-Synuclein), a single amino-acid swap can turn loose strands into sticky plaques called **amyloid**. ThermoIDP computes a **free-energy score** (in kcal/mol) for any such mutation — a negative shift means the mutation makes clumping less favorable, a positive shift means more favorable.

Sources: [README.md](/README.md#L13-L24)

The scoring is derived entirely from four classic chemistry tables: **Wimley–White** (water-to-interface and water-to-octanol transfer energies), **Kyte–Doolittle** (hydropathy), **Chou–Fasman** (β-sheet propensity), and **Pace–Scholtz** (helix propensity and proline penalties). No parameters are fit to lab mutation data — this is why the project calls itself "zero-parameter" and "zero-shot": it never saw a training label.

Sources: [README.md](/README.md#L50-L53), [src/thermoidp/scales.py](/src/thermoidp/scales.py)

## Why It Exists: The Gap AI Models Leave Open

Modern protein-language models (pLMs) such as ESM-2, ESMC, GEMME, ProSST-2048, and VenusREM learn from millions of natural sequences and AlphaFold2 3D structures. That strategy works well for rigid proteins because evolution protects a fixed fold — but flexible proteins have no single fold to protect, so their sequences drift across species and AlphaFold2 assigns them **low confidence (pLDDT < 70)**. For these proteins, whether a swap causes clumping is fundamentally a **chemistry problem**, which is exactly the gap ThermoIDP fills as a complementary signal rather than a replacement.

Sources: [README.md](/README.md#L29-L36)

ThermoIDP's signature feature is **confidence-gated fusion**: the function `fuse_af2_gated` blends ThermoIDP chemistry into any AI model's scores *only* at sites where AlphaFold2 confidence is low (`pLDDT < 75`), using the gate weight `w = clip((75 − pLDDT)/25, 0, 1)`. At high-confidence sites, the AI score passes through untouched with **0% chemistry weight** — physics adjusts only where structure models admit uncertainty.

Sources: [README.md](/README.md#L48-L52), [src/thermoidp/fusion.py](/src/thermoidp/fusion.py#L1-L18)

## What You Get: Three Ways to Run It

The same scoring engine ships in three forms, all numerically matched to each other to within `1e-12` (and measured as low as `3.55e-15`). You can pick the one that fits your workflow without changing results.

Sources: [rust/README.md](/rust/README.md#L4-L6), [web/README.md](/web/README.md#L1-L5)

| Runtime | Location | Best For | Key Guarantee |
|---|---|---|---|
| **Pure Python SDK + CLI** (`thermoidp`) | `src/thermoidp/` | Scripting, notebooks, pipelines — installs with **zero dependencies** (Python 3.9+, stdlib only) | Reference implementation; auto-detects NumPy/Rust to speed up |
| **Rust accelerator** (`thermoidp-rs`) | `rust/` | Large libraries (millions of variants) + 3D simulation | `#![forbid(unsafe_code)]`, **78.8×–94.2×** faster, CALVADOS-2 Langevin MD & Zwanzig FEP |
| **Browser app** ([thermoidp.com](https://thermoidp.com)) | `web/` | No-install, device-only experimentation | Vite + React + TypeScript port of the engine, `< 2 ms` per mutation list |

Sources: [README.md](/README.md#L127-L133), [pyproject.toml](/pyproject.toml#L27-L33), [rust/README.md](/rust/README.md#L1-L8), [web/README.md](/web/README.md#L1-L5)

## How the Pieces Fit Together

At runtime, the Python package is the hub: `core.py` implements the scoring engine, `scales.py` holds the chemistry constants, `presets.py` bundles three canonical disease proteins with verified benchmark numbers, and `fusion.py` provides the AI blending rules. The engine probes its environment at import time — if NumPy is installed it uses the vectorized backend (`HAS_NUMPY`), if `thermoidp-rs` is installed it offloads to Rust (`HAS_RUST`) — and otherwise falls back gracefully to pure Python.

Sources: [src/thermoidp/core.py](/src/thermoidp/core.py#L1-L10), [src/thermoidp/core.py](/src/thermoidp/core.py#L47-L61)

```mermaid
flowchart TB
    subgraph scales["Chemistry Constants (scales.py)"]
        WW["Wimley-White 1996/1999"]
        KD["Kyte-Doolittle 1982"]
        CF["Chou-Fasman 1978"]
        PS["Pace-Scholtz 1998"]
    end

    subgraph python["Pure Python (thermoidp)"]
        CORE["core.py<br/>Scoring Engine<br/>O(L) + O(mk + m²)"]
        PRESETS["presets.py<br/>A4 / TADBP / SYUA"]
        FUSION["fusion.py<br/>fuse_plm_scores + fuse_af2_gated"]
        CLI["cli.py<br/>score / fuse / presets"]
    end

    subgraph optional["Optional Accelerators"]
        NUMPY["_numpy_backend.py<br/>(HAS_NUMPY)"]
        RUST["thermoidp-rs<br/>#![forbid(unsafe_code)]<br/>rayon + CALVADOS-2 MD (HAS_RUST)"]
    end

    WEB["web/ React + TypeScript<br/>thermoidp.com"]
    TESTS["tests/<br/>Cross-language parity"]

    scales --> CORE
    PRESETS --> CORE
    CORE --> CLI
    CORE -.-> NUMPY
    CORE -.-> RUST
    FUSION --> CORE
    CORE --> WEB
    TESTS -.->|"< 1e-12 parity"| CORE
    TESTS -.-> RUST
    TESTS -.-> WEB
```

Every arrow from the core engine outward terminates in code that has been parity-tested against it: the `tests/` folder contains dedicated parity suites for Python-vs-Rust (`test_parity.py`), Python-vs-TypeScript (`web/scripts/test_parity.ts`), API/CLI behavior, and the NumPy backend. This "one reference implementation, many mirrors" design is the project's core quality discipline.

Sources: [tests/](/tests), [web/scripts/test_parity.ts](/web/scripts/test_parity.ts), [rust/README.md](/rust/README.md#L46-L50)

## The Four Scoring Modes

The engine offers four modes of increasing physical detail, all exposed through a single `mode` argument. Beginners should start with the default and only reach for the others when needed — the README's own guidance is to "stick with the default scorer" for general runs.

Sources: [src/thermoidp/core.py](/src/thermoidp/core.py#L64-L75), [README.md](/README.md#L100-L105)

| Mode | Aliases | What It Computes | When to Use |
|---|---|---|---|
| `zs_additive` (default) | `additive` | Sliding-window sums of β-stacking, amphipathic-helix binding, minus a Debye-screened electrostatic barrier | General runs; fast and robust |
| `zs_2macro` | `2macro` | Two equilibrium macrostates with Boltzmann weights | Two-state competition analysis |
| `zs_3macro` | `3macro`, `3macro_seq` | Three macrostates (dry β-core / interfacial / amphipathic-α) | Finer state-resolution sequence scoring |
| `zs_3macro_cg` | `3macro_cg` | Adds CALVADOS-2 coarse-grained 3D simulation | Highest amyloid accuracy (ρ `0.5706`); sensitive on strongly positive proteins |

Sources: [src/thermoidp/core.py](/src/thermoidp/core.py#L64-L75), [README.md](/README.md#L50-L53), [README.md](/README.md#L100-L105)

## Preset Proteins: Ready-Made Disease Targets

To score a mutation, the engine needs a wild-type sequence. `presets.py` ships three canonical disordered proteins with their UniProt sequences, numbering offsets, and pre-verified ProteinGym benchmark correlations — so the 6-line quickstart example works out of the box with `PRESETS["A4_HUMAN"].sequence`.

Sources: [src/thermoidp/presets.py](/src/thermoidp/presets.py#L9-L27), [README.md](/README.md#L116-L124)

| Preset Key | Protein | Variants | Spearman ρ (`zs_additive`) | Assay Polarity |
|---|---|---:|---:|---|
| `A4_HUMAN` | Amyloid-β 42 (APP 672–713) | 14,811 | `0.4055` | `+1` (higher score = more nucleation) |
| `TADBP_HUMAN` | TDP-43 Low-Complexity Domain | 1,196 | `−0.7145` | `−1` (inverse toxicity readout) |
| `SYUA_HUMAN` | α-Synuclein (1–140) | 2,497 | — (see presets page) | — |

Sources: [src/thermoidp/presets.py](/src/thermoidp/presets.py#L30-L77)

> [!TIP]
> ThermoIDP's `dependencies = []` in `pyproject.toml` is not an accident — the engine, CLI, fusion math (including exact Spearman correlation), and CSV handling are all implemented in the Python standard library, which is why it installs instantly anywhere Python 3.9+ runs. NumPy and Rust are strictly optional accelerators detected at import time.

## Headline Results and Honest Limits

On the **3 disordered amyloid benchmarks** of ProteinGym v1.3 (Amyloid-β42, TDP-43, α-Synuclein; 18,504 mutations), ThermoIDP ranks **#1 of 97** models with Spearman ρ `0.5382` from sequence chemistry alone and `0.5706` with the 3D scorer. Blending it into AI models also helps across all 217 studies: `ESMC-600M` gains `+0.0107` (5.5σ) and `ESM2-650M` gains `+0.0101` (5.2σ).

Sources: [README.md](/README.md#L80-L98)

Equally important, the project documents where it *fails*: it is **not** a solo tool for rigid enzymes (its all-217 average signed ρ is `+0.1254`, far below top AI models), and the 3D macrostate scorer can mis-switch state on strongly positive proteins. The README's "Honest Limits" section exists so beginners calibrate expectations correctly before running experiments.

Sources: [README.md](/README.md#L100-L105)

## Suggested Reading Path

This overview gave you the map; the catalog walks the territory in a deliberate order. After this page, the recommended path is:

1. **[Quick Start](2-quick-start)** — install the package and run your first scored mutations in six lines of Python.
2. **[CLI Reference](3-cli-reference)** — drive the tool from the terminal with `score`, `fuse`, and `presets` subcommands.
3. **[Preset Proteins and Scoring Modes](4-preset-proteins-and-scoring-modes)** — pick the right starting sequence and mode for your experiment.
4. **[Browser Demo Walkthrough](5-browser-demo-walkthrough)** — see the same engine run live at thermoidp.com with zero installation.

Once you are comfortable, the **Deep Dive** track explains *why* it works: start with **[Architecture Overview](6-architecture-overview)**, then follow the four engine families — Physics Scoring Engine ([Chemistry Scales Reference](7-chemistry-scales-reference) → [Incremental Mutation Scoring Algorithm](10-incremental-mutation-scoring-algorithm)), Zero-Shot AI Fusion ([pLM Score Blending Rules](11-plm-score-blending-rules)), Rust Accelerator ([Safe Rust Performance Design](13-safe-rust-performance-design)), and Web Frontend ([TypeScript Engine Parity](18-typescript-engine-parity)) — and finish with **[Cross-Language Parity Testing](20-cross-language-parity-testing)** and **[Results Interpretation and Honest Limits](23-results-interpretation-and-honest-limits)** to understand how correctness and honesty are enforced.

Sources: [README.md](/README.md#L106-L131), [src/thermoidp/cli.py](/src/thermoidp/cli.py#L1-L7)

> [!TIP]
> Everything ThermoIDP publishes is reproducible: the full 217-study scores, baselines, and SHA256 checksums live in the GitHub Release `v0.1.0-eval-artifacts`, and the paper DOI (10.5281/zenodo.24708774) documents the methodology — useful anchors when you later compare your own runs against the benchmarks.