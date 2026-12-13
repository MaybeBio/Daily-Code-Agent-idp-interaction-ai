

This page introduces the two things you will interact with most often as a ThermoIDP user: the **built-in preset proteins** (three experimentally characterized amyloid/intrinsically-disordered proteins with published deep-mutational-scan benchmarks) and the **scoring modes** (`zs_additive`, `zs_2macro`, `zs_3macro`, `zs_3macro_cg`) that determine *how* the physics engine turns a mutation into a number. By the end you will know which preset to pick, why each preset carries its own coordinate offset, and which mode to pass to `--mode` in the CLI.

Sources: [presets.py](/src/thermoidp/presets.py#L1), [core.py](/src/thermoidp/core.py#L1-L10)

## Where Presets Live: The `PresetProtein` Data Model

Everything preset-related lives in a single, dependency-free module: `src/thermoidp/presets.py`. Each preset is a frozen dataclass so it is immutable and hashable — you can treat presets as constant reference data rather than configuration. The fields are chosen so that a preset is self-describing: it knows its UniProt identity, its source DMS experiment, its sequence, its numbering convention, and its verified benchmark correlations.

![thermoidp hero](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/main/docs/figures/thermoidp_hero.svg?raw=true)

| Field | Type | Meaning for you as a user |
|---|---|---|
| `key` / `uniprot_id` | `str` | Canonical registry key, e.g. `A4_HUMAN` |
| `name` / `short_name` | `str` | Human-readable name (`"Abeta42"`, `"TDP-43 LCD"`) |
| `dms_id` | `str` | ProteinGym v1.3 dataset identifier (e.g. `A4_HUMAN_Seuma_2022`) |
| `sequence` | `str` | The wild-type amino-acid sequence the engine scores against |
| `domain_range` / `uniprot_start` | `str` / `int` | Which slice of the full UniProt protein this sequence covers |
| `assay_polarity` | `int` | `+1`: higher score = higher DMS score; `-1`: inverse toxicity readout |
| `n_variants` | `int` | Size of the published DMS dataset used for benchmarking |
| `zs_additive_spearman` / `zs_3macro_cg_spearman` | `float` | Verified zero-shot Spearman ρ on that dataset, per scoring mode |
| `example_mutations` | `Tuple[str, ...]` | Ready-to-run mutation examples (e.g. `E22G`, `A53T`) |
| `example_offset` | `int` | The 1-based residue numbering the examples assume |
| `notes` | `str` | Provenance and numbering guidance from the source paper |

Sources: [presets.py](/src/thermoidp/presets.py#L9-L28)

## The Three Built-in Presets

The registry `PRESETS` is a plain `Dict[str, PresetProtein]` containing exactly three proteins, each tied to a published deep mutational scanning (DMS) study. These are the same proteins used to produce the repository's headline benchmark numbers, so every preset doubles as a *self-test fixture*: if you score `A4_HUMAN` in `zs_additive` mode over its DMS file, you should reproduce the stored ρ value.

| Preset key | Protein | Domain | DMS source (dms_id) | Variants | ZS_Additive ρ | ZS_3Macro_CG ρ | Polarity | Default offset | Example mutations |
|---|---|---|---|---|---|---|---|---|---|
| `A4_HUMAN` | Amyloid-beta 42 (APP 672–713) | 672–713 | Seuma 2022 (`A4_HUMAN_Seuma_2022`) | 14,811 | +0.4055 | +0.4747 | +1 | 1 | `E22G`, `A21G`, `D23N`, `E22G:D23N` |
| `TADBP_HUMAN` | TDP-43 Low-Complexity Domain | 267–414 | Bolognesi 2019 (`TADBP_HUMAN_Bolognesi_2019`) | 1,196 | −0.7145 | −0.7241 | −1 | 267 | `A321V`, `M337V`, `Q331K` |
| `SYUA_HUMAN` | Alpha-Synuclein (1–140) | 1–140 | Newberry 2020 (`SYUA_HUMAN_Newberry_2020`) | 2,497 | +0.4945 | +0.5131 | +1 | 1 | `A53T`, `A30P`, `E46K`, `G51D` |

Sources: [presets.py](/src/thermoidp/presets.py#L30-L101), [cli.py](/src/thermoidp/cli.py#L257-L265)

Each preset's `notes` field records the exact experimental context. For example, `A4_HUMAN` notes that its DMS is a yeast DHFR *nucleation* assay (796 singles + 14,015 doubles), while `SYUA_HUMAN` notes its toxicity signal is driven by amphipathic membrane-interface helix formation — the physical channel the `g_hel_a` potential in the engine models. This matters because it tells you *which physical mechanism the score is probing* for each protein, not just which sequence is loaded.

Sources: [presets.py](/src/thermoidp/presets.py#L44-L49), [presets.py](/src/thermoidp/presets.py#L96-L99)

> [!TIP]
> `TADBP_HUMAN`'s negative Spearman values (−0.71) are **expected, not a bug**. Its field `assay_polarity=-1` marks an *inverse toxicity readout*: in the Bolognesi yeast assay, more solid cross-beta aggregation *reduces* toxicity, so the biophysical score correlates inversely with the measured DMS score. The magnitude (0.71–0.72) is what indicates predictive strength.

Sources: [presets.py](/src/thermoidp/presets.py#L21), [presets.py](/src/thermoidp/presets.py#L70-L75)

## Aliases: Looking Up Presets Without Exact Keys

You rarely need to type `TADBP_HUMAN`. A private alias map normalizes case and accepts common shorthands — including the DMS dataset IDs themselves — before falling back to a helpful error listing all valid keys. The public entry point is `get_preset(name)`, which strips whitespace, lowercases, and resolves through `_ALIASES`.

| You can type… | …and get |
|---|---|
| `a4`, `abeta`, `abeta42`, `a4_human_seuma_2022` | `A4_HUMAN` |
| `tdp43`, `tdp-43`, `tadbp`, `tadbp_human_bolognesi_2019` | `TADBP_HUMAN` |
| `asyn`, `alpha-synuclein`, `alphasyn`, `syua_human_newberry_2020` | `SYUA_HUMAN` |

Sources: [presets.py](/src/thermoidp/presets.py#L103-L131)

## The Four Scoring Modes

Scoring modes are selected through a single string. Internally, `_MODE_ALIASES` normalizes your input (`"additive"` → `"zs_additive"`, `"3macro"` → `"zs_3macro"`, …), and `_normalize_mode` raises a clear `ValueError` listing the four valid canonical names if you mistype. The engine module's own docstring defines the contract: the same physics precomputation feeds all four modes, which differ only in how the macrostate free energies are combined into the final score.

| Mode | CLI `--mode` value | Accepted aliases | What the score is | Use when… |
|---|---|---|---|---|
| ZS_Additive | `zs_additive` (default) | `additive` | Sum of three channels: `d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec` | You want the simplest, most interpretable linear readout |
| ZS_2Macro | `zs_2macro` | `2macro` | Boltzmann-weighted 2-state macrostate free energy (log-sum-exp combination of beta-window potentials) | You want equilibrium weighting between two assembly states |
| ZS_3Macro | `zs_3macro` | `zs_3macro_seq`, `3macro`, `3macro_seq` | Boltzmann-weighted 3-state macrostate free energy (`d_f_3macro`) | Sequence-only benchmarking (matches `zs_3macro_seq` alias) |
| ZS_3Macro_CG | *not in CLI choices* | `zs_3macro_cg`, `3macro_cg` | 3-macrostate score with an optional CALVADOS-2 coarse-grained gate (`gate_cg=True` by default) | API use reproducing the headline `zs_3macro_cg_spearman` numbers |

Sources: [core.py](/src/thermoidp/core.py#L1-L10), [core.py](/src/thermoidp/core.py#L64-L75), [core.py](/src/thermoidp/core.py#L429-L434), [cli.py](/src/thermoidp/cli.py#L284-L290)

The additive identity is documented directly on the breakdown dataclass: in `zs_additive` mode, `score == d_phi_mix_beta + d_phi_amph_alpha + d_neg_core_elec`, and the residue-level fields decompose exactly into the published physical-chemistry tables (Kyte–Doolittle hydropathy, Wimley–White octanol/interface transfer, Chou–Fasman beta propensity, Pace–Scholtz helix propensity, proline penalty, and the Debye-Hückel charge-stacking term). The macrostate modes instead collapse their beta-window potentials into a single equilibrium free energy shift using the numerically-stable `_lse2`/`_lse3` log-sum-exp helpers, and the wild-type summary carries the corresponding Boltzmann population weights (`P_dry_wt`, `P_int_wt`, `P_amph_wt`, `P_beta_wt`).

Sources: [core.py](/src/thermoidp/core.py#L108-L121), [core.py](/src/thermoidp/core.py#L209-L220), [core.py](/src/thermoidp/core.py#L80-L105)

The following diagram shows how a preset flows through the engine to a scored variant, and where the mode selection branches. (Prerequisite: a "macrostate" here is one of the engine's precomputed equilibrium assembly states — dry/in-contact/mixed cross-beta windows plus the amphipathic-helix channel; a mode decides how those state free energies are combined.)

```mermaid
flowchart LR
    subgraph PresetLayer["Preset layer (presets.py)"]
        PR["PRESETS registry<br/>A4_HUMAN / TADBP_HUMAN / SYUA_HUMAN"]
        AL["_ALIASES<br/>tdp43, asyn, abeta…"]
        GP["get_preset(name)"]
    end
    subgraph CLILayer["CLI layer (cli.py)"]
        SC["thermoidp score<br/>--preset --mode"]
        LS["thermoidp presets<br/>--format table/json"]
    end
    subgraph Engine["Engine (core.py)"]
        WT["ThermoIDPPredictor<br/>WT precompute O(L):<br/>g_mix_b / g_hel_a / electrostatics"]
        MD{"mode"}
        A1["zs_additive:<br/>ΔΦ_mix + ΔΦ_amph + ΔE_elec"]
        A2["zs_2macro / zs_3macro:<br/>Boltzmann ΔF (LSE)"]
        A3["zs_3macro_cg:<br/>+ CALVADOS-2 gate"]
        OUT["MutationScore +<br/>BiophysicalBreakdown"]
    end
    PR --> GP
    AL --> GP
    GP -->|"sequence + example_offset"| SC
    LS --> PR
    SC --> WT --> MD
    MD --> A1 & A2 & A3 --> OUT
```

Sources: [presets.py](/src/thermoidp/presets.py#L124-L131), [core.py](/src/thermoidp/core.py#L437-L501)

Every `MutationScore` result records `mode` alongside its score, and always carries *all* channel deltas (`d_phi_dry_beta`, `d_phi_int_beta`, `d_phi_mix_beta`, `d_phi_amph_alpha`, `d_neg_core_elec`, `d_f_3macro`) plus the full scale-level `BiophysicalBreakdown` regardless of which mode produced the headline number. This design means you can switch modes without losing any intermediate physics — you simply re-read a different field of the same result object.

Sources: [core.py](/src/thermoidp/core.py#L162-L198)

## Using Presets and Modes from the CLI

The `score` command accepts exactly one of `--seq`, `--fasta`, or `--preset` (`_resolve_sequence` enforces this). When `--preset` is used, the CLI automatically returns the preset's sequence *and* its `example_offset`, so mutation strings like `E22G` are interpreted with the correct numbering without any extra flags. The same preset/mode interface is available on the `fuse` command for on-the-fly ThermoIDP scoring of a pLM-scored CSV.

Key `thermoidp score` flags for this page:

| Flag | Default | Purpose |
|---|---|---|
| `--preset A4_HUMAN` | none | Load a built-in preset (implies its default offset) |
| `--offset N` | preset's `example_offset`, else 1 | Override 1-based coordinate of the first residue |
| `--mode` | `zs_additive` | One of `zs_additive`, `zs_2macro`, `zs_3macro` |
| `--scan-all` | off | Score all 19×L single substitutions |
| `--components` | off | Include the full `BiophysicalBreakdown` scale columns |
| `--backend` | `auto` | `auto` / `pure` / `numpy` / `rust` compute backend |

Sources: [cli.py](/src/thermoidp/cli.py#L29-L40), [cli.py](/src/thermoidp/cli.py#L277-L300), [cli.py](/src/thermoidp/cli.py#L303-L329)

Typical invocations at a glance:

```bash
# Score known familial-AD mutations on Abeta42, additive mode (default)
thermoidp score E22G A21G D23N E22G:D23N --preset A4_HUMAN

# Same protein, macrostate mode, full channel decomposition as CSV
thermoidp score E22G --preset A4_HUMAN --mode zs_3macro --components --format csv

# Enumerate every possible single mutant of TDP-43 LCD
thermoidp score --preset TADBP_HUMAN --scan-all -o tdp43_scan.csv

# Inspect all presets: lengths, benchmark ρ, example mutations
thermoidp presets
thermoidp presets --format json   # machine-readable, includes sequences
```

The `presets` subcommand prints the registry as a table — preset key, sequence length, domain range, both benchmark Spearman columns, and the first four example mutations — or as JSON including the raw sequences, which is handy for scripting.

Sources: [cli.py](/src/thermoidp/cli.py#L235-L266), [cli.py](/src/thermoidp/cli.py#L331-L334)

> [!TIP]
> Offsets are the #1 beginner pitfall. `A4_HUMAN` accepts two numbering conventions: `--offset 1` for standard Aβ42 numbering (`E22G`, the Arctic mutation) or `--offset 672` for full APP numbering (`E693G`). TDP-43 users similarly choose between `--offset 267` (UniProt ALS numbering, `A321V`) and `--offset 1` (LCD-local numbering, `A55V`). The preset default (`example_offset`) matches the first convention; the engine validates wild-type residues against your offset, so a wrong offset fails loudly with a "WT residue mismatch" error rather than silently scoring the wrong site.

Sources: [cli.py](/src/thermoidp/cli.py#L33-L35), [presets.py](/src/thermoidp/presets.py#L44-L49), [presets.py](/src/thermoidp/presets.py#L70-L75), [core.py](/src/thermoidp/core.py#L296-L306)

## Why These Particular Presets and Modes?

The three presets were not chosen at random: they are the IDP/amyloid systems for which *zero-parameter* physics scores have published, verifiable correlations in ProteinGym v1.3, and the two stored Spearman columns correspond to the two flagship modes (`zs_additive` and `zs_3macro_cg`). No DMS training labels are used anywhere — the chemistry tables underpinning all four modes come strictly from pre-DMS primary literature (1978–1999) plus CALVADOS-2 (2023) and TOP-IDP (2008) parameters, which is what makes every ρ in the preset table a genuine zero-shot result.

Sources: [scales.py](/src/thermoidp/scales.py#L1-L24), [presets.py](/src/thermoidp/presets.py#L1)

A useful mental model of the repository layout for everything covered on this page:

```
src/thermoidp/
├── presets.py   ← PresetProtein, PRESETS registry, aliases, get_preset()
├── scales.py    ← 9 published chemistry tables (KD, WW-OCT, WW-IF, CF, Pace…)
├── core.py      ← ThermoIDPPredictor, 4 scoring modes, MutationScore result
├── cli.py       ← thermoidp score / fuse / presets subcommands
└── __init__.py  ← public exports: PRESETS, get_preset, score_mutations…
```

Sources: [presets.py](/src/thermoidp/presets.py#L30-L31), [scales.py](/src/thermoidp/scales.py#L37-L120), [core.py](/src/thermoidp/core.py#L64-L75), [cli.py](/src/thermoidp/cli.py#L269-L336)

## Suggested Reading Progression

You arrived here from the command-line overview, so you now know *what* to pass to `--preset` and `--mode`. The logical next steps:

- Try it live in the UI: [Browser Demo Walkthrough](5-browser-demo-walkthrough)
- Understand exactly which chemistry feeds each energy channel: [Chemistry Scales Reference](7-chemistry-scales-reference) and [Additive Energy Channels](8-additive-energy-channels)
- Go one level deeper on the macrostate combination the `zs_2macro`/`zs_3macro` modes perform: [Macrostate Potentials and Boltzmann Weights](9-macrostate-potentials-and-boltzmann-weights)
- Blend these scores with protein-language-model predictions: [pLM Score Blending Rules](11-plm-score-blending-rules)
- Learn how the CALVADOS-2 gate behind `zs_3macro_cg` is simulated: [CALVADOS-2 Langevin Dynamics](15-calvados-2-langevin-dynamics)
