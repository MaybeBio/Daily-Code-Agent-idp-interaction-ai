

The `thermoidp` command-line interface (CLI) is a single executable that ships with the Python package and exposes the entire ThermoIDP scoring engine without writing any Python code. It has exactly **three subcommands** — `score`, `fuse`, and `presets` — covering mutation free-energy scoring, zero-shot AI-score fusion, and built-in protein discovery. The CLI is built entirely on the standard library `argparse` module with zero required dependencies, so it works immediately after install.

![ThermoIDP Disordered-Protein Clumping Physics & Zero-Shot AI Fusion](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/main/docs/figures/thermoidp_hero.svg?raw=true)

This page is a complete reference for every flag, default, and output format of the CLI. If you want a guided tour instead, start with [Quick Start](2-quick-start); for the deeper physics behind what `score` computes, continue to [Preset Proteins and Scoring Modes](4-preset-proteins-and-scoring-modes).

Sources: [cli.py](/src/thermoidp/cli.py#L1-L7), [pyproject.toml](/pyproject.toml#L49-L50)

## Installing and Running the CLI

The package registers a console entry point named `thermoidp` that calls the `main()` function in `thermoidp.cli`, so installation is the only setup step. Because the core package has no dependencies, even `pip install thermoidp` completes instantly; adding the optional `[fast]` extra pulls in the Rust accelerator `thermoidp-rs` for a 78×–94× speed boost that is selectable via the `--backend` flag.

There are three equivalent ways to invoke the tool, all verified by the test suite:

| Invocation style | Command | When to use |
|---|---|---|
| Installed script | `thermoidp score ...` | Normal use after `pip install thermoidp` |
| Ephemeral run | `uvx thermoidp score --preset A4_HUMAN E22G` | Try it with zero installation |
| Module execution | `python -m thermoidp.cli --version` | Scripting, debugging, or when scripts are not on `PATH` |

Every run returns exit code `0` on success; input errors terminate with a descriptive `Error:` message via `SystemExit`.

Sources: [pyproject.toml](/pyproject.toml#L43-L50), [test_api_cli.py](/tests/test_api_cli.py#L152-L159), [README.md](/README.md#L119-L127), [cli.py](/src/thermoidp/cli.py#L339-L342)

## Command Map: Which Subcommand Do I Need?

The three subcommands form a natural progression: explore presets first, score mutations second, and fuse with AI scores last. The flowchart below shows the decision path a beginner should follow:

```mermaid
flowchart TD
    Start([Have a protein + mutations?]) --> Q1{Protein is a built-in<br/>amyloid/IDP preset?}
    Q1 -- Yes --> P["thermoidp presets<br/>(discover key, length, benchmarks)"]
    P --> S
    Q1 -- No --> S["thermoidp score<br/>--seq / --fasta / --preset"]
    S --> Q2{Have pLM scores<br/>(ESM-2, GEMME...)?}
    Q2 -- No --> Done([Read table/CSV/JSON output])
    Q2 -- Yes --> F["thermoidp fuse<br/>--plm-col (optional --plddt-col)"]
    F --> Done
```

Use `presets` to look up what is available, `score` for pure physics-based free-energy changes, and `fuse` when you already have protein-language-model (pLM) scores in a CSV and want chemistry blended in.

Sources: [cli.py](/src/thermoidp/cli.py#L269-L336), [README.md](/README.md#L12-L20)

## `thermoidp presets` — List Built-In Proteins

The `presets` subcommand prints the three built-in benchmark proteins with their sequence lengths, UniProt domain ranges, verified Spearman correlations, and example mutations. The default output is a fixed-width table; pass `--format json` to get a machine-readable payload that additionally includes UniProt IDs, DMS dataset identifiers, variant counts, and full wild-type sequences.

```bash
thermoidp presets                 # human-readable table
thermoidp presets --format json   # full metadata as JSON
```

The table columns map directly to the fields stored in each `PresetProtein` dataclass:

| Column | Meaning | Example value |
|---|---|---|
| `Preset` | Canonical key used by `--preset` | `A4_HUMAN` |
| `Length` | Wild-type sequence length in residues | `42` |
| `Domain` | UniProt domain range | `672-713` |
| `ZS_Add rho` | Spearman ρ of the default additive scorer | `+0.4055` |
| `3Macro+CG` | Spearman ρ of the 3-macrostate coarse-grained scorer | `+0.4747` |
| `Examples` | First four example mutations | `E22G, A21G, D23N, E22Q` |

Sources: [cli.py](/src/thermoidp/cli.py#L235-L266), [cli.py](/src/thermoidp/cli.py#L331-L334)

### The Three Presets and Their Aliases

You do not need to memorize the canonical keys — `get_preset` performs a **case-insensitive alias lookup**, so `--preset abeta42`, `--preset tdp-43`, and `--preset alpha-synuclein` all resolve correctly. An unknown name raises a `KeyError` that lists every valid option.

| Canonical key | Protein | Length | Example offset | Accepted aliases (subset) |
|---|---|---|---|---|
| `A4_HUMAN` | Amyloid-beta 42 (APP 672-713) | 42 | 1 | `a4`, `abeta`, `abeta42` |
| `TADBP_HUMAN` | TDP-43 Low-Complexity Domain (267-414) | 148 | 267 | `tadbp`, `tdp43`, `tdp-43` |
| `SYUA_HUMAN` | Alpha-Synuclein (1-140) | 140 | 1 | `syua`, `asyn`, `alpha-synuclein` |

> [!TIP]
> Notice the `example_offset` column: TDP-43 defaults to **offset 267** (UniProt numbering, so `M337V` is the famous ALS mutation), while Amyloid-β42 uses **offset 1** (so `E22G` is the Arctic mutation). If you load your own sequence with `--seq` or `--fasta`, the offset defaults to 1 instead — more on this in the next section.

Sources: [presets.py](/src/thermoidp/presets.py#L30-L101), [presets.py](/src/thermoidp/presets.py#L103-L130), [test_api_cli.py](/tests/test_api_cli.py#L26-L35)

## `thermoidp score` — Score Mutations

This is the workhorse subcommand. It accepts mutations as free positional arguments (single-point like `E22G` or multi-point like `E22G:D23N`, comma-separated tokens are also split automatically), can enumerate **all 19 × L single substitutions** with `--scan-all`, or score an entire deep-mutational-scan (DMS) CSV with `--input-csv`.

Sources: [cli.py](/src/thermoidp/cli.py#L74-L90), [cli.py](/src/thermoidp/cli.py#L277-L300)

### Step 1: Provide Exactly One Wild-Type Source

Every scoring run needs the wild-type sequence, and the CLI enforces a strict "exactly one" rule — providing zero or multiple of `--seq`, `--fasta`, and `--preset` aborts with `Error: provide exactly one of --seq, --fasta, or --preset.`

| Flag | Input format | Notes |
|---|---|---|
| `--seq` | Raw amino-acid string, e.g. `"DAEFRHDSGY..."` | Fastest for short proteins |
| `--fasta` | Path to a FASTA text file | Header lines are stripped automatically |
| `--preset` | Preset key or alias, e.g. `A4_HUMAN` | Also sets the default coordinate offset |

Sources: [cli.py](/src/thermoidp/cli.py#L29-L40), [cli.py](/src/thermoidp/cli.py#L280-L282)

### Step 2: Understand the Coordinate Offset

Mutation names like `E22G` are interpreted at position `WT-residue + offset − 1`. The `--offset` flag overrides this, with a sensible fallback chain: **your `--offset` wins, otherwise the preset's default (e.g. 267 for TDP-43), otherwise 1**. This means `--preset TADBP_HUMAN M337V` "just works" with UniProt numbering, while custom sequences default to ordinary 1-based numbering.

Sources: [cli.py](/src/thermoidp/cli.py#L45), [cli.py](/src/thermoidp/cli.py#L283), [presets.py](/src/thermoidp/presets.py#L44-L49)

### Step 3: Choose a Scoring Mode

Three zero-parameter physics modes are available; the default `zs_additive` is recommended for general runs (see the "Honest Limits" discussion in the README for why).

| Mode | What it computes | Default? |
|---|---|---|
| `zs_additive` | Sliding-window additive free-energy channels | ✅ Yes |
| `zs_2macro` | Two-macrostate partition comparison | — |
| `zs_3macro` | Three-macrostate comparison (best on amyloid benchmarks) | — |

Sources: [cli.py](/src/thermoidp/cli.py#L284-L290), [README.md](/README.md#L86-L87)

### Step 4: Pick an Output Format

With no flags, results print as an aligned table showing the total score and its three dominant energy channels (`dPhi_mixB` β-sheet stacking, `dPhi_amphA` amphipathic helix binding, `dNeg_elec` electrostatic barrier, plus `dCharge`). Three formats are supported for both stdout and files:

| `--format` | Stdout behavior | File behavior (`-o`) |
|---|---|---|
| `table` | Aligned text columns with energy breakdown | CSV file (breakdown columns only if `--components`) |
| `csv` | Full CSV with header row to stdout | CSV file; `.json` file suffix forces JSON |
| `json` | Pretty-printed JSON array of full result objects | JSON file (also triggered by a `.json` output suffix) |

Writing to a file with `-o` creates missing parent directories automatically and finishes with a confirmation line like `Scored 2 variants -> results.csv`.

Sources: [cli.py](/src/thermoidp/cli.py#L92-L139), [cli.py](/src/thermoidp/cli.py#L294-L299)

### Complete Option Table for `score`

| Option | Default | Description |
|---|---|---|
| `mutations ...` (positional) | — | Mutations like `E22G A21G E22G:D23N`; required unless `--scan-all` or `--input-csv` |
| `--seq / --fasta / --preset` | — | WT source (exactly one required) |
| `--offset` | `1` or preset default | 1-based coordinate of first residue |
| `--mode` | `zs_additive` | `zs_additive`, `zs_2macro`, or `zs_3macro` |
| `--scan-all` | off | Score all 19 × L single substitutions |
| `--input-csv` | — | DMS CSV or `.csv.gz` to score |
| `--mutant-col` | `mutant` | Mutation column name in the input CSV |
| `--score-col` | `thermoidp_score` | Output score column name for CSV mode |
| `--components` | off | Include the full biophysical scale breakdown |
| `--no-validate-wt` | off | Skip the WT-residue identity check |
| `--backend` | `auto` | `auto`, `pure`, `numpy`, or `rust` |
| `--format` | `table` | `table`, `csv`, or `json` |
| `-o, --output` | — | Output file path (parents auto-created) |

Sources: [cli.py](/src/thermoidp/cli.py#L277-L300)

### Worked Examples

```bash
# 1. Score famous Alzheimer's mutations on the built-in Aβ42 preset
thermoidp score --preset A4_HUMAN E22G D23N F19P I31D

# 2. Scan every possible single mutant of alpha-synuclein as JSON
thermoidp score --preset SYUA_HUMAN --scan-all --format json

# 3. Score a DMS spreadsheet, keeping per-channel physics components
thermoidp score --preset TADBP_HUMAN --input-csv variants.csv.gz \
    --components --format csv -o scored_variants.csv

# 4. Your own protein from a FASTA file (offset 1 numbering)
thermoidp score --fasta my_protein.fasta A10V L45P --format table
```

Example 3 highlights two conveniences: gzip-compressed CSVs are read transparently, and the zero-leakage guarantee means the physics scores are **bitwise identical regardless of any experimental score columns** in your input file — the scorer never peeks at your assay data.

Sources: [test_api_cli.py](/tests/test_api_cli.py#L56-L107), [cli.py](/src/thermoidp/cli.py#L47-L70)

## `thermoidp fuse` — Blend pLM Scores with Physics

The `fuse` subcommand implements zero-shot fusion: it reads a CSV that already contains protein-language-model scores and adds a chemistry-informed fused score column. Nothing is trained and no labels are touched — this is why the repository's tests verify that corrupted experimental columns leave the physics output bitwise unchanged.

```mermaid
flowchart LR
    A["Input CSV<br/>(mutant, plm, ...)"] --> B{--thermo-col given?}
    B -- Yes --> C["Use precomputed<br/>ThermoIDP column"]
    B -- No --> D["Score mutants on the fly<br/>(--seq/--fasta/--preset)<br/>adds thermoidp_score column"]
    C --> E{--plddt-col given?}
    D --> E
    E -- Yes --> F["fuse_af2_gated<br/>pLDDT-disorder gate<br/>(alpha, cutoff, scale)"]
    E -- No --> G["fuse_plm_scores<br/>fixed/unsupervised weight"]
    F --> H["Output CSV<br/>+ thermoidp_fused_score"]
    G --> H
```

Sources: [cli.py](/src/thermoidp/cli.py#L142-L232), [test_api_cli.py](/tests/test_api_cli.py#L56-L98)

### Sourcing the Physics Scores

`fuse` needs a ThermoIDP score for every row, and offers two paths. If your CSV already has one, point `--thermo-col` at it. Otherwise provide a WT source (`--seq`/`--fasta`/`--preset`, exactly one) plus `--mutant-col`, and the tool scores each mutation on the fly, appending the fresh scores as a new `thermoidp_score` column in the output.

Sources: [cli.py](/src/thermoidp/cli.py#L152-L168), [cli.py](/src/thermoidp/cli.py#L203-L215)

### Ungated vs. pLDDT-Gated Fusion Parameters

The behavior splits on one decision: whether you supply `--plddt-col`. Gated fusion keeps high-confidence (folded) regions untouched and injects chemistry only where AlphaFold2 confidence is low, which matches the disorder-gating rule `w = clip((75 − pLDDT)/25, 0, 1)`.

| Parameter | Default | Applies to | Meaning |
|---|---|---|---|
| `--plm-col` | *required* | Both | Column with pLM/MSA scores |
| `--weight` | `0.20` | Ungated | Fixed chemistry weight in the blend |
| `--standardize` | `zscore` | Ungated | Score standardization: `zscore`, `rank`, or `none` |
| `--alpha` | `0.70` | Gated | Disorder-gated coupling strength |
| `--plddt-cutoff` | `75.0` | Gated | pLDDT above which the gate closes (0% chemistry) |
| `--plddt-scale` | `25.0` | Gated | Soft transition width of the gate |
| `--gate-mode` | `per_mutant` | Gated | Gate per mutation site or once per assay |
| `--sign-mode` | `unsupervised_corr` | Both | Sign alignment strategy |
| `--output-col` | `thermoidp_fused_score` | Both | Name of the appended result column |

Blank pLM cells are treated as missing (NaN) rather than crashing, so partial-score datasets fuse cleanly.

Sources: [cli.py](/src/thermoidp/cli.py#L304-L328), [cli.py](/src/thermoidp/cli.py#L170-L200), [README.md](/README.md#L45)

### Worked Examples

```bash
# Ungated: blend an ESM-2 score column at weight 0.20
thermoidp fuse dms_scores.csv --preset A4_HUMAN --plm-col esm_score -o fused.csv

# Gated: let AF2 pLDDT decide where chemistry applies
thermoidp fuse dms_scores.csv --preset A4_HUMAN \
    --plm-col esm_score --plddt-col plddt -o gated.csv
```

The gated run prints a one-line summary containing three diagnostics: the sample correlation `r_bt` between the two blended signals, `mean_gate` (average gate openness), and `untouched=N` — the count of variants whose fused score is exactly their standardized AI score because their pLDDT sat at or above the cutoff. The end-to-end test confirms this output, asserting `untouched=1` for a three-row fixture with one high-pLDDT variant.

> [!TIP]
> Sign alignment has a subtle rule: with **no** `--plddt-col`, an `unsupervised_corr` request is automatically downgraded to `fixed_pos`, because the unsupervised correlation flip is only meaningful inside the gated path. If you see sign-flipped results, check which mode actually ran.

Sources: [cli.py](/src/thermoidp/cli.py#L193-L201), [cli.py](/src/thermoidp/cli.py#L224-L231), [test_api_cli.py](/tests/test_api_cli.py#L131-L150)

## Validation, Errors, and Troubleshooting

The CLI validates aggressively so beginners fail fast with readable messages rather than silent nonsense. WT validation checks that each mutation's wild-type letter matches the actual sequence, and multi-point mutations are checked for duplicate positions.

| Error message | Trigger | Fix |
|---|---|---|
| `Error: provide exactly one of --seq, --fasta, or --preset.` | Zero or 2+ WT sources given | Remove extras; keep exactly one |
| `Error: pass one or more mutations ...` | `score` called with no mutations/CSV/scan | Add mutations, `--scan-all`, or `--input-csv` |
| `ValueError: WT residue mismatch` | e.g. `A22G` but residue 22 is `E` | Correct the mutation or use `--no-validate-wt` |
| `ValueError: Duplicate position` | e.g. `E22G:E22Q` | Remove the repeated position |
| `Error: pLM column '...' not found` | `--plm-col` name missing in CSV | Check header spelling |
| `KeyError: Unknown preset ...` | Bad `--preset` name | Use an alias from the presets table above |

Sources: [cli.py](/src/thermoidp/cli.py#L29-L40), [cli.py](/src/thermoidp/cli.py#L149-L160), [test_api_cli.py](/tests/test_api_cli.py#L50-L53), [presets.py](/src/thermoidp/presets.py#L124-L130)

## Choosing Between `--backend` Options

The `--backend` flag (available on `score`) controls which engine evaluates the physics. `auto` picks the fastest installed option; the explicit choices let you pin reproducibility or diagnostics.

| Backend | Requirement | Notes |
|---|---|---|
| `pure` | None | Pure-Python reference implementation, always available |
| `numpy` | `pip install thermoidp[numpy]` | Vectorized Python |
| `rust` | `pip install thermoidp[fast]` | 78×–94× faster; max parity error 1.42e-14 vs. Python |
| `auto` | — | Default; uses Rust if installed, else NumPy, else pure |

All backends are parity-tested to agree to ~1e-14, so switching backends changes speed, never scores.

Sources: [cli.py](/src/thermoidp/cli.py#L297), [pyproject.toml](/pyproject.toml#L43-L47), [README.md](/README.md#L46), [README.md](/README.md#L135-L137)

## What to Read Next

You now know every flag the CLI exposes. A natural progression through the catalog:

1. **[Preset Proteins and Scoring Modes](4-preset-proteins-and-scoring-modes)** — understand the three built-in proteins and when each `--mode` wins.
2. **[Browser Demo Walkthrough](5-browser-demo-walkthrough)** — run the identical engine with a graphical interface at thermoidp.com.
3. **[Architecture Overview](6-architecture-overview)** — see how the CLI layer connects to the core scorer, fusion helpers, and Rust accelerator.
4. **[pLM Score Blending Rules](11-plm-score-blending-rules)** — the mathematics behind every `fuse` parameter you just read about.
