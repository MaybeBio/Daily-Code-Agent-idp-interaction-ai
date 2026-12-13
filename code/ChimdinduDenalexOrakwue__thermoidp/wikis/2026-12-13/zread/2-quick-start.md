

This page gets you from a clean terminal to your first scored mutation in under five minutes. ThermoIDP is a **zero-parameter biophysical scorer** that predicts whether a mutation pushes an intrinsically disordered protein (IDP) toward amyloid clumping or keeps it dissolved — and it does so with **zero required libraries**, so installation is a single command on any machine with Python 3.9 or newer. You will install the package, verify it works, score your first mutations through both the Python API and the terminal, and learn how to read the output.

Sources: [pyproject.toml](/pyproject.toml#L11), [pyproject.toml](/pyproject.toml#L41), [core.py](/src/thermoidp/core.py#L1-L10), [README.md](/README.md#L13-L19)

![ThermoIDP Disordered-Protein Clumping Physics & Zero-Shot AI Fusion](https://github.com/ChimdinduDenalexOrakwue/thermoidp/blob/main/docs/figures/thermoidp_hero.svg?raw=true)

Sources: [README.md](/README.md#L20-L22)

## Install (One Command, Zero Dependencies)

ThermoIDP's core engine is **pure Python standard library** — the `dependencies` field in the package manifest is literally empty, so `pip` or `uv` will install it on Linux, macOS, or Windows without compiling anything or resolving conflicts with your existing environment.

| Command | What You Get | Use It When |
|---|---|---|
| `uv add thermoidp` or `pip install thermoidp` | Core scorer + CLI, pure stdlib | You just want to score mutations (most common) |
| `uv add "thermoidp[fast]"` | Core + Rust accelerator (`thermoidp-rs`), 78.8×–94.2× faster on large batches | You score thousands of variants |
| `uv add "thermoidp[cg]"` | Core + Rust CALVADOS-2 3D simulation | You need coarse-grained polymer dynamics |
| `uv add "thermoidp[numpy]"` | Core + optional NumPy vectorized backend | Large CSV batches without the Rust wheel |
| `uv add "thermoidp[dev]"` | pytest + NumPy for development | You want to run the test suite |

Sources: [pyproject.toml](/pyproject.toml#L43-L47), [README.md](/README.md#L111-L121)

## Verify the Install

Two terminal checks confirm everything is wired up. The CLI is registered as a console script named `thermoidp` pointing at `thermoidp.cli:main`, so after installation the binary is on your `PATH` immediately.

```bash
thermoidp --version        # prints: thermoidp 0.1.0
thermoidp presets          # lists the 3 built-in proteins with benchmark metrics
```

The `presets` command prints a table of every built-in protein, its sequence length, domain range, and example mutations — a fast sanity check that the chemistry tables and preset data shipped correctly.

Sources: [pyproject.toml](/pyproject.toml#L49-L50), [cli.py](/src/thermoidp/cli.py#L274), [cli.py](/src/thermoidp/cli.py#L331-L334), [cli.py](/src/thermoidp/cli.py#L235-L266)

## Score Your First Mutations in Python

This is the canonical six-line example. It loads **Amyloid-beta 42** (the Alzheimer's protein) from the built-in presets, scores four famous familial mutations, and prints each free-energy shift with its two dominant physical channels.

```python
from thermoidp import PRESETS, score_mutations, fuse_af2_gated

abeta42 = PRESETS["A4_HUMAN"].sequence
for r in score_mutations(abeta42, ["E22G", "D23N", "F19P", "I31D"]):
    print(f"{r.mutant:6s}  dF={r.score:+.3f} kcal/mol  (beta={r.d_phi_mix_beta:+.3f}, elec={r.d_neg_core_elec:+.3f})")

# Combine with any AI model using AlphaFold2 confidence gating:
# fused = fuse_af2_gated(ai_scores, thermo_scores, af2_plddt)
```

Sources: [README.md](/README.md#L123-L134), [presets.py](/src/thermoidp/presets.py#L31-L53)

The full signature is `score_mutations(wt_seq, mutations, mode="zs_additive", *, offset=1, validate_wt=True, include_sequence=False, backend="auto")` and it returns a list of frozen `MutationScore` dataclasses. Each result carries the total ΔΔF in **kcal/mol** plus a decomposed breakdown, so you always know *why* a mutation scored the way it did:

| Field | Meaning |
|---|---|
| `mutant` | Mutation string you passed, e.g. `E22G` (Arctic mutation: glutamate → glycine at position 22) |
| `score` | Total free-energy shift ΔF (kcal/mol) — **positive means more aggregation-prone**, negative means more soluble |
| `d_phi_mix_beta` | Cross-β core stacking channel (amyloid nucleus formation) |
| `d_phi_amph_alpha` | Amphipathic membrane-helix binding channel |
| `d_neg_core_elec` | Change in the Debye-screened electrostatic barrier that pushes strands apart |
| `breakdown` | Exact per-scale decomposition (hydropathy, octanol/interface transfer, β/helix propensities, proline penalty…) |

Sources: [core.py](/src/thermoidp/core.py#L1311-L1345), [core.py](/src/thermoidp/core.py#L162-L198), [core.py](/src/thermoidp/core.py#L108-L118)

> [!TIP]
> Preset lookup is case-insensitive with friendly aliases — `get_preset("abeta42")`, `"tdp-43"`, and `"alpha-synuclein"` all resolve correctly. Each preset also carries its own coordinate `example_offset` (e.g. TDP-43 uses offset 267 for ALS UniProt numbering like `A321V`), and the CLI applies it automatically so mutation strings use the numbering you'd find in the literature.

Sources: [presets.py](/src/thermoidp/presets.py#L101-L126), [cli.py](/src/thermoidp/cli.py#L29-L38)

## Score Your First Mutations in the Terminal

The same computation works with no Python script at all. The `score` subcommand accepts mutations as positional arguments and prints a formatted table to stdout by default:

```bash
uvx thermoidp score --preset A4_HUMAN E22G D23N F19P I31D
```

You must provide **exactly one** sequence source — `--preset`, `--seq`, or `--fasta` — and the CLI will refuse otherwise. These are the flags you'll use most:

| Flag | Purpose | Default |
|---|---|---|
| `--preset` | Built-in protein (`A4_HUMAN`, `TADBP_HUMAN`, `SYUA_HUMAN`) | — |
| `--mode` | Scoring tier: `zs_additive`, `zs_2macro`, `zs_3macro` | `zs_additive` |
| `--offset` | 1-based coordinate of the first residue | Preset default, else 1 |
| `--scan-all` | Score every possible single substitution (19·L variants) | Off |
| `--format` | Output style: `table`, `csv`, `json` | `table` |
| `-o / --output` | Write results to a file (`.csv` or `.json`) instead of stdout | stdout |
| `--backend` | Force an engine: `auto`, `pure`, `numpy`, `rust` | `auto` |

Sources: [cli.py](/src/thermoidp/cli.py#L277-L300), [cli.py](/src/thermoidp/cli.py#L33-L35), [README.md](/README.md#L136-L143)

## Scan Every Possible Mutation

For discovery work, one call exhaustively scores all **19·L single substitutions** of a sequence — every position mutated to every other amino acid. On the 42-residue Amyloid-β42 preset that is 798 variants, computed in well under a second even on the pure-Python engine.

```bash
thermoidp score --preset A4_HUMAN --scan-all -o abeta42_scan.csv
```

Sources: [core.py](/src/thermoidp/core.py#L1348-L1365), [cli.py](/src/thermoidp/cli.py#L291), [presets.py](/src/thermoidp/presets.py#L31-L53)

## Optional: Turn On the Rust Accelerator

The engine detects its acceleration options at import time by attempting to import `thermoidp_rs`; if the wheel is present, `HAS_RUST` flips to `True` and the default `backend="auto"` transparently routes large batches through the native engine. **You never change a line of code** — installing the extra is the entire integration.

```python
import thermoidp
print(thermoidp.HAS_RUST)   # False before install, True after `uv add "thermoidp[fast]"`
```

Sources: [core.py](/src/thermoidp/core.py#L47-L61), [cli.py](/src/thermoidp/cli.py#L297), [pyproject.toml](/pyproject.toml#L43-L47)

> [!TIP]
> Because `backend="auto"` is the default everywhere (Python API and CLI alike), the recommended workflow is: develop and debug with the pure-Python install, then add `thermoidp[fast]` when batch sizes grow. Parity between engines is guaranteed to &lt; 1e-12, so results do not change — only wall-clock time.

Sources: [core.py](/src/thermoidp/core.py#L47-L61), [core.py](/src/thermoidp/core.py#L1-L6), [README.md](/README.md#L42-L44)

## Optional: Blend with an AI Model

If you already have scores from a protein language model (ESM-2, ESMC, GEMME…), `fuse_af2_gated(ai_scores, thermo_scores, af2_plddt)` adds ThermoIDP's chemistry **only where AlphaFold2 confidence is low** (`pLDDT < 75`), leaving high-confidence predictions untouched. The same capability exists in the terminal via `thermoidp fuse` with a CSV input and `--plm-col` / `--plddt-col` flags. This is deliberately a one-call preview here — the blending rules and gating math have their own deep-dive pages.

Sources: [cli.py](/src/thermoidp/cli.py#L303-L329), [README.md](/README.md#L45-L48)

## How the First Run Fits Together

The architecture relevant to a beginner is a thin funnel: three entry points share one deterministic engine, and the engine's output is a plain dataclass you can print, serialize, or feed to fusion.

```mermaid
flowchart TD
    A["Install thermoidp<br/>(pip / uv · zero dependencies)"] --> B{"Pick an entry point"}
    B -->|"Python script"| C["score_mutations()"]
    B -->|"Terminal"| D["thermoidp score / fuse"]
    B -->|"No install at all"| E["thermoidp.com browser demo"]
    C --> F["Scoring engine<br/>zs_additive · zs_2macro · zs_3macro<br/>backend: auto → pure / numpy / rust"]
    D --> F
    F --> G["MutationScore<br/>ΔF (kcal/mol) + channel breakdown"]
    G --> H["Optional: fuse_af2_gated()<br/>pLDDT-gated blend with AI scores"]
```

Sources: [cli.py](/src/thermoidp/cli.py#L269-L336), [core.py](/src/thermoidp/core.py#L1311-L1345), [__init__.py](/src/thermoidp/__init__.py#L20-L41)

The files you might touch as a newcomer map to a small corner of the repository:

```
thermoidp/
├── src/thermoidp/        ← everything you import
│   ├── core.py           ← score_mutations, scan_single_mutants, MutationScore
│   ├── cli.py            ← thermoidp score / fuse / presets commands
│   ├── presets.py        ← A4_HUMAN, TADBP_HUMAN, SYUA_HUMAN + aliases
│   ├── fusion.py         ← fuse_af2_gated, fuse_plm_scores
│   └── scales.py         ← the published chemistry tables (1978–1999)
├── rust/                 ← optional accelerator (thermoidp-rs)
├── web/                  ← browser app behind thermoidp.com
└── tests/                ← parity + API tests (run with pytest)
```

Sources: [core.py](/src/thermoidp/core.py#L1-L10), [presets.py](/src/thermoidp/presets.py#L14-L28), [scales.py](/src/thermoidp/scales.py#L1-L5), [README.md](/README.md#L148-L156)

## Troubleshooting the First Run

Every error the package raises in a typical first session is a guarded, descriptive message rather than a stack trace. Match your symptom to the fix:

| Symptom | Cause | Fix |
|---|---|---|
| `ModuleNotFoundError: thermoidp` | Package not installed in the active interpreter | `pip install thermoidp` (or activate the right virtualenv) |
| `Error: provide exactly one of --seq, --fasta, or --preset.` | Passed two (or zero) sequence sources | Pick exactly one source |
| `Unknown preset 'XXX'. Available presets: ...` | Typo in preset name | Use `thermoidp presets` to list valid keys, or an alias like `abeta42` |
| `Sequence contains non-canonical amino acid symbol(s)` | FASTA contains `X`, `B`, `Z`, or lowercase garbage | Clean the sequence; `clean_sequence` strips headers and whitespace but rejects non-standard residues |
| `ImportError: CALVADOS-2 ... requires the optional native Rust extension` | Called 3D simulation without the Rust wheel | `pip install "thermoidp[cg]"` |
| Scores look surprising on TDP-43 | Assay polarity: solid clumps *reduce* yeast toxicity there | Expected behavior — see the results-interpretation page before drawing conclusions |

Sources: [cli.py](/src/thermoidp/cli.py#L33-L35), [presets.py](/src/thermoidp/presets.py#L120-L126), [core.py](/src/thermoidp/core.py#L238-L250), [core.py](/src/thermoidp/core.py#L1500-L1511), [README.md](/README.md#L100-L106)

## Where to Go Next

You can now install, score, scan, and accelerate. The natural next steps in this documentation follow the order you'll hit them in real projects: full command syntax when a flag above raises questions, preset backgrounds when you switch proteins, or the zero-install browser route if you'd rather see results before writing any code.

- [CLI Reference](3-cli-reference) — every flag of `score`, `fuse`, and `presets` in exhaustive detail
- [Preset Proteins and Scoring Modes](4-preset-proteins-and-scoring-modes) — the three benchmark proteins, their assays, and when to use each scoring tier
- [Browser Demo Walkthrough](5-browser-demo-walkthrough) — score mutations at [thermoidp.com](https://thermoidp.com) with no installation
- [Architecture Overview](6-architecture-overview) — how the pure-Python engine, Rust accelerator, and web frontend fit together
