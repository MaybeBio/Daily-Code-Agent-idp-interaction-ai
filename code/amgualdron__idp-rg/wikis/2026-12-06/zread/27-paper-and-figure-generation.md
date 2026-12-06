

This page documents the `paper/` directory, the single source of truth for every figure, table, and number in the idp-rg publication. Rather than hand-copying statistics into LaTeX, the repository treats the paper as a **build artifact**: two Python generators (`make_figures.py` and `make_numbers.py`) derive all quantitative content directly from `results/`, `model/`, `data/`, and the MD frame store, so that a figure and the number quoted in its caption can never drift apart.

## The Publication Pipeline at a Glance

The pipeline has two independent branches that converge on the LaTeX documents. The figure branch needs the MD frame store and benchmark trajectories (inputs that are not committed to the repo) and produces image files plus a metrics JSON. The numbers branch is deliberately **frame-free** — it reads only the committed CSV/JSON artifacts — and emits LaTeX macros plus injected Markdown tables. Both outputs are consumed by the `.tex` documents, and both are guarded by automated staleness checks in the test suite.

```mermaid
flowchart LR
    subgraph inputs["Committed inputs"]
        RES["results/*.csv<br/>results/metrics.json"]
        MOD["model/network.json<br/>model/closed_form.json"]
        DATA["data/proteins.csv<br/>data/benchmark*.csv"]
        FM["paper/figure_metrics.json"]
    end
    subgraph external["Uncommitted inputs"]
        FR["MD frame store (.npy)"]
        TRJ["HPS1 trajectory CSVs"]
    end
    MF["paper/make_figures.py"]
    MN["paper/make_numbers.py"]
    FIGS["paper/figures/*.png + *.pdf<br/>fig13_per_protein.csv"]
    FMET["figure_metrics.json (updated)"]
    TEX["paper/numbers.tex"]
    MDT["MODEL.md / README.md tables"]
    LATEX["summary.tex · formulas.tex<br/>closed_form.tex · captions.tex"]
    TST["tests/test_reproduce.py"]

    FR --> MF
    TRJ --> MF
    MF --> FIGS
    MF --> FMET
    RES --> MN
    MOD --> MN
    DATA --> MN
    FM --> MN
    MN --> TEX
    MN --> MDT
    FIGS --> LATEX
    FMET --> MN
    TEX --> LATEX
    MN --> TST
```

The key design decision is the direction of data flow: write-ups never state a raw number; they reference a macro or a JSON-backed caption, and the generators are the only writers. `captions.tex` states this contract explicitly in its header comment — every number quoted in a caption must live in `figure_metrics.json`.

Sources: [make_figures.py](paper/make_figures.py#L1-L9), [make_numbers.py](paper/make_numbers.py#L1-L8), [captions.tex](paper/captions.tex#L1-L4)

## Generating the Figures: `make_figures.py`

The figure generator produces **all eleven paper figures** into `paper/figures/`, each in dual format (PNG at 300 dpi for preview, PDF with embedded Type 42 fonts for the manuscript), and records every statistic a figure displays into `paper/figure_metrics.json`:

```
python paper/make_figures.py --frames FRAMES.npy --trajectories DIR      # every figure
python paper/make_figures.py ... --only fig21                            # just named figure(s)
```

Two inputs are required and neither is version-controlled: `--frames` points at the MD frame store (see [MD Frame Store and Tables](15-md-frame-store-and-tables)), and `--trajectories` points at a directory holding one `<name>_pooled_timeseries.csv` per entry of `data/benchmark.csv`'s `trajectories` column. The expensive intermediate result — predictions, scores, and trajectory statistics for validation, training, and benchmark sets — is pickled once into `paper/cache/collected.pkl`; subsequent runs reuse it unless `--refresh` is passed, which makes iterative figure polish cheap.

Sources: [make_figures.py](paper/make_figures.py#L1-L9), [make_figures.py](paper/make_figures.py#L735-L747), [make_figures.py](paper/make_figures.py#L146-L180)

### The cached data blob (`collect`)

`collect()` is the single data-preparation chokepoint all figure functions share. It loads the protein table via `idprg.data`, applies the standard cluster split, loads the released network and closed form, and assembles three dictionaries — `val` (per-protein parameter triples, predicted and MD moments, relative W₁, KL between network and closed form, MD-fitted ν), `train` (input descriptors for the response-curve figure), and `real` (per-benchmark-protein pooled trajectories, exact W₁ against HPS1, NLL, and SAXS reference values). Because every downstream figure reads from this blob, any figure can be re-rendered in isolation with `--only` without recomputing predictions.

Sources: [make_figures.py](paper/make_figures.py#L146-L180), [make_figures.py](paper/make_figures.py#L183-L189)

### Figure catalog

Each figure function is self-contained: it renders panels, calls `save()`, and **returns a dict of the numbers shown on the plot**. The catalog mirrors the paper's figure numbering:

| Function | Output file | Content |
|---|---|---|
| `fig0` | `fig0_intro_example` | One validation protein's predicted density with ⟨R_g⟩ marked (protein 5844, chosen for its strong MD skewness of 1.03) |
| `fig0b` | `fig0b_intro_pair` | Two validation proteins (1247, 7299) with equal predicted ⟨R_g⟩ but different ν (0.73 vs 0.59) — replaces fig0 in the paper |
| `fig1` | `fig1_val_moments` | Network vs MD ⟨R_g⟩, σ, skewness, excess kurtosis (validation parity panels) |
| `fig2` | `fig2_val_distributions` | Validation W₁ distribution plus the proteins at its quartiles and maximum |
| `fig4` | `fig4_real_proteins` | W₁ against HPS1 trajectories of the 122 benchmark proteins + four examples |
| `fig13` | `fig13_experiment_parity` | Network and HPS1 ⟨R_g⟩ against SAXS, coloured by sequence family (+ `fig13_per_protein.csv`) |
| `fig15` | `fig15_surrogate_examples` | Closed form vs network vs MD at median / 95th percentile / largest KL(network ‖ closed form) |
| `fig20` | `fig20_surrogate_summary` | fig15's examples + KL distribution + exponent ν (MD fit, network, closed form) |
| `fig21` | `fig21_surrogate_response` | Closed form's response to each input: % change of mean, ν, amplitude A + example P(R_g) |
| `fig23` | `fig23_shape_from_sequence` | Validation pairs with equal MD ⟨R_g⟩ but different shape, back-to-back |
| `fig24` | `fig24_val_nu` | Network ν vs MD-fitted ν on validation |

Sources: [make_figures.py](paper/make_figures.py#L10-L22), [make_figures.py](paper/make_figures.py#L732)

Example of the output quality targeted by the style layer — the intro pair figure:

![fig0b_intro_pair](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig0b_intro_pair.png?raw=true)

> [!TIP]
> The hand-picked protein IDs (INTRO_ID 5844, INTRO_PAIR (1247, 7299)) are annotated with the selection criteria in comments right at their definitions — e.g., both pair members beat the median W₁ with |⟨R_g⟩ error| &lt; 1.5% and were picked without looking at predictions. When adapting the paper, treat these as experimentally pinned choices, not arbitrary constants.

### Shared style and two-exponent numerics

A `set_style()` rc block pins the manuscript look: Arial/Helvetica at 8 pt, 3.4-inch single-column and 7.0-inch double-column widths, no top/right spines, and `pdf.fonttype 42` so text stays editable in the PDF. Small helpers re-implement the two-exponent numerics on a fixed grid shared with `idprg.metrics` (`WGRID`, 10 001 points over ln(R_g/⟨R_g⟩) ∈ [−3, 2]): `w1_exact` computes the exact Wasserstein-1 distance against raw trajectory samples, `kl` the KL divergence in nats via the trapezoid rule in ln Rg, and `moments`/`triples` convert (ln A, ln S_m, u) triples into distribution moments. This guarantees the figures quantify error with precisely the same definitions the scoring pipeline uses.

Sources: [make_figures.py](paper/make_figures.py#L52-L88), [make_figures.py](paper/make_figures.py#L64), [make_figures.py](paper/make_figures.py#L108-L142)

### Figure metrics as data

`main()` merges each figure's returned dict into `paper/figure_metrics.json` (853 lines in the committed version), preserving entries for figures not regenerated in the current run. The JSON stores dataset counts (`n_val=695`, `n_train=3223`, `n_benchmark=122`) plus per-figure statistics: fig0's MD vs predicted moments, fig1's per-panel R²/MAE/bias, fig2's quartile example IDs, and so on. This file is both the caption's numeric backing store and an input to `make_numbers.py`, which flattens it into `fig.*` keys.

Sources: [make_figures.py](paper/make_figures.py#L748-L763), [figure_metrics.json](paper/figure_metrics.json#L1-L47)

## Generating the Numbers: `make_numbers.py`

The numbers generator computes **every number the write-ups quote**, from committed artifacts only — its docstring stresses "no MD frames needed":

```
python paper/make_numbers.py            # rewrite numbers.tex and the tables
python paper/make_numbers.py --check    # exit 1 if any output is stale (run by tests/)
```

It writes two kinds of outputs: `paper/numbers.tex`, containing one LaTeX macro per number (`\val{key}` for the display-formatted value, `\valraw{key}` at full precision), and Markdown tables spliced between `<!-- numbers:NAME -->` and `<!-- /numbers -->` markers in `MODEL.md` and `README.md`.

Sources: [make_numbers.py](paper/make_numbers.py#L1-L8), [make_numbers.py](paper/make_numbers.py#L471-L490)

### Number keys and formatting rules

The `collect()` function builds a flat dictionary whose keys follow a namespaced grammar, then `tex()` serializes each entry as `\num@set{key}{formatted}{raw}` grouped by prefix (the committed `numbers.tex` is 1 945 lines):

| Key prefix | Source | Examples |
|---|---|---|
| `data.*` | `data/proteins.csv`, `data/benchmark.csv`, split sizes, CE quantiles, training input ranges | `data.n_val`, `data.ce_q75` |
| `net.*`, `cf.*` | `model/network.json`, `model/closed_form.json`, `results/metrics.json` as `<model>.<set>.<metric>` | `net.law.*`, `cf.val.nll` |
| `<model>.<set>.by.<group>.*` | per-protein breakdown CSVs (N bins, CE bins, compact/not) | `net.val.by.N_le50.mean_err_pct` |
| `abl.*` | `results/ablations.csv`; unrun rows render as `--` | `abl.net.val.no_scd_pos` |
| `cethr.*` | `results/ce_threshold_cv.csv` (CE-threshold slope choice) | `cethr.c1_m0p5.cv_nll_gain` |
| `agree.*`, `signtest.*` | `data/benchmark_methods.csv` + benchmark predictions: MAE vs SAXS/simulations (plain and family-weighted) and two-sided sign tests | `agree.ALBATROSS.mae_vs_saxs_nm` |
| `ex.asyn.*` | a worked example: α-synuclein's hardcoded sequence pushed through the closed form | `ex.asyn.nu` |
| `fig.*` | flattened `paper/figure_metrics.json` | `fig.fig1.mean.r2` |

Formatting is key-aware: percentages get 2 decimals (1 decimal above 10%), biases are signed via `\ensuremath{+/-}`, NLL gets 4 decimals, counts use `{,}` thousands separators, and coefficients get 6 significant figures — all with minimal TeX escaping applied automatically.

Sources: [make_numbers.py](paper/make_numbers.py#L9-L23), [make_numbers.py](paper/make_numbers.py#L66-L110), [make_numbers.py](paper/make_numbers.py#L194-L330), [numbers.tex](paper/numbers.tex#L1-L13)

### Marker-based injection into Markdown

`outputs()` renders the full content that each target file *should* have; `fill()` regex-replaces every `<!-- numbers:NAME -->…<!-- /numbers -->` block in `MODEL.md` and `README.md` with freshly built tables (accuracy, per-split scores, length/CE breakdowns, extrapolation, benchmark, both ablation grids, input domain ranges). An unknown block name raises a `KeyError` rather than silently skipping. `main()` is idempotent: it writes only files whose current content differs, and prints a progress line (`abl.n_done/n_total`) for the ablation grid.

Sources: [make_numbers.py](paper/make_numbers.py#L386-L449), [make_numbers.py](paper/make_numbers.py#L452-L468), [make_numbers.py](paper/make_numbers.py#L471-L486)

> [!TIP]
> Because `--check` mode reproduces the files byte-for-byte in memory and compares, it is safe to run in CI: any manual edit to `numbers.tex` or a numbers block in `MODEL.md` fails the suite immediately, forcing the regeneration script to remain the single writer.

## The LaTeX Companion Documents

Four standalone (or near-standalone) LaTeX documents consume `numbers.tex` and reference the generated figures. Each has a distinct Diátaxis-like role in the manuscript workflow:

| Document | Role | Notes |
|---|---|---|
| `summary.tex` | End-to-end model description, "as a basis for writing the paper" — predictions, data/split, training, scores, failure modes | Every number is a `\val{}` macro; lists the other three files as companions |
| `formulas.tex` | Every formula and constant in prediction order, each section naming its `idprg` module (e.g., §1 → `distribution.py`) | Includes `\val{net.val.max_mass_dev}`-style checks against the scoring grid |
| `closed_form.tex` | Self-contained account of the 21-parameter closed form | Abstract quotes `\val{cf.val.mean_err_pct}` etc.; coefficients are test-verified (below) |
| `captions.tex` | `\begin{figure}` blocks + captions for all files in `figures/` | Header contract: every caption number must exist in `figure_metrics.json`; notation follows `closed_form.tex` |
| `numbers.tex` | Generated macro file (do not edit) | An unknown key is a hard LaTeX `PackageError`, so stale keys fail visibly at compile time |

Sources: [summary.tex](paper/summary.tex#L21-L31), [formulas.tex](paper/formulas.tex#L20-L26), [closed_form.tex](paper/closed_form.tex#L20-L32), [captions.tex](paper/captions.tex#L1-L4), [numbers.tex](paper/numbers.tex#L1-L9)

## End-to-End Verification

The paper build is wired into the test suite, closing the loop between artifacts and prose. `tests/test_reproduce.py` contains two paper-specific checks alongside the scientific reproduction tests: `test_paper_numbers_are_current` imports `paper/make_numbers.py`, regenerates all target contents in memory, and asserts nothing is stale; `test_closed_form_tex_coefficients` walks every coefficient in `model/closed_form.json` and asserts its 6-significant-figure form appears verbatim in `closed_form.tex`. Together with the SHA-256 check on `model/network.eqx` and the descriptor/benchmark reproduction tests, this means a reviewer can verify the paper's quantitative claims run `pytest tests/` without any MD frames:

```mermaid
flowchart TD
    A["pytest tests/"] --> B["test_paper_numbers_are_current<br/>(make_numbers.outputs must be byte-identical)"]
    A --> C["test_closed_form_tex_coefficients<br/>(every JSON coefficient in closed_form.tex @ 6 s.f.)"]
    A --> D["test_network_file_is_the_released_one<br/>(sha256 of network.eqx)"]
    A --> E["test_validation_parameters /<br/>test_benchmark_from_sequences"]
    B --> F["Paper claims == pipeline outputs"]
    C --> F
    D --> F
    E --> F
```

Sources: [test_reproduce.py](tests/test_reproduce.py#L76-L93), [test_reproduce.py](tests/test_reproduce.py#L19-L61)

## Typical Workflows

The two generators separate cleanly by input cost, so workflows differ by what changed:

| Scenario | Command | Cost profile |
|---|---|---|
| Full paper rebuild (frames + trajectories available) | `python paper/make_figures.py --frames … --trajectories …` then `python paper/make_numbers.py` | Heavy first run (trajectory pooling), cached afterwards |
| Iterate on one figure's styling | `python paper/make_figures.py --frames … --only fig21` | Cheap — reuses `cache/collected.pkl` |
| New MD frames or refreshed trajectories | add `--refresh` to force recomputation of the cached blob | Heavy |
| Update prose numbers after new results | `python paper/make_numbers.py` | Seconds — CSV/JSON only |
| CI / pre-commit staleness gate | `python paper/make_numbers.py --check` (also enforced by `pytest tests/`) | Seconds |
| Compile the manuscript companions | `pdflatex summary.tex` / `formulas.tex` / `closed_form.tex` from `paper/` | Requires `numbers.tex` present; missing keys error out |

Sources: [make_figures.py](paper/make_figures.py#L735-L763), [make_numbers.py](paper/make_numbers.py#L471-L490), [test_reproduce.py](tests/test_reproduce.py#L76-L83)

## Where to Go Next

The figures and numbers are downstream views of artifacts documented elsewhere in this catalog: the numbers' provenance is detailed in [Evaluation Metrics Reference](17-evaluation-metrics-reference) and [Ablation Study Grid](19-ablation-study-grid); the benchmark inputs feeding `fig4`/`fig13` and the `agree.*`/`signtest.*` keys come from [SAXS Experimental Benchmark](22-saxs-experimental-benchmark) and [Alternative Predictor Landscape](24-alternative-predictor-landscape); the ablation tables injected into `MODEL.md` correspond to [Ablation Study Grid](19-ablation-study-grid); and the underlying MD frames are described in [MD Frame Store and Tables](15-md-frame-store-and-tables). For the model internals that `formulas.tex` mirrors module-by-module, continue with [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) and [21-Parameter Closed Form](13-21-parameter-closed-form).