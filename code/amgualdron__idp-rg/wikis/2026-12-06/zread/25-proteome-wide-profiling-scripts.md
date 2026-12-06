

The `proteome/` directory turns the trained idprg predictors into a *proteome-scale instrument*: it annotates disorder across the human reference proteome, characterizes every disordered chain with both predictors (network and 21-parameter closed form), checks where the proteome falls inside the model's domain of validity, and answers four focused scientific questions about the shape of P(R<sub>g</sub>) at fixed mean size. This page is the operational guide to those nine scripts: what each one computes, in what order to run them, what flags and tiers mean, and which artifacts land in `proteome/results/`. The two shuffle scripts in the same directory (`shuffle_search.py`, `shuffle_plot.py`) are composition-preserving Monte Carlo controls and are covered separately in [Sequence Shuffle Controls](26-sequence-shuffle-controls).

Sources: [characterize.py](proteome/characterize.py#L1-L27), [disorder.py](proteome/disorder.py#L1-L12)

## Pipeline at a Glance

The profiling workflow is a strict two-stage pipeline with a fan-out at the end. Stage 1 (`disorder.py`) runs in an isolated conda environment because metapredict brings its own heavy dependencies; stage 2 (`characterize.py`) runs in the main `idprg` environment and produces the single table — `predictions.parquet` — that every downstream analysis script reads. Only one script has a hard ordering dependency beyond that: `nu_pair.py` consumes `domain_outliers.csv` produced by `domain_map.py`, so domain mapping should precede the pair showcase.

```mermaid
flowchart TD
    F["data/UP000005640_9606.fasta<br/>human reference proteome"] --> S1["1. disorder.py<br/>metapredict V3 per-residue scores<br/>(separate 'disorder' conda env)"]
    S1 --> O1["disorder_proteins.csv"]
    S1 --> O2["disorder_idrs.csv"]
    S1 --> O3["disorder_scores.npz"]
    O1 --> S2["2. characterize.py<br/>chain selection + descriptors<br/>+ net/cf moments and parameters"]
    O2 --> S2
    S2 --> T["predictions.csv / predictions.parquet<br/>one row per chain"]
    T --> S3["domain_map.py<br/>domain-of-validity density map"]
    T --> S4["rg_groups.py<br/>shape spread at fixed mean Rg"]
    T --> S5["size_vs_nu.py<br/>normalized size vs nu"]
    T --> S6["skew_pairs.py<br/>equal-size skew differences"]
    T --> S7["nu_pair.py<br/>extreme nu pair showcase"]
    S3 --> X["domain_outliers.csv"]
    X --> S7
    T -.-> CTRL["shuffle_search.py / shuffle_plot.py<br/>(see page 26)"]
```

| Script | Role | Reads | Writes |
|---|---|---|---|
| `disorder.py` | Per-residue disorder scores for all proteins (metapredict V3) | `data/UP000005640_9606.fasta` | `disorder_proteins.csv`, `disorder_idrs.csv`, `disorder_scores.npz` |
| `characterize.py` | Chain selection, descriptors, both predictors' moments/parameters, validity flags | disorder tables + FASTA | `predictions.csv`, `predictions.parquet` |
| `domain_map.py` | Proteome density in descriptor space with validation-calibrated outliers | `predictions.parquet` | `domain_map.png`, `domain_outliers.csv` |
| `rg_groups.py` | ν, skewness, std/mean spread within equal-⟨R<sub>g</sub>⟩ groups | `predictions.parquet` | `rg_groups[_net].csv/.png` |
| `size_vs_nu.py` | Normalized size vs predicted ν, five colorings | `predictions.parquet` | `size_vs_nu*.png` |
| `skew_pairs.py` | Fraction of equal-size pairs differing ≥ Δ in skewness | `predictions.parquet` | `skew_pairs.csv` |
| `nu_pair.py` | The two same-size chains with the most different ν, P(R<sub>g</sub>) overlaid | `predictions.parquet` + `domain_outliers.csv` | `nu_pair.png`, `nu_pair.csv` |

Sources: [disorder.py](proteome/disorder.py#L1-L12), [characterize.py](proteome/characterize.py#L1-L27), [domain_map.py](proteome/domain_map.py#L1-L15), [rg_groups.py](proteome/rg_groups.py#L1-L14), [size_vs_nu.py](proteome/size_vs_nu.py#L1-L11), [skew_pairs.py](proteome/skew_pairs.py#L1-L11), [nu_pair.py](proteome/nu_pair.py#L1-L11)

## Stage 1: Disorder Annotation with metapredict V3

`disorder.py` runs metapredict V3 (Lotthammer et al., 2024) over the entire human reference proteome and is the only script that must run in its own environment (`conda run -n disorder python proteome/disorder.py`), because metapredict and torch do not live in `idprg`'s environment. It parses `data/UP000005640_9606.fasta`, scores every residue, and emits three artifacts: a per-protein table (mean score, fraction of residues ≥ 0.5, fraction inside predicted IDRs, IDR count), a per-IDR table (0-based `start`, exclusive `end`, sequence), and a compressed `.npz` of concatenated per-residue scores with an offset index for random access.

Sources: [disorder.py](proteome/disorder.py#L1-L12), [disorder.py](proteome/disorder.py#L23-L27)

Two implementation details matter for correctness downstream. First, metapredict only accepts the 20 standard residues, so selenocysteine `U` is fed as `C` and unknown `X` as `G` for scoring — but IDR sequences are cut from the *original* FASTA strings, preserving the `U`/`X` letters, which lets `characterize.py` drop such chains later. Second, the inference batch size is deliberately small (32): metapredict pads batches to their longest member, and the proteome contains titin (~35,000 residues), so larger batches would exhaust GPU memory. IDR calling uses metapredict defaults: threshold 0.5, minimum IDR length 12 residues.

Sources: [disorder.py](proteome/disorder.py#L32-L39), [disorder.py](proteome/disorder.py#L26-L27)

## Stage 2: Chain Selection and Prediction (`characterize.py`)

`characterize.py` is the pivot of the whole directory: it converts disorder annotations into a flat, analyzable table. Its `chains()` function builds two kinds of rows — `protein` (whole proteins with at least `--min-idr-frac` (default 0.9) of their residues inside predicted IDRs) and `idr` (every predicted IDR cut out of its protein) — keeps only chains with length in `[--min-n, --max-n]` (default 20–600, since training proteins reach N = 490) and only the 20 standard residues, and tags each row with a `whole_protein` flag for the case where an IDR spans its entire protein. Every chain gets a canonical `chain` id (accession, or `accession_idrK` for IDR rows).

Sources: [characterize.py](proteome/characterize.py#L44-L64), [characterize.py](proteome/characterize.py#L8-L15)

Descriptor and prediction computation are both parallelized but at different granularities. The ten sequence descriptors from [MODEL.md](MODEL.md) (`RANGED = N + descriptors.COLUMNS`) are computed per sequence in worker processes — a `ProcessPoolExecutor` with `spawn` context and `chunksize=16`, chosen explicitly because JAX is already threaded in the parent. Predictions then run in the parent process in blocks of 2,000 chains: for each predictor tag (`net_*`, `cf_*`), parameters are evaluated and reduced through `dist.nu_of(u)` and `dist.moments(...)` into seven columns (mean, std, skew, excess kurtosis, ν, S<sub>m</sub>, ln A); the closed form's thresholded contact energy `h` is inserted as a descriptor and `cf_A = exp(cf_lnA)` as a convenience column. The quadrature grid is 4,001 points per chain, so `--sample K` exists to characterize a random subset (seed 0) when you only need a preview.

Sources: [characterize.py](proteome/characterize.py#L38-L41), [characterize.py](proteome/characterize.py#L67-L81), [characterize.py](proteome/characterize.py#L112-L117), [idprg/descriptors.py](idprg/descriptors.py#L31-L32)

The final table is written twice (`predictions.csv` with `%.6g` formatting and the identical `predictions.parquet`), after computing one more derived column, `cf_vs_net_pct` — the percent disagreement between the two predictors' ⟨R<sub>g</sub>⟩ — and the run prints a per-`kind` summary: chain counts and N range, tier distribution, how many chains were already MD-simulated (`md_split`), and the median/p95 |closed form − network| agreement. This summary is the fastest health check that a proteome run reproduced.

Sources: [characterize.py](proteome/characterize.py#L118-L141)

## Confidence Tiers and Domain Flags

Every chain in `predictions.parquet` carries validity flags computed against the *training* proteins only (`data.proteins()`, split == "train"), encoding the domain-of-validity discipline from [MODEL.md](MODEL.md). Flags are independent diagnostics; the `tier` column collapses them into one trust label used by every downstream script.

| Column | Condition | Meaning |
|---|---|---|
| `out_of_range` | any of N + 9 descriptors outside training min–max (`;`-separated names) | hard extrapolation; N > 490 included here |
| `outside_1_99` | any descriptor outside the training 1st–99th percentiles | statistical tail, still inside the box |
| `sticky` | contact energy ≥ training 90th percentile | the weak regime; extrapolation in the attraction direction |
| `compact` | network ⟨R<sub>g</sub>⟩ < 0.8 × Flory baseline `exp(LN_A_F + NU_F·ln N)` | suspected MD-compact chain; the ratio itself is stored as `rg_flory_ratio` |
| `md_split` | split of the identical sequence in the protein table, if simulated | free MD ground truth (`train`/`val`/`test`) |
| `whole_protein` | IDR spans the entire protein | the same chain also appears as a `protein` row |
| `tier` | `extrapolated` if `out_of_range`; else `caution` if `outside_1_99` ∨ `sticky` ∨ `compact`; else `confident` | the single label downstream scripts filter on |

> [!TIP]
> The `compact` flag is deliberately asymmetric: per the module docstring, MD-compact chains are *under*-flagged because the network tends to over-predict their size, so the 0.8 ratio threshold errs toward suspicion. If you filter to `confident` only, you are also silently excluding the most collapsed chains — check `rg_flory_ratio` before interpreting compaction trends.

Sources: [characterize.py](proteome/characterize.py#L84-L101), [characterize.py](proteome/characterize.py#L16-L27), [idprg/data.py](idprg/data.py#L20-L27)

## The Shared Chain Loader Convention

All five analysis scripts start from the same helper, `rg_groups.chains(keep_extrapolated, model)`, which loads `predictions.parquet` and applies three normalization rules: (1) it strips the model prefix from the chosen predictor's columns (`net_mean_rg` → `mean_rg`, when `model != "none"`), (2) it removes `idr` rows whose `whole_protein` flag is true and then deduplicates to **one row per distinct sequence**, and (3) by default it drops the `extrapolated` tier. This means every analysis answers "per unique disordered sequence" and none of them silently includes hard-extrapolated chains unless you pass `--keep-extrapolated`. The module also exports the shared plot style (`style`, `GRID`, `INK`, `INK2`) that gives all proteome figures their common look.

Sources: [rg_groups.py](proteome/rg_groups.py#L37-L42), [rg_groups.py](proteome/rg_groups.py#L28-L34)

## Downstream Analyses

| Script | Question | Method | Key outputs |
|---|---|---|---|
| `domain_map.py` | Does the proteome sit inside the model's domain? | 10-D density map, nearest-training-protein distance calibrated on validation | `domain_map.png`, `domain_outliers.csv` |
| `rg_groups.py` | How much does P(R<sub>g</sub>) shape vary at fixed mean R<sub>g</sub>? | equal-⟨R<sub>g</sub>⟩ grouping with widening windows | `rg_groups[_net].csv/.png` |
| `size_vs_nu.py` | What covaries with predicted ν? | normalized size vs ν scatter, five colorings | `size_vs_nu*.png` |
| `skew_pairs.py` | How often do equal-size chains differ in skewness? | sorted-window pair census | `skew_pairs.csv` |
| `nu_pair.py` | What does maximal ν difference at equal size look like? | exact pair search + PDF overlay | `nu_pair.png`, `nu_pair.csv` |

Sources: [domain_map.py](proteome/domain_map.py#L1-L15), [rg_groups.py](proteome/rg_groups.py#L1-L14), [size_vs_nu.py](proteome/size_vs_nu.py#L1-L11), [skew_pairs.py](proteome/skew_pairs.py#L1-L11), [nu_pair.py](proteome/nu_pair.py#L1-L11)

### Domain Coverage Map (`domain_map.py`)

`domain_map.py` treats the disordered proteome as a density in the model's descriptor space — `log_seq_length` plus the nine network inputs — standardized on training statistics, and asks the coverage question quantitatively. Each chain's distance is the Euclidean distance to its nearest training protein (a `scipy.cKDTree` query); the outlier threshold is not hand-picked but *calibrated on the validation proteins*, which were never fitted: chains farther than the validation `--q` percentile (default 0.99) of training-distances are outliers. Note that this script intentionally includes the extrapolated tier, because those are exactly the chains the map exists to find. The figure has four panels — PC1/PC2 from an SVD of the training proteins (with explained variance in the axis labels) plus three descriptor planes (N vs s, ⟨λ⟩ vs h, fcr vs shd) — with hexbin density, validation points in blue, and orange × outliers; `domain_outliers.csv` lists the outliers farthest first with the descriptors that sit outside the training range.

Sources: [domain_map.py](proteome/domain_map.py#L38-L40), [domain_map.py](proteome/domain_map.py#L43-L63)

### Shape at Fixed Mean Size (`rg_groups.py`)

`rg_groups.py` quantifies how differently shaped two chains can be when their mean R<sub>g</sub> is identical — the central "same size, different physics" result. For each `--center` (default 1.5–6 nm) it takes all chains within ±1% of ⟨R<sub>g</sub>⟩, widening the window to 2% and then 3% only if the group holds fewer than `--min-chains` (default 50), so group sizes stay comparable. The CSV summary reports per group: window and n, N range, five quantiles of ν plus its SD, skewness p5/p95, the coefficient of variation p5/p95, and — crucially for interpretation — `corr_nu_lnN`, the correlation of ν with ln N *within* the group. The figure shows a violin/quartile plot of ν per group and, for `--detail` centers (default 2, 3, 5 nm), overlays P(R<sub>g</sub>) of the chains at the 5th/50th/95th percentile of ν in one darkening blue. `--model cf|net` selects which predictor defines both the grouping and the reported columns (`rg_groups.csv` vs `rg_groups_net.csv`).

Sources: [rg_groups.py](proteome/rg_groups.py#L45-L52), [rg_groups.py](proteome/rg_groups.py#L55-L67), [rg_groups.py](proteome/rg_groups.py#L122-L151)

### Size vs ν (`size_vs_nu.py`)

`size_vs_nu.py` plots normalized size ⟨R<sub>g</sub>⟩/N<sup>ν_F</sup> — where ν<sub>F</sub> = 0.57874 and A<sub>F</sub> = 0.209 nm come from the training-protein Flory fit in [idprg.data](idprg/data.py#L20) — against each predictor's ν, so a chain on the Flory baseline sits exactly at A<sub>F</sub> (the dashed line in every panel). One panel per predictor, one figure per coloring (`--color N s scd_neg scd_pos h`), each printing the correlation of ν with ln size to stderr. The color encodings encode the charge-patterning story: the signed `s = s+ + s−` uses a diverging red↔grey↔blue map with each arm scaled to its own 1st/99th percentile (red = segregated opposite-charge blocks, blue = like-charge blocks), while N uses a log scale. A shared `coloring()` helper returns (norm, colormap, draw order) so larger magnitudes are both darker and drawn on top; `nu_pair.py` reuses this exact helper to keep its inset scatter consistent.

Sources: [size_vs_nu.py](proteome/size_vs_nu.py#L31-L44), [size_vs_nu.py](proteome/size_vs_nu.py#L94-L100), [idprg/data.py](idprg/data.py#L20-L27)

### Skewness Census (`skew_pairs.py`)

`skew_pairs.py` answers a frequency question rather than an extremal one: among *all* pairs of distinct chains whose predicted ⟨R<sub>g</sub>⟩ agree within `--tol` (default 1%, compared in log space), what fraction differ in skewness by at least `--dskew` (default 0.2)? The `pairs()` routine sorts chains by ⟨R<sub>g</sub>⟩ and, for each chain, scans forward only until the tolerance boundary (`searchsorted` with `log1p(tol)`), accumulating per-chain partner counts and marking both members of any large-skew-difference pair. Results are tabulated per predictor (cf, net) overall and in ⟨R<sub>g</sub>⟩ bins (1–10 nm), reporting the pair fraction and the fraction of chains with at least one such partner — the output that tells you whether skewness differences at fixed size are the exception or the rule.

Sources: [skew_pairs.py](proteome/skew_pairs.py#L25-L40), [skew_pairs.py](proteome/skew_pairs.py#L43-L70)

### The Extreme ν Pair (`nu_pair.py`)

`nu_pair.py` is the qualitative showcase: it finds two chains with statistically interchangeable size — both ⟨R<sub>g</sub>⟩ and normalized ⟨R<sub>g</sub>⟩/N<sup>ν_F</sup> agreeing within `--tol` (default 3%, which also forces nearly equal N) — but maximally different network ν, and overlays their P(R<sub>g</sub>) curves. `widest_pair()` performs the search in log-size space with the same sort-and-window trick as `skew_pairs.py`, returning the pair ordered low-ν/high-ν. Two pairs are reported: the global extreme (any tier) and the extreme among chains with N ≥ `--min-n` (default 60) that are *both* in the `confident` tier; domain outliers from [domain_map.py](proteome/domain_map.py) are excluded from candidates either way. The CSV stores both pairs' full descriptors, parameters, and sequences, and the figure annotates each PDF with gene, N, ν, skew, σ, and s — the citation-ready version of the rg_groups finding.

Sources: [nu_pair.py](proteome/nu_pair.py#L29-L46), [nu_pair.py](proteome/nu_pair.py#L48-L113)

## Output Artifacts Reference

Everything the pipeline produces accumulates in `proteome/results/`; committed results are reproducible end-to-end (see [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics) for the underlying discipline).

| Artifact | Producer | Contents |
|---|---|---|
| `disorder_proteins.csv` | `disorder.py` | per protein: accession, gene, length, mean/frac disorder, frac in IDRs, n IDR |
| `disorder_idrs.csv` | `disorder.py` | per IDR: accession, index, start/end, length, mean score, sequence |
| `disorder_scores.npz` | `disorder.py` | concatenated per-residue scores with `acc` + `offset` index |
| `predictions.csv` / `.parquet` | `characterize.py` | one row per chain: metadata, descriptors (+`h`), `net_*`/`cf_*` blocks, flags, `tier`, `md_split` |
| `domain_map.png`, `domain_outliers.csv` | `domain_map.py` | descriptor-space density; outliers farthest first with distances |
| `rg_groups.csv` / `_net.csv` (+ `.png`) | `rg_groups.py` | closed form / network group summaries: ν, skew, cv quantiles, `corr_nu_lnN` |
| `size_vs_nu.png`, `size_vs_nu_{s,h,scd_neg,scd_pos}.png` | `size_vs_nu.py` | normalized size vs ν, one figure per coloring |
| `skew_pairs.csv` | `skew_pairs.py` | per predictor and R<sub>g</sub> bin: pair counts, Δ-skew fractions |
| `nu_pair.png`, `nu_pair.csv` | `nu_pair.py` | extreme pairs with sequences and overlaid PDFs |
| `shuffle_*.csv/.parquet/.png` | `shuffle_search.py`, `shuffle_plot.py` | composition-preserving MC controls — [Sequence Shuffle Controls](26-sequence-shuffle-controls) |

Sources: [disorder.py](proteome/disorder.py#L56-L64), [characterize.py](proteome/characterize.py#L118-L123), [domain_map.py](proteome/domain_map.py#L88-L107), [rg_groups.py](proteome/rg_groups.py#L143-L151), [size_vs_nu.py](proteome/size_vs_nu.py#L86-L92), [skew_pairs.py](proteome/skew_pairs.py#L60-L68), [nu_pair.py](proteome/nu_pair.py#L84-L112)

## Running Order and Environments

Run the scripts strictly in pipeline order: `disorder.py` → `characterize.py` → any analysis (with `domain_map.py` before `nu_pair.py`). Only `characterize.py` needs multiprocessing tuning for large runs; the analysis scripts are single-process and finish in seconds because they operate on the already-materialized parquet table.

| Script | Flag | Default | Effect |
|---|---|---|---|
| `characterize.py` | `--min-n` / `--max-n` | 20 / 600 | length window (training reaches N = 490; beyond that is flagged `extrapolated`) |
| | `--min-idr-frac` | 0.9 | whole-protein rows: fraction of residues inside IDRs |
| | `--sample` | – | characterize only K random chains (seed 0) for a quick preview |
| | `--jobs` | 8 | descriptor worker processes (`spawn`; JAX is threaded) |
| | `--out` | `results/predictions.csv` | also writes the same table as `.parquet` |
| `domain_map.py` | `--q` | 0.99 | validation quantile of nearest-training distance that marks outliers |
| `rg_groups.py` | `--centers` | 1.5…6 | ⟨R<sub>g</sub>⟩ group centres (nm) |
| | `--detail` | 2 3 5 | centres that get P(R<sub>g</sub>) percentile panels |
| | `--min-chains` | 50 | minimum group size before the ±1% window widens to 2%, 3% |
| | `--model` | `cf` | `cf` (closed form) or `net` (network) defines groups and columns |
| | `--keep-extrapolated` | off | include the `extrapolated` tier |
| `size_vs_nu.py` | `--color` | all five | any of `N s scd_neg scd_pos h`; one figure per coloring |
| `skew_pairs.py` | `--tol` / `--dskew` | 0.01 / 0.2 | size-match tolerance; skew-difference threshold |
| `nu_pair.py` | `--tol` | 0.03 | size-match tolerance for ⟨R<sub>g</sub>⟩ and normalized size |
| | `--min-n` | 60 | minimum N for the second, fully-`confident` pair |

> [!TIP]
> For a cheap end-to-end sanity check before spending hours on the full proteome, run `python proteome/characterize.py --sample 200 --jobs 8` first: it exercises the same descriptor, prediction, and flagging code on 200 random chains, and the printed tier distribution plus the median closed-form-vs-network agreement tell you immediately whether the model artifacts in `model/` are loading correctly.

Sources: [characterize.py](proteome/characterize.py#L103-L123), [domain_map.py](proteome/domain_map.py#L43-L46), [rg_groups.py](proteome/rg_groups.py#L122-L141), [size_vs_nu.py](proteome/size_vs_nu.py#L86-L100), [skew_pairs.py](proteome/skew_pairs.py#L39-L47), [nu_pair.py](proteome/nu_pair.py#L37-L41)

## Where to Go Next

The descriptors these scripts compute (s±, h, shd, fcr) are defined in [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations) and [Contact Energy Window Descriptor](10-contact-energy-window-descriptor); the ν, moments, and P(R<sub>g</sub>) columns come from [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) and [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation). The two predictor blocks (`net_*`, `cf_*`) are documented in [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) and [21-Parameter Closed Form](13-21-parameter-closed-form); the training proteins used as the validity reference come from [MD Frame Store and Tables](15-md-frame-store-and-tables), and the length/sticky regime behind the `sticky` flag is explained in [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation). To see how these proteome figures flow into the paper, continue to [Paper and Figure Generation](27-paper-and-figure-generation); for the composition-preserving shuffle experiments that reuse this pipeline, see [Sequence Shuffle Controls](26-sequence-shuffle-controls).
