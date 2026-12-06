

This page documents the composition-preserving sequence shuffle control implemented in `proteome/shuffle_search.py` and visualized by `proteome/shuffle_plot.py`. The control answers a single question: **how far can residue order alone move P(R_g)?** It works by re-arranging the residues of real human intrinsically disordered regions (IDRs) without changing their amino-acid composition — so every composition-only descriptor is frozen — and then Monte-Carlo-searching the space of permutations that stays inside the model's training domain, scored by the network predictor. It sits in the [Proteome Analyses](25-proteome-wide-profiling-scripts) group, downstream of the proteome-wide profiling scripts that produce `predictions.parquet`.

Sources: [shuffle_search.py](proteome/shuffle_search.py#L1-L24), [shuffle_plot.py](proteome/shuffle_plot.py#L1-L8)

## The Control Problem: Order Versus Composition

The predictor reads a sequence only through ten descriptors — `log_seq_length` plus the nine columns in `descriptors.INPUTS`/`COLUMNS` (scd_pos, scd_neg, shd, contact_energy, fcr, patch_neg, patch_neu, frac_sticky, mean_hydro). Shuffling a sequence permutes residues but preserves the residue multiset, so it exactly partitions these descriptors into two classes: a **frozen composition block** and a **free order-dependent block**. The shuffle search explores precisely the null space of the frozen block, meaning any change the model reports is attributable to sequence ordering — charge patterning (SCD), hydropathy decoration (SHD), local patching, and window contact energy — not to bulk composition.

| Descriptor group | Members | Under a permutation-preserving shuffle | Sensitive to |
|---|---|---|---|
| Length | `N`, `log_seq_length` | **Fixed** | residue count |
| Composition | `fcr`, `frac_sticky`, `mean_hydro` (⟨λ⟩) | **Fixed** | residue counts only |
| Charge patterning | `scd_pos`, `scd_neg` (SCD = Σ q_i q_j √\|i−j\| / N, asinh-squashed) | **Free** | pair order × distance |
| Hydropathy decoration | `shd` (Σ (λ_i+λ_j)/\|i−j\| / N) | **Free** | pair order × distance |
| Local clustering | `patch_neg`, `patch_neu` (adjacent same-charge pair fractions) | **Free** | adjacency |
| Window contacts | `contact_energy` (loop-entropy-weighted window score) | **Free** | segment organization |

Sources: [descriptors.py](idprg/descriptors.py#L1-L15), [descriptors.py](idprg/descriptors.py#L31-L32), [descriptors.py](idprg/descriptors.py#L106-L114)

This split is also why the candidates are chosen the way they are: charged residues have low λ in the HPS1 parameter set, so fcr and ⟨λ⟩ naturally **anticorrelate** across the proteome. Sequences rich in *both* are the rare, informative corner where the order-dependent descriptors have the most room to move while the frozen ones stay extreme.

Sources: [shuffle_search.py](proteome/shuffle_search.py#L7-L8), [descriptors.py](idprg/descriptors.py#L20-L25)

## Candidate Selection: Long, Charge-and-Hydropathy-Rich IDRs

The default candidate pool is built by `candidates()`. It starts from `proteome/results/predictions.parquet` via `rg_groups.chains()` (one row per distinct sequence, extrapolated tier dropped), removes every chain listed in `domain_outliers.csv` (the far-from-training chains flagged by `proteome/domain_map.py`), keeps chains with **200 ≤ N ≤ 450**, and ranks by `min(z(fcr), z(⟨λ⟩))` — the z-score of whichever of the two composition extrema is weaker. Taking the top `--n-candidates` (default 6) therefore selects IDRs that are simultaneously charge-rich and hydropathy-rich. Passing `--chains Q6ZQX7_idr2 ...` bypasses selection entirely and reads the named chains straight from `predictions.parquet`.

Sources: [shuffle_search.py](proteome/shuffle_search.py#L164-L170), [shuffle_search.py](proteome/shuffle_search.py#L197-L203), [rg_groups.py](proteome/rg_groups.py#L37-L42), [domain_map.py](proteome/domain_map.py#L94-L97)

## Proposal Moves and the Domain Guard

Every proposal is drawn from a three-move set that provably preserves the amino-acid multiset: with probability 1/2 **swap two residues**, with probability 1/4 **translocate** a segment of 2 to N/4 residues to a new position, and with probability 1/4 **reverse** a segment in place. The plain `shuffle()` used for the random baseline is a uniform Fisher-Yates permutation. These are the only generators used, so N, fcr, ⟨λ⟩ and frac_sticky are invariants of the entire walk by construction.

Sources: [shuffle_search.py](proteome/shuffle_search.py#L68-L89)

The search would otherwise be free to wander into extrapolation, so every proposal must pass the `Domain` guard: all ten descriptors (`DIMS = log_seq_length + descriptors.COLUMNS`) must lie within the **training min–max**, *and* the Euclidean distance to the nearest training protein in standardized descriptor space (a `scipy cKDTree` over training rows, standardized by training mean/std) must stay within the **validation 99th percentile** of that distance — the identical construction used to flag proteome outliers in `domain_map.py`. Out-of-domain proposals receive a value of −∞ and are never accepted.

> [!TIP]
> The validation-quantile nearest-neighbor cutoff is the anti-cheat device of the whole experiment: it stops the optimizer from "discovering" large ⟨R_g⟩ swings by sliding into a region of descriptor space the model never saw, which would confound the order-versus-composition comparison.

Sources: [shuffle_search.py](proteome/shuffle_search.py#L45-L47), [shuffle_search.py](proteome/shuffle_search.py#L50-L65), [domain_map.py](proteome/domain_map.py#L48-L56)

## The Annealed Walker Search

For each (candidate, objective) pair, `anneal()` runs `--walkers` (default 32) independent Metropolis walkers over `--steps` (default 400) steps. Walkers start from random **in-domain** shuffles (collected in batches of 20 walker-counts; the native sequence is the fallback if none qualify). One walker step proposes a move per walker, scores it through the `Scorer` — descriptors → domain mask → `network.parameters` → `dist.moments` — and accepts with probability min(1, exp((g−f)/T)), where f is the current objective value and T follows a **geometric annealing schedule from 0.05 down to 0.001**. The best state ever seen is tracked each step and appended to the convergence trace.

```mermaid
flowchart TB
    W["Walkers S with values f (from random in-domain shuffles)"] --> P["propose(): swap (1/2) · translocate ≤N/4 (1/4) · reverse segment (1/4)"]
    P --> D{"Domain guard passes?<br/>training min–max ∧ NN-dist ≤ val q99"}
    D -- "no" --> X["g = −∞ → always rejected"]
    D -- "yes" --> V["Scorer: descriptors → network → (⟨R_g⟩, skew)"]
    V --> M["Metropolis: accept if ln u < (g − f)/T"]
    M --> U["Update accepted walkers · track running best · append trace"]
    U --> C{"step < steps?"}
    C -- "yes (T: 0.05 → 0.001 geometric)" --> P
    C -- "no" --> E["Return best sequence + trace"]
```

The diagram above is a prerequisite reading of `anneal()`/`propose()`: acceptance is vectorized across walkers in one network batch per step, and rejected domains short-circuit before any model evaluation. Four objectives are optimized per candidate, each a monotone transform of a network moment:

| Objective | Value function f | What it pushes |
|---|---|---|
| `rg_max` | ln ⟨R_g⟩ | most expanded ensemble |
| `rg_min` | −ln ⟨R_g⟩ | most compact ensemble |
| `skew_max` | skewness | strongest high-R_g tail |
| `skew_min` | −skewness | strongest low-R_g tail |

Sources: [shuffle_search.py](proteome/shuffle_search.py#L45-L47), [shuffle_search.py](proteome/shuffle_search.py#L92-L150), [shuffle_search.py](proteome/shuffle_search.py#L111-L112)

## Random Baseline and Dual-Predictor Rescore

Two companion paths produce the comparison baselines. `randoms()` draws `--random` (default 1000) **plain unoptimized shuffles** per chain — split into four sub-tasks to parallelize — and records their descriptors plus the domain flags `in_domain` and `nn_dist`. Then `rescore()` re-scores *everything* (natives, optimized endpoints, and all random shuffles) uniformly through the machinery of `characterize.py`: full descriptors plus the closed form's thresholded contact-energy regressor `h`, both predictors' moments and distribution parameters (`net_*` and `cf_*` via `characterize.predictions()`), and the validity flags (`out_of_range`, `outside_1_99`, `sticky`, `compact`, `tier`) via `characterize.domain()` — with the `md_split` column dropped, since shuffled sequences match no simulated protein.

> [!TIP]
> Note the XLA pinning at the top of the file: `XLA_FLAGS` is set *before* `idprg` is imported to force single-threaded JAX per worker, and the `ProcessPoolExecutor` uses a `spawn` context. This keeps 16 processes each running a single-threaded JAX runtime instead of oversubscribing the machine with threads.

| CLI option | Default | Role |
|---|---|---|
| `--chains` | — | explicit candidate chains (from `predictions.parquet`); otherwise auto-select |
| `--n-candidates` | 6 | auto-selected candidates |
| `--walkers` | 32 | parallel Metropolis walkers per (chain, objective) |
| `--steps` | 400 | annealing steps per walker |
| `--random` | 1000 | plain shuffles per chain for the baseline cloud |
| `--jobs` | 16 | worker processes |
| `--seed` | 0 | base seed; anneal tasks use `seed + 100·i + j`, random tasks `seed + 7919·i + b` |

Sources: [shuffle_search.py](proteome/shuffle_search.py#L26-L33), [shuffle_search.py](proteome/shuffle_search.py#L153-L161), [shuffle_search.py](proteome/shuffle_search.py#L173-L183), [shuffle_search.py](proteome/shuffle_search.py#L205-L213), [characterize.py](proteome/characterize.py#L67-L102)

## Running the Search and Reading the Artifacts

A default run needs the proteome predictions to exist first (see [Proteome-Wide Profiling Scripts](25-proteome-wide-profiling-scripts)), then:

```
python proteome/shuffle_search.py                 # auto-selected candidates
python proteome/shuffle_search.py --chains Q6ZQX7_idr2 O95072_idr1
python proteome/shuffle_plot.py                   # figures (run search first)
```

The script writes five artifacts to `proteome/results/` and prints a per-chain summary of the 1st–99th percentile span of ⟨R_g⟩ and skewness among in-domain random shuffles — the empirical range that residue order alone reaches without optimization.

| Artifact | Content | Producer |
|---|---|---|
| `shuffle_search.csv` | one `native` row plus one row per objective per candidate; sequence, all descriptors, `h`, `nn_dist`, both predictors' moments and distribution parameters (`net_*`, `cf_*`), validity flags | `shuffle_search.py` |
| `shuffle_random.parquet` | every random shuffle with descriptors, `in_domain`/`nn_dist`, both predictors | `shuffle_search.py` |
| `shuffle_trace.csv` | best objective value per step per (chain, objective) — the convergence record | `shuffle_search.py` |
| `shuffle_search.png` | per candidate: the random cloud in the (⟨R_g⟩, skewness) plane with the native (star) and four optimized endpoints marked | `shuffle_plot.py` |
| `shuffle_search_pdfs.png` | per candidate: network P(R_g) of native (dashed) vs the four optimized sequences, drawn from the stored `net_lnA`/`net_S_m`/`net_nu` via `dist.pdf` | `shuffle_plot.py` |

![Random shuffles in the (mean Rg, skewness) plane with native and optimized endpoints](https://github.com/amgualdron/idp-rg/blob/main/proteome/results/shuffle_search.png?raw=true)

![Network P(Rg) of native vs composition-preserving optima](https://github.com/amgualdron/idp-rg/blob/main/proteome/results/shuffle_search_pdfs.png?raw=true)

Reading the figures: the grey cloud shows where uniform re-ordering lands; the distance of the native star from that cloud's center measures how unrepresentative the evolutionary sequence is of its own composition class; and the four colored markers show the extremes attainable when ordering is *adversarially* optimized under the domain guard. Because `shuffle_plot.py` re-plots from the CSVs, it can be re-run with different styling without re-running the search. Both figures share the common `style()`/`INK` palette defined in `rg_groups.py`.

Sources: [shuffle_search.py](proteome/shuffle_search.py#L215-L235), [shuffle_plot.py](proteome/shuffle_plot.py#L28-L88), [rg_groups.py](proteome/rg_groups.py#L76-L83)

## Where This Fits and Where to Go Next

The shuffle control completes the proteome-analysis arc: [Proteome-Wide Profiling Scripts](25-proteome-wide-profiling-scripts) builds `predictions.parquet` and the domain-outlier table this page consumes, while the mechanistic vocabulary used throughout — SCD/SHD squashing, the contact-energy window descriptor, the network's amplitude law, and the moments/quantile machinery the Scorer calls — is documented in [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations), [Contact Energy Window Descriptor](10-contact-energy-window-descriptor), [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law), and [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation). The train/val/test discipline behind the domain guard's calibration is covered in [Cluster-Based Split Discipline](16-cluster-based-split-discipline). To see how these results feed the manuscript, continue to [Paper and Figure Generation](27-paper-and-figure-generation).
