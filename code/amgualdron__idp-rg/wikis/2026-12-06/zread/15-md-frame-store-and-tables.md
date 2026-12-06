

This page documents the physical data layer of **idp-rg**: the MD frame store that holds 30,000 sampled R_g values per simulated protein, and the four CSV tables in `data/` that describe, fit, and benchmark those proteins. It explains the store's layout, each table's schema, the access API in `idprg/data.py`, and — critically — how the tables feed the training pipeline. This page sits between [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits) (which produced the fits table) and [Cluster-Based Split Discipline](16-cluster-based-split-discipline) (which governs the `split` column).

Sources: [data/README.md](data/README.md#L1-L16), [idprg/data.py](idprg/data.py#L1-L10)

## Simulation Provenance: Where the Frames Come From

Every one of the **4,743 sequences** was simulated with the HPS1 coarse-grained model (Dignon et al., 2018): one bead per residue, Ashbaugh–Hatch short-range interactions with per-residue hydropathies λ, and screened Coulomb interactions. All runs share identical conditions — 298 K, 150 mM salt (Debye screening κ = 1.274 nm⁻¹, Bjerrum length 0.7147 nm) — and the radius of gyration R_g was recorded at every saved frame. Runs were designed for roughly **0.5·N^2.2 frames**, so trajectory length scales superlinearly with chain length. The moment statistics in the protein table come from the *full* trajectory, not from the frame subsample.

Sources: [data/README.md](data/README.md#L3-L15)

Before any table existed, the 4,743 runs passed through a three-step cleaning filter that produced the 4,609 proteins you see in the released tables. First, **integrity**: the coefficient of variation of R_g must be ≤ 0.5, which removes exactly the 89 trajectories containing frames beyond the rigid-rod limit (simulation blow-ups). Second, **statistical precision**: the relative standard error of ⟨R_g⟩ must be ≤ 3%, computed as CV/√n_eff with an effective sample count n_eff = 170 × (run length / median run length) — the 170 calibrated on replicate simulations of identical sequences; this removes runs that stopped well short of their design length. Third, **N ≥ 20**. Finally, protein 6029 was dropped by hand because its *stored* frames are corrupt (44% are a single value) even though its full-trajectory moments are fine.

Sources: [data/README.md](data/README.md#L17-L30)

## The Frame Store: One Array Outside the Repository

The frame store is a single NumPy file, `idp_rg_frames.npy`, that is **not distributed in the repository** (543 MiB): a float32 array of shape **(4743, 30000)** holding R_g in nm, with a documented SHA-256 (`eef04250…`) for integrity verification. Each row is a random subsample of one trajectory — 30,000 values, **rounded to 0.001 nm**, stored in random order. Shorter runs were padded by resampling to reach 30,000 entries; 1,890 of the proteins ran for fewer than 30,000 frames, so padding is common rather than exceptional. The benchmark proteins' full HPS1 R_g trajectories (`<trajectory>_pooled_timeseries.csv`) are likewise external and used only for figure generation.

Sources: [data/README.md](data/README.md#L118-L125), [data/README.md](data/README.md#L10-L13)

Access goes through one function, `data.frames()`, which resolves the path from its argument or the `IDPRG_FRAMES` environment variable, opens the array with `mmap_mode="r"` (so the 543 MiB file is never fully loaded), and **validates both shape and dtype** before returning the memory map. Every frame-consuming CLI command accepts `--frames PATH` and propagates it via this environment variable, so a missing store fails fast with an explicit message instead of a shape mismatch deep inside training.

Sources: [idprg/data.py](idprg/data.py#L62-L71), [idprg/cli.py](idprg/cli.py#L161)

> [!TIP]
> The frame store retains **all 4,743 pre-cleaning runs**, while `proteins.csv` holds only the surviving 4,609. The join key is the `frame_row` column: gaps in its values mark discarded runs. This design means cleaning decisions never destroy simulation data — a row can be re-admitted by editing the table alone.

## The Protein Table: `proteins.csv`

`proteins.csv` is the central join table: one row per cleaned protein (4,609 rows), carrying identity, split assignment, descriptors, MD moments, and the frame-store pointer. Its 21 columns fall into four groups, verified against the file header:

| Group | Columns | Content |
|---|---|---|
| Identity & split | `id`, `split`, `cluster` | simulation id; `train`/`val`/`test`; MMseqs2 cluster (30% identity) |
| Trajectory link | `frame_row`, `n_frames`, `N` | frame-store row index; full-trajectory length; chain length |
| MD moments | `rg_mean`, `rg_std`, `rg_skew`, `rg_exkurt` | ⟨R_g⟩, σ, skewness, excess kurtosis over the **full** trajectory |
| Sequence & descriptors | `log_seq_length` … `mean_hydro`, `sequence` | the network's inputs (`scd_pos`, `scd_neg`, `shd`, `contact_energy`, `fcr`, `patch_neg`, `patch_neu`, `frac_sticky`) plus ⟨λ⟩ and the one-letter sequence |

The descriptor block is a frozen snapshot: recomputing the descriptors from the `sequence` column with `idprg.descriptors` agrees to 1e-15, so the table can be treated as self-consistent without re-derivation.

Sources: [data/README.md](data/README.md#L52-L66), [data/proteins.csv](data/proteins.csv#L1-L4)

A subtle but important consequence of the cleaning story: the MD moments and the frame store are **not redundant views of the same data**. The moments are computed from the complete trajectory; the store holds only a rounded, shuffled subsample with resampling padding. Protein 6029 was excluded precisely because this distinction failed — its subsample collapsed while its trajectory statistics remained sound. Any analysis that bypasses `proteins.csv` and reads raw store rows directly inherits this risk.

Sources: [data/README.md](data/README.md#L11-L15), [data/README.md](data/README.md#L29-L30)

## The MD Fits Table: `md_fits.csv`

`md_fits.csv` holds the per-protein maximum-likelihood fits of the two-exponent distribution to each training and validation protein's stored frames — 3,918 rows (train + val; test proteins are never fitted). Each row carries one **free fit** (all three parameters free, plus the NLL per frame) and three **law-constrained fits** per training split, where ln A is pinned to that split's amplitude law and only (ln S_m, u) are refitted:

| Column(s) | Meaning |
|---|---|
| `id` | simulation id, joining to `proteins.csv` |
| `lnA`, `lnSm`, `u`, `nll` | free fit: (ln A, ln S_m, u) and NLL per frame |
| `lnSm_standard`, `u_standard` | law-constrained fit with ln A fixed to the *standard* training split's amplitude law |
| `lnSm_length`, `u_length` | same, with the *length-extrapolation* split's law |
| `lnSm_sticky`, `u_sticky` | same, with the *sticky-extrapolation* split's law |

The underlying optimizer (in `idprg/mdfit.py`) runs L-BFGS-B followed by Nelder–Mead from multiple starts, with bounds ln A ∈ [−5, 12] and u ∈ [−8, 8]; free-fit starts place ln S_m at the mode of a log-normal matched to the moments of ln R_g, with ν initialized at the Flory value 0.588 or at 0.5. Law-constrained fits warm-start from the free fit. The fitting mathematics themselves are covered in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits).

Sources: [data/README.md](data/README.md#L68-L77), [data/md_fits.csv](data/md_fits.csv#L1-L2), [idprg/mdfit.py](idprg/mdfit.py#L1-L19), [idprg/mdfit.py](idprg/mdfit.py#L50-L77)

## Three Consumers: How the Tables Drive Model Building

`md_fits.csv` is not a result artifact — it is the **starting point of every released model**. Three distinct consumers read it:

| Consumer | Columns read | Role |
|---|---|---|
| `network.law_start()` | free `lnA`, `u` of the fit proteins | least-squares projection onto the law covariates [1, ν, ν², 1/N, ⟨λ⟩, s⁺] gives the amplitude law's initial coefficients |
| `network.train()` | `lnSm_<split>`, `u_<split>` (law-constrained) | the network's two **fixed offsets**: b_S and u₀ are their means over the fit proteins |
| `closed_form.fit()` | free `lnA`, `lnSm`, `u` | ridge regressions on the free fits provide the warm start for the L-BFGS-B fit |

The same law-computation pattern is reused by the table's own regeneration command: `cmd_fit_md` first derives each training split's law via `network.law_start` over that split's fit proteins, then fits every protein against it — so the law-constrained columns in the released table and any refit are generated by identical logic.

Sources: [idprg/network.py](idprg/network.py#L77-L96), [idprg/closed_form.py](idprg/closed_form.py#L9-L14), [idprg/closed_form.py](idprg/closed_form.py#L32-L33), [idprg/cli.py](idprg/cli.py#L123-L147)

## Regenerating the Table: `idprg fit-md`

The table can be reproduced end-to-end with `idprg fit-md`, which demonstrates that `md_fits.csv` is fully determined by the frame store plus the protein table. The command validates frame-store access first, computes the three per-split laws, then distributes per-protein fits across a `ProcessPoolExecutor` (default 4 jobs, chunk size 8) — each worker re-opens the memory-mapped store independently. Finally it prints the maximum absolute deviation between each refitted column and the released table, turning reproduction into a numeric check rather than a visual one.

| Option | Default | Purpose |
|---|---|---|
| `--frames PATH` | `$IDPRG_FRAMES` | location of `idp_rg_frames.npy` (required) |
| `--jobs N` | 4 | parallel fit workers |
| `--sample N` | all 3,918 | fit only N random proteins — a fast reproduction spot-check |
| `--out PATH` | required | output CSV path |

Sources: [idprg/cli.py](idprg/cli.py#L135-L155), [idprg/cli.py](idprg/cli.py#L203-L208), [data/README.md](data/README.md#L70)

## Compressed Frame Access: The `compress`/`packed` Pattern

Two small functions define how frames reach the likelihood objectives. `compress()` exploits the 0.001 nm rounding: it returns the **unique positive finite values and their counts** instead of 30,000 raw frames — exactly the sufficient representation for a weighted NLL sum. `packed()` applies this per protein and flattens the result into `(ln Rg, count, segment index, n_proteins)`, so all proteins of a split become a single array pair and one vectorized JAX objective handles the whole set.

> [!TIP]
> The training loop deliberately does **not** use `packed()`: `network.train` slices full 30,000-frame rows via `frame_row` and redraws 1,024 random frames per protein every batch, trading exact compression for stochastic subsampling of the store. The closed form, by contrast, uses `packed()` over *all* stored frames — deterministic and complete.

Sources: [idprg/data.py](idprg/data.py#L74-L88), [idprg/network.py](idprg/network.py#L97), [idprg/network.py](idprg/network.py#L114-L121)

## Benchmark Tables: Held-Out Experimental Ground Truth

`benchmark.csv` and `benchmark_methods.csv` form a strictly held-out comparison set of **122 proteins** with literature SAXS R_g values; the README states they were not used for any fitting or selection. `benchmark.csv` merges literature entries sharing a sequence (averaging their SAXS values, tracked in `n_entries` and `aliases`) and links each to its HPS1 simulation via `trajectories` and `n_frames`. `benchmark_methods.csv` mirrors the same row order with ⟨R_g⟩ from six alternative methods — ALBATROSS, idpGAN, Zheng et al. 2020, AFRC, Mpipi-GG, and CALVADOS 2 — and is used only for the paper's methods comparison. Evaluation against this set runs through `idprg evaluate --set benchmark`; full context is in [SAXS Experimental Benchmark](22-saxs-experimental-benchmark) and [Alternative Predictor Landscape](24-alternative-predictor-landscape).

Sources: [data/README.md](data/README.md#L82-L116), [idprg/cli.py](idprg/cli.py#L73-L83)

## Access API Summary

Everything above is reachable through `idprg.data`, a deliberately thin module of loaders plus the split router:

| Member | Returns | Notes |
|---|---|---|
| `proteins()` | DataFrame | the 4,609-row protein table |
| `md_fits()` | DataFrame | the 3,918-row fits table |
| `benchmark()` | DataFrame | the 122-protein SAXS benchmark |
| `split(table, name, fold)` | `(fit idx, eval idx)` | `standard` (val or 3 cluster-grouped CV folds), `test`, `length` (N ≤ 200 vs N ≥ 300), `sticky` (CE quartiles); extrapolation splits drop fit proteins sharing a cluster with evaluation proteins |
| `frames(path=None)` | `np.memmap` | memory-mapped, shape/dtype-validated store; path from argument or `IDPRG_FRAMES` |
| `compress(x)` | `(values, counts)` | unique positive rounded R_g values |
| `packed(F, rows)` | `(ln Rg, counts, segments, n)` | flattened compressed frames for JAX objectives |

Module-level constants encode the store's contract: `FRAMES_SHAPE = (4743, 30000)` and `FRAMES_ENV = "IDPRG_FRAMES"` enforce the array layout, while `NU_F = 0.57874` and `LN_A_F = -1.56603` record the Flory fit ln⟨R_g⟩ = LN_A_F + NU_F·ln N over the training proteins — reused by the network's baseline scaling. The split mechanics are elaborated in [Cluster-Based Split Discipline](16-cluster-based-split-discipline) and every command's flags in [CLI Command Reference](21-cli-command-reference).

Sources: [idprg/data.py](idprg/data.py#L17-L35), [idprg/data.py](idprg/data.py#L38-L59), [idprg/data.py](idprg/data.py#L62-L88)

## How the Pieces Fit Together

```mermaid
flowchart LR
    FS[("idp_rg_frames.npy<br/>float32 (4743, 30000)<br/>not in repo")]
    P[("proteins.csv<br/>4,609 rows<br/>frame_row, split, descriptors")]
    M[("md_fits.csv<br/>3,918 rows<br/>free + law-constrained fits")]
    B[("benchmark.csv /<br/>benchmark_methods.csv")]

    FR["data.frames() → memmap"]
    CP["compress / packed"]
    LS["network.law_start()"]
    NET["network.train()<br/>1,024 random frames/batch"]
    MF["mdfit.fit_free / fit_law"]
    CF["closed_form.fit()"]
    EV["evaluate --set benchmark"]

    P -- "frame_row" --> FS
    FS --> FR
    FR --> NET
    FR --> CP --> MF
    CP --> CF
    M -- "free lnA, u" --> LS --> NET
    M -- "law fits → b_S, u₀" --> NET
    M -- "free fits → ridge start" --> CF
    MF -- "regenerates via fit-md" --> M
    B --> EV
```

Reading onward: the fits that populate `md_fits.csv` are derived in [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits) and consumed during [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training); the `split` column's cluster-based construction is the subject of [Cluster-Based Split Discipline](16-cluster-based-split-discipline).
