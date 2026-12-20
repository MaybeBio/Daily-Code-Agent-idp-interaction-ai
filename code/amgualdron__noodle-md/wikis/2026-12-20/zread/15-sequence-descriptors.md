

This page explains the **sequence descriptors** of noodle-md: ten numbers computed from a protein's amino-acid sequence *alone*, before any simulation runs. It covers what each descriptor measures, the model parameters they are derived from, the exact `kappa` implementation, and when and where the code computes them. Descriptors are the "input side" of a run's results table — for the "output side" (quantities measured from trajectories), see [Observables and Block Errors](14-observables-and-block-errors).

Sources: [descriptors.py](src/descriptors.py#L1-L7), [OBSERVABLES.md](OBSERVABLES.md#L108-L112)

## What Descriptors Are

A descriptor is a number derived purely from the one-letter sequence — no trajectory, no force field evaluation, no simulation time. Conceptually they fall into three families: **composition** (how much charge and hydropathy the sequence carries), **patterning** (how those charges and hydrophobes are arranged along the chain), and **identity** (`N`, the length). Because they cost almost nothing to compute, they are written into a run's `manifest.csv` at launch time — one row per protein × physics set — and sit alongside the simulation averages that `noodle analyze` adds later, so every results row is immediately interpretable without opening a single trajectory.

The formulas and column names deliberately mirror the group's `idp-rg` project, so descriptor tables from different tools join directly on these columns. The glossary entry is one line: *a number computed from the sequence alone*.

Sources: [descriptors.py](src/descriptors.py#L1-L7), [launch_run.py](src/launch_run.py#L270-L273), [REFERENCE.md](REFERENCE.md#L78)

```mermaid
flowchart LR
    subgraph inputs["Model-native per-residue parameters"]
        AA["AA_PARAMS table<br/>charge q, hydropathy lambda"]
    end
    SEQ["One-letter sequence"] --> Q["q vector<br/>(charge per residue)"]
    SEQ --> L["lambda vector<br/>(hydropathy per residue)"]
    AA --> Q
    AA --> L
    Q --> D1["N, net_charge, ncpr<br/>fcr, f_plus, f_minus"]
    L --> D2["mean_hydro, shd"]
    Q --> D3["kappa, scd"]
    D1 --> M["manifest.csv<br/>(written at noodle launch)"]
    D2 --> M
    D3 --> M
    SIM["noodle analyze:<br/>simulation averages"] --> M
```

## The Descriptor Catalog

All ten descriptors are produced by a single function, `descriptors(sequence)`, which maps each letter to its model charge and hydropathy and returns a `{column: value}` dictionary. The table below is the authoritative catalog, matching the columns of `manifest.csv` exactly and in the same order.

| column | measures | definition |
|---|---|---|
| `N` | length | number of residues |
| `net_charge` | net charge | Σᵢ qᵢ, in units of e |
| `ncpr` | net charge per residue | net_charge / N |
| `fcr` | fraction of charged residues | residues with q ≠ 0 (histidine included) / N |
| `f_plus` | positive charge per residue | Σ of positive qᵢ / N |
| `f_minus` | negative charge per residue | Σ of \|qᵢ\| over negative qᵢ / N |
| `mean_hydro` | mean hydropathy | ⟨λ⟩ |
| `kappa` | charge patterning (Das & Pappu 2013) | 0 = charges well mixed, 1 = segregated into blocks |
| `scd` | sequence charge decoration (Sawle & Ghosh 2015) | Σᵢ<ᵢⱼ qᵢqⱼ\|i−j\|^1/2 / N; negative favours compaction |
| `shd` | sequence hydropathy decoration (Zheng et al. 2020) | Σᵢ<ⱼ (λᵢ+λⱼ)\|i−j\|^−1 / N; rewards close hydrophobes |

Sources: [OBSERVABLES.md](OBSERVABLES.md#L114-L125), [descriptors.py](src/descriptors.py#L100-L108), [descriptors.py](src/descriptors.py#L8-L22)

## The Residue Parameters Behind Them

Descriptors deliberately use **the model's own residue table** (`AA_PARAMS` in `forcefield.py`), not an external scale. In the HPS model of Dignon et al. 2018, each amino acid is one bead with a charge in units of e and a hydropathy λ scaled from 0 (most hydrophilic) to 1 (most hydrophobic). This means descriptor values are consistent with what the simulation will actually feel: `mean_hydro` is the mean of the very λ values used to set hydrophobic attraction, and `net_charge` is the sum of the very charges the electrostatics will act on.

| residue(s) | charge q | role in descriptors |
|---|---|---|
| K, R | +1.0 | fill `f_plus`; drive positive blocks in `kappa` |
| D, E | −1.0 | fill `f_minus`; drive negative blocks in `kappa` |
| H | **+0.5** | half-counted in charges; **counts as charged** for `fcr` |
| all others | 0.0 | neutral residues in `kappa`'s block placement |

Sources: [forcefield.py](src/forcefield.py#L27-L51), [descriptors.py](src/descriptors.py#L3-L5)

## Charge Patterning: `scd`, `shd` and `kappa`

The two "decoration" descriptors are symmetric pairwise sums over the whole chain. `scd` weights charge pairs by √(separation): opposite charges that sit far apart contribute negatively (a repulsive-ish, expanding pattern), same-sign charges nearby contribute positively (an attractive, compacting one). `shd` does the same for hydropathy, weighting by 1/separation so only *nearby* hydrophobic residues matter — it measures how hydrophobes cluster along the chain rather than their average. Implementation-wise, both are computed with an outer-product construction (`np.subtract.outer` for the separation matrix, `np.tril` for the i < j half), which makes them concise vectorized numpy over an O(N²) pair matrix.

Sources: [descriptors.py](src/descriptors.py#L34-L44), [OBSERVABLES.md](OBSERVABLES.md#L123-L124)

`kappa` is the most intricate. It follows Das & Pappu 2013 as implemented in localCIDER: for windows of *g* consecutive residues, compute the charge asymmetry σ = (f₊ − f₋)² / (f₊ + f₋), compare each window's σ to the whole-sequence σ, and average the squared differences (this quantity is `delta`). The code then normalizes by the largest achievable `delta` over maximally segregated rearrangements of *the same* charges, averaged over blob sizes 5 and 6 (`KAPPA_BLOBS`).

```mermaid
flowchart TD
    Q["charge vector q"] --> SIG["sigma of whole sequence<br/>charge_asymmetry(f+, f-)"]
    Q --> W["sliding windows of g = 5 and 6 residues<br/>(cumsum-based window means)"]
    W --> SIGB["sigma per window"]
    SIGB --> DELTA["delta_g = mean (sigma_window - sigma_seq)^2"]
    SIG --> DELTA
    Q --> SORT["sorted charges + neutral count"]
    SORT --> CAND["enumerate segregated candidates:<br/>+ block, - block (either order),<br/>histidines at either end of + block,<br/>neutrals split at the ends or between blocks"]
    CAND --> DELTAMAX["delta_max = max delta over candidates,<br/>summed over g = 5, 6"]
    DELTA --> KAPPA["kappa = (delta5 + delta6) / delta_max"]
    DELTAMAX --> KAPPA
    Q -->|no charges at all| NAN["kappa = empty (NaN)"]
```

The candidate enumeration has one subtle optimization worth knowing: once the charged blocks sit at least one blob-width away from both sequence ends, shifting the neutral residues changes no window's content, so only splits *near either end* of the neutral run are tried (plus the between-blocks placement).

> [!TIP]
> Kappa's normalization is exact, not a heuristic: `delta_max` is found by explicitly constructing every maximally segregated candidate sequence (both block orders, histidines at either end of the positive block) and taking the true maximum `delta` — this is why kappa can be trusted as "0 mixed … 1 blocked" for almost all sequences.

Sources: [descriptors.py](src/descriptors.py#L31), [descriptors.py](src/descriptors.py#L47-L97), [OBSERVABLES.md](OBSERVABLES.md#L127-L140)

## When Descriptors Are Computed: The Launch Path

Descriptors enter the workflow at a precise point: **the first `noodle launch`**, after validation but before any simulation starts. The pipeline is: the sequence CSV is located (in the run folder or the shared `sequences/` directory), validated (required `id`/`sequence` columns, unique names, letters restricted to the 20 standard amino acids, rows longer than `max_residues` skipped), then `descriptors()` runs on every selected protein with a progress line — *"Computing the sequence descriptors of N proteins for manifest.csv"* — and the results are frozen into `manifest.csv` together with the run's physics conditions and provenance columns (`source_csv`, `source_row`).

Two properties of this design matter for correctness. First, the run is **frozen**: the sequences themselves are copied into `tasks.csv`, and later edits to the shared CSV never retroactively change a launched run — including its descriptor values. Second, `noodle analyze` only *appends* to `manifest.csv` (replicates, observables, diagnostics); the columns written at launch stay untouched, so descriptor columns are always the launch-time truth.

Sources: [launch_run.py](src/launch_run.py#L148-L194), [launch_run.py](src/launch_run.py#L270-L284), [launch_run.py](src/launch_run.py#L5-L8), [analyze_run.py](src/analyze_run.py#L10-L12)

> [!TIP]
> Because descriptors are computed only once at launch, a run of 12,000 proteins pays their O(N²) `scd`/`shd`/`kappa` cost exactly once per protein (not per task), and physics sets multiply the rows without recomputing anything — `write_manifest` computes one descriptor dict per protein and spreads it across every physics-set row.

## Pre-Filtering Sequences with the Bundled Sets

The descriptors are not only an output — the two bundled sequence sets ship with them **pre-computed as CSV columns**, so you can select proteins by charge, hydropathy or patterning *before* spending any compute. `human_idrs_12k.csv` (12,000 human disordered regions, 20–599 residues) and `mobidb_idps_15k.csv` (15,000 disordered proteins, 20–500 residues) both carry the full descriptor block (`N`, `net_charge`, `ncpr`, `fcr`, `f_plus`, `f_minus`, `mean_hydro`, `kappa`, `scd`, `shd`), and these are **the same numbers, from the same formulas, that the run's `manifest.csv` gets** — so pre-filtering choices and post-run results join on identical quantities.

| aspect | bundled sets in `sequences/` | your own CSV |
|---|---|---|
| required columns | `id`, `sequence` (plus metadata and descriptors) | `id` (unique), `sequence` (one-letter code) |
| descriptor columns | already present, computed with `descriptors.py` | filled in by `noodle launch` into `manifest.csv` |
| location | read in place, no copy | place in the run folder or `sequences/` |

Sources: [README.md](README.md#L134-L143), [sequences/human_idrs_12k.csv](sequences/human_idrs_12k.csv#L1-L2), [launch_run.py](src/launch_run.py#L148-L161)

## Caveats and Interpretation

A few behaviours are documented quirks rather than bugs, and knowing them prevents misreading a results table:

| situation | behaviour | why |
|---|---|---|
| sequence has no charges at all | `kappa` is **empty** | no charge asymmetry exists to normalize against; the code returns NaN when `q.any()` is false |
| ~2% of sequences, mostly `fcr` < 0.2 | `kappa` comes out **slightly above 1** | with few charges, spreading them evenly beats *any* block arrangement, so `delta_max` under-normalizes; kappa "says little" here |
| sequence contains histidines | counted as **charged** in `fcr`, half-counted (+0.5) in every charge sum | histidine carries q = +0.5 in the HPS table |
| don't confuse κ's | sequence `kappa` (patterning) is unrelated to `shape_anisotropy`, whose symbol κ² is noted in OBSERVABLES.md as "not the sequence κ" | same Greek letter, different quantities in adjacent columns |

Sources: [descriptors.py](src/descriptors.py#L14-L18), [descriptors.py](src/descriptors.py#L78-L80), [OBSERVABLES.md](OBSERVABLES.md#L127-L140), [OBSERVABLES.md](OBSERVABLES.md#L164)

## Where to Go Next

Descriptors are the input-side columns of the results tables; the natural continuation is the output side: [Observables and Block Errors](14-observables-and-block-errors) defines every trajectory-derived column and its error bars, and [Run Folder File Protocol](16-run-folder-file-protocol) explains where `manifest.csv`, `tasks.csv` and `analysis/` files live and what freezes when. To understand where the charges and hydropathies themselves come from, read [HPS Model and Force Field](6-hps-model-and-force-field); to see the validation and freezing steps surrounding descriptor computation in context, see [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation). For the full pipeline picture that places this stage, consult [Architecture and Pipeline Overview](5-architecture-and-pipeline-overview).
