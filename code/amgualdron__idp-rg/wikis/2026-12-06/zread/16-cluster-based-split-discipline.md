

This page explains how `idp-rg` prevents sequence-similarity leakage between fitting and evaluation data. The 4,609 simulated proteins are not independent samples — many are close homologs — so every boundary the project draws between "data a model learns from" and "data a model is scored on" is drawn at the level of *sequence clusters*, never at the level of individual rows. You will learn where the clusters come from, how the single function `idprg.data.split` enforces cluster discipline across four split types and cross-validation folds, and how the CLI, training pipelines and tests consume those guarantees. Cluster discipline is one half of the leakage story; the *usage* discipline for the test split is covered separately in [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).

## Why Splitting by Cluster, Not by Protein

The protein table carries two authoritative columns for this design: `split` (`train`/`val`/`test`) and `cluster` (the sequence-cluster id). The clusters were produced upstream with MMseqs2 — `easy-cluster --min-seq-id 0.3 -c 0.8 --cov-mode 0 -s 7.5 --mask 0` — which collapses the 4,609 cleaned simulation sequences into **3,603 clusters** at ≥30% sequence identity with 80% coverage. An IDP library built from UniProt-style redundancy inevitably contains sibling sequences (same family, same domain architecture); if a 90%-identical pair straddled the train/val boundary, validation scores would silently flatter the model because the network memorizes composition-plus-length signatures rather than learning the physics of the two-exponent distribution.

The repository deliberately treats clustering as *data, not code*: `idprg` never re-runs MMseqs2. It reads the `cluster` column as ground truth and enforces the invariant downstream — in fold assignment, in extrapolation pruning, and in every training loop. The assignment itself (which cluster went to which split) is documented in the dataset README rather than recomputed.

Sources: [data/README.md](data/README.md#L32-L45), [data/README.md](data/README.md#L54-L66), [idprg/data.py](idprg/data.py#L26-L27)

## The Three Enforcement Layers

Cluster discipline in this codebase is not one mechanism but three stacked guarantees, each targeting a different boundary:

1. **Dataset-level assignment** — whole clusters were assigned to train/val/test at creation time, so *no validation or test protein shares a cluster with a training protein* (3,223 / 695 / 691 proteins respectively).
2. **Cluster-whole cross-validation folds** — the 3-fold CV used for model selection partitions the training split by cluster, so no fold-evaluation protein shares a cluster with its fold-fit proteins.
3. **Extrapolation fit-set pruning** — the `length` and `sticky` splits are carved out of the training split itself, so the fit set is *actively pruned* of any protein whose cluster appears in the evaluation set.

```mermaid
flowchart TD
    P["4,609 proteins<br/>data/proteins.csv"] --> C["MMseqs2 easy-cluster<br/>--min-seq-id 0.3 -c 0.8<br/>→ 3,603 clusters"]
    C --> A["Layer 1: cluster-whole assignment<br/>stratified by N-tercile × SCD sign<br/>clusters > 1% forced to train · seed 2026"]
    A --> TR["train · 3,223"]
    A --> VA["val · 695"]
    A --> TE["test · 691 (scored once)"]
    TR --> CV["Layer 2: CV folds 0–2<br/>rng(0) permutes clusters<br/>round-robin mod 3"]
    TR --> EX["Layer 3: length & sticky sub-splits<br/>N ≤ 200 vs N ≥ 300<br/>CE ≤ q75 vs CE ≥ q90"]
    EX --> PR["drop fit rows whose cluster<br/>appears in evaluation rows"]
    CV --> SEL["model selection only<br/>(never val/test)"]
    TR --> FIT["fit rows → network / closed form"]
    VA --> EVAL["standard evaluation (fold −1)"]
```

Layer 3 is the subtle one: `length` and `sticky` evaluation proteins *are* training proteins by label, so layer 1 provides no protection there — the pruning step at [idprg/data.py](idprg/data.py#L58) is the only thing standing between a 400-residue evaluation chain and its 250-residue cluster mate in the fit set.

Sources: [data/README.md](data/README.md#L34-L50), [idprg/data.py](idprg/data.py#L3-L9), [MODEL.md](MODEL.md#L79-L83)

## Anatomy of `data.split()`

Everything routes through one function: `split(table, name, fold=-1)` returns a `(fit index, evaluation index)` pair into the protein table. Four split names are legal (`SPLITS = ("standard", "test", "length", "sticky")`), and `N_FOLDS = 3` governs CV granularity:

| `name` | fit rows | evaluation rows | cluster guarantee |
|---|---|---|---|
| `standard`, fold −1 | all `train` (3,223) | `val` rows (695) | layer 1 (assignment) |
| `standard`, fold 0–2 | training rows of other folds | fold k's training rows | layer 2 (whole clusters per fold) |
| `test` | all `train` (3,223) | `test` rows (691) | layer 1 (assignment) |
| `length` | training rows with `N ≤ 200`, pruned | training rows with `N ≥ 300` (602 scored) | layer 3 (pruning) |
| `sticky` | training rows with CE ≤ q75, pruned | training rows with CE ≥ q90 (323 scored) | layer 3 (pruning) |

The fold mechanics ([idprg/data.py](idprg/data.py#L44-L47)) are worth reading line by line. The function collects `np.unique` of the cluster ids among training rows, **permutes them with `np.random.default_rng(0)`** — a fixed seed, independent of the training seed 42 — and assigns clusters round-robin (`arange(len(cl)) % N_FOLDS`). Each training protein then inherits its cluster's fold via a `map`, so a cluster can never straddle folds. Evaluation of fold k uses `tr[k == fold]`, fitting uses `tr[k != fold]`; the disjoint union recovers exactly the 3,223 training rows.

> [!TIP]
> The seed-0 RNG inside `split()` is load-bearing for reproducibility: `idprg train --fold k` and `idprg evaluate --set cvk` derive identical fold membership on any machine, any date. Do not "improve" this by seeding from time or from the training seed — the CV comparison between the 24- and 21-parameter closed forms depends on this fixed partition.

Note the asymmetry with layer 1: fold assignment is *not* stratified (no length/SCD balancing), because stratification already happened once, at dataset level, and >1%-of-dataset clusters were all forced into training — folds only ever contain small clusters. This keeps the fold code at five lines while preserving the cluster-whole invariant.

Sources: [idprg/data.py](idprg/data.py#L38-L59), [idprg/data.py](idprg/data.py#L19-L20)

## Top-Level Assignment: Stratified, Cluster-Whole, Seeded

The dataset README records exactly how layers of split labels were drawn. Clusters were **stratified along two axes** — the tercile of their median chain length `N`, and the majority sign of the SCD (positive vs. negative charge patterning) — so that train/val/test have comparable coverage of the compact/expanded and charge-segregated/charge-blocky regimes. Two safety rules override the random draw: every cluster holding more than 1% of the proteins went to training (the biggest sequence families are not wasted on evaluation), and the random seed was 2026.

The result is a 3,223 / 695 / 691 train/val/test split. One further consequence is easy to miss: ancillary tables inherit the discipline. `data/md_fits.csv` contains per-protein distribution fits for **3,918 = 3,223 + 695** rows — training and validation proteins only, no test rows — and the `lnSm_<split>`, `u_<split>` columns of that table are law-constrained fits computed from each split's own fit proteins (`cmd_fit_md` builds them per split via `data.split(P, s)[0]`), so even the starting constants of a model trained on `length` or `sticky` never see evaluation proteins of that split. For how these per-protein fits are produced and used, see [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits).

Sources: [data/README.md](data/README.md#L44-L45), [data/README.md](data/README.md#L38-L42), [idprg/cli.py](idprg/cli.py#L146), [data/README.md](data/README.md#L70-L80)

## Cluster-Whole Cross-Validation Folds

Why do folds exist at all, when a validation split already does? Because hyperparameter and architecture choices need a feedback loop that touches neither `val` nor `test`. The project's rule (recorded in the README's split-usage table) is: all fitting uses training proteins; **model choices are made by CV inside the training split and on the length/sticky extrapolation splits**; the validation split only compares final candidates; the test split is scored once per released model. This is how the 21-parameter closed form was selected against the 24-parameter version — via `idprg fit-closed-form --fold 0|1|2`, pooled into `results/closed_form_cv.csv` — with the ethical caveats of that history deferred to [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).

Every training entry point plumbs folds through the same call. `cmd_train` and `cmd_fit_closed_form` accept `--split` and `--fold` and immediately delegate to `data.split(P, args.split, args.fold)`; `network.train` then receives only the fit-row indices, standardizes inputs and sets the fixed offsets `b_S`, `u_0` *from fit rows only*, and starts the amplitude law from `law_start(proteins, md_fits, fit_ids)` — least squares restricted to fit proteins. The cluster discipline therefore propagates into every derived quantity of a training run, not just the gradient data.

Sources: [data/README.md](data/README.md#L46-L50), [idprg/cli.py](idprg/cli.py#L94-L121), [idprg/network.py](idprg/network.py#L77-L96), [MODEL.md](MODEL.md#L76-L77)

## Extrapolation Splits: Pruning Cluster Mates

The `length` split fits on training proteins with `N ≤ 200` and evaluates on `N ≥ 300` (scored chains are up to 2.45× longer than any fitted chain); the `sticky` split fits on training proteins with contact energy at or below the training 75th percentile (CE ≤ 0.333) and evaluates on the ≥ 90th percentile regime (CE ≥ 1.035). Both thresholds are computed from training rows only, inside `split()`, via `quantile(.75)` / `quantile(.90)` — no val or test statistics leak into the cut points.

Then comes the layer-3 guard, one dense line:

```python
fit = fit[~table.cluster.iloc[fit].isin(set(table.cluster.iloc[ev])).to_numpy()]
```

Any fit protein sharing a cluster id with an evaluation protein is *dropped from the fit set*. This matters because homologs correlate strongly in both `N` and composition: without pruning, a "length extrapolation" score could be partly interpolation across a 90%-identical sibling. The cost is measured and accepted — the length split scores 602 proteins and the sticky split 323, and the fit sets shrink accordingly. These two splits then feed the extrapolation study in [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation) and the ablation grid's `SETS = ("standard", "length", "sticky")`, which deliberately scores on `val`, `length`, `sticky` and never on `test`.

> [!TIP]
> When adding a new evaluation regime, follow the `length`/`sticky` template exactly: define fit/eval predicates on training rows *inside* `split()`, before line 58 runs, so the cluster-mate pruning applies automatically. Predicates computed outside `split()` bypass the only guard that protects within-training evaluation.

Sources: [idprg/data.py](idprg/data.py#L50-L59), [MODEL.md](MODEL.md#L161-L177), [idprg/ablations.py](idprg/ablations.py#L26-L27), [idprg/ablations.py](idprg/ablations.py#L48-L58)

## How the CLI and Pipelines Consume Splits

The CLI resolves every human-facing set name to a `(split, fold)` pair through one mapping table, `SET_SPLIT`, so there is exactly one place where naming meets semantics:

| CLI surface | resolves to | fit / evaluation |
|---|---|---|
| `evaluate --set val` | `("standard", -1)` | train / val |
| `evaluate --set cv0` … `cv2` | `("standard", k)` | folds ≠ k / fold k |
| `evaluate --set test` | `("test", -1)` | train / test |
| `evaluate --set length` / `sticky` | `("length", -1)` / `("sticky", -1)` | pruned sub-train / regime tail |
| `train --split standard --fold k` | `data.split(P, "standard", k)` | fold-aware fitting |
| `fit-closed-form --fold k` | same path | CV of the closed form |

Downstream consumers rely on this indirection rather than touching the table themselves: `cmd_evaluate` scores only the evaluation index against stored MD frames; `ablations.py` calls `data.split(P, task["split"])` for its grid; and the reproduction test `test_validation_parameters` recomputes the released models on `data.split(P, "standard")[1]` and asserts agreement with `results/network_val.csv` and `results/closed_form_val.csv` to 1e-10 — making the split definition itself part of the repo's reproducibility contract. For the full command surface see [CLI Command Reference](21-cli-command-reference); for how scores are computed on evaluation rows see [Evaluation Metrics Reference](17-evaluation-metrics-reference).

Sources: [idprg/cli.py](idprg/cli.py#L15-L16), [idprg/cli.py](idprg/cli.py#L174-L182), [idprg/ablations.py](idprg/ablations.py#L53-L54), [tests/test_reproduce.py](tests/test_reproduce.py#L47-L52)

## Guarantees, Caveats, and Where to Go Next

What the discipline *guarantees*: no cluster overlap between training and validation, training and test, fit and fold-evaluation, or fit and extrapolation-evaluation proteins; folds and thresholds are deterministic (seeds 0 and 2026 respectively, the latter recorded in prose); ancillary tables (`md_fits.csv`, per-split law columns) inherit the same boundaries.

What it does *not* guarantee, stated precisely: the 30%-identity threshold is deliberately loose, so clusters separate near-duplicates, not composition-level similarity — two sequences below 30% identity can still share nearly identical amino-acid composition, which is a different (and real) form of redundancy addressed by the shuffle controls in [Sequence Shuffle Controls](26-sequence-shuffle-controls) and by the `family` column of the experimental benchmark. Second, the top-level assignment is documented, not recomputable in-repo — treat `data/proteins.csv`'s `split` and `cluster` columns as immutable ground truth. Third, the CV folds balance cluster counts, not protein counts or length distributions; this is acceptable because stratification already happened at dataset level, but it means fold-level scores carry more variance than the pooled validation score.

A coherent reading path from here: the upstream data that these splits partition live in [MD Frame Store and Tables](15-md-frame-store-and-tables); the models trained on `fit` rows in [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law), [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training) and [21-Parameter Closed Form](13-21-parameter-closed-form); the scoring of `ev` rows in [Evaluation Metrics Reference](17-evaluation-metrics-reference); the regime-level follow-ups in [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation) and [Ablation Study Grid](19-ablation-study-grid); and the complementary half of the story — who was allowed to look at the test split, and when — in [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).
