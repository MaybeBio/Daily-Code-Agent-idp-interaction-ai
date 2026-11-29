

This page explains the statistical machinery that turns NanoPulldown's raw interface scores into *calibrated hit calls*: every screen prey is tested against a per-bait null distribution built from matched decoy proteins, yielding finite-sample-valid conformal p-values, Benjamini–Hochberg q-values, and a battery of self-diagnostics (AUC, KS, recall of known partners). The implementation lives in two modules — `nanopulldown.inputs.decoys` builds the null, `nanopulldown.report.calibration` applies it — and is exposed to users as the `nanopulldown calibrate` CLI command and the `decoy_calibration` Snakemake rules.

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L1-L9), [decoys.py](src/nanopulldown/inputs/decoys.py#L1-L16)

## Where Calibration Sits in the Pipeline

The calibration consumes only the run's `results_table.csv` — it adds no folding. Its inputs were injected one stage earlier, during `nanopulldown inputs expand`: the matched decoys (input-source tag `decoy`) and the known direct partners (tag `known`) are paired with every bait exactly like ordinary preys, so they flow through the same folding engine and are scored by the same metrics. At report time, the calibration partitions the table by tag, computes per-bait statistics against the decoy null, and checks the calls against the positives.

```mermaid
flowchart LR
    subgraph S1a["Stage 1a — controls (inputs expand)"]
        D["inputs/decoys.py<br/>matched decoy draw"] -- "tag: decoy" --> T
        P["inputs/controls.py<br/>known partners (min_tier)"] -- "tag: known<br/>+ known_direct_of" --> T
    end
    T["configs/ pairs table"] --> F["Stage 2 — folding<br/>same baits, same metrics"]
    F --> RT["results_table.csv"]
    RT --> C["report/calibration.py<br/>nanopulldown calibrate"]
    C --> O["calibration.csv · summary.csv<br/>positives.csv · recall.csv<br/>protein_auc.csv · length_bins.csv<br/>index.html (ECDFs)"]
```

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L3-L16), [controls.py](src/nanopulldown/inputs/controls.py#L23-L28), [decoys.py](src/nanopulldown/inputs/decoys.py#L11-L16)

## The Statistical Core: Conformal p-Values + BH Hit Calling

For each bait × metric, a prey's score `s` receives the conformal p-value

```
p = (1 + #{decoy scores ≥ s}) / (n + 1)
```

computed in `conformal_p()` by a `searchsorted` against the sorted decoy scores. This is valid in finite samples under one condition only: decoys and non-interacting preys are **exchangeable** (Bates et al. 2023, *"Testing for outliers with conformal p-values"*) — which is precisely what the decoy matching procedure exists to guarantee. Because the smallest achievable p is `1/(n+1)`, BH can only promote the k-th hit among `m` preys when the bait has `n >~ m / (k·α)` decoys; a thin null silently limits your discovery count.

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L17-L24), [calibration.py](src/nanopulldown/report/calibration.py#L101-L104)

The per-bait p-values then enter `bh()`, a standard Benjamini–Hochberg step-up procedure (sorted p × m/rank, cumulative minimum, capped at 1), and a pair is a **hit** when `q ≤ α` (`--alpha`, default 0.05). Two hygiene rules protect the multiple-testing family: each pair contributes one value (the **median over samples and bait–prey chain pairs**), and preys with an identical sequence against the same bait — isoforms sharing a fragment — are collapsed to one row, so duplicates count neither twice in BH nor twice in the decoy null.

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L24-L25), [calibration.py](src/nanopulldown/report/calibration.py#L90-L98), [calibration.py](src/nanopulldown/report/calibration.py#L53-L56), [calibration.py](src/nanopulldown/report/calibration.py#L199-L211)

Every metric is oriented "higher is better" before p-values are computed. The default metric set is:

| Metric | Role |
|---|---|
| `pinc`, `ipsae`, `pair_iptm`, `ilis`, `pdockq` | interface / complex confidence scores |
| `z_af_pydock_run` | pyDock bait–prey energy z-score (combined with 0.8 ipTM + 0.2 pTM) |
| *(excluded)* `z_af_pydock_pair` | left out — not comparable between pairs |

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L85-L87), [Snakefile](Snakefile#L78-L81)

## Building the Null: Matched Decoy Preys

The null must look like the screen to the scoring metrics, or the p-values are meaningless. `nanopulldown.inputs.decoys` builds a **DUD-E-style** decoy set: *real, folded Arabidopsis proteins that cannot meet a nuclear bait in the cell*, cut and matched so they resemble the run's preys. The draw proceeds in four steps, all configurable under `controls.decoys`:

| Step | Mechanism | Defaults |
|---|---|---|
| 1. Pool | UniProt query: reviewed entries localized to compartments a nuclear bait never reaches (plastid stroma, thylakoid lumen, mitochondrial matrix, apoplast, vacuolar lumen, ER lumen, peroxisomal matrix, extracellular region), excluding nucleus/cytosol GO terms | `n: 500`, `organism: 3702`, `seed: 0` |
| 2. Exclusions | the run's baits, preys, controls, `exclude:` entries, and *every* known PPI partner of the baits (matched down to gene locus, so another UniProt entry of a screen protein is dropped too) | `exclude_interactors: true` |
| 3. Fragments | in fragment mode, pool proteins are cut by the run's own `fragments:` rules; fragments too long to fold next to the longest bait chain (`max_tokens`) are dropped, as are duplicate sequences and >`max_per_protein` fragments per protein | `max_per_protein: 2` |
| 4. Matching | stratified on the screen's prey fragments: `length_bins` length-quantile bins × Cys+His-rich class (fraction ≥ `cys_his_cutoff` — zinc-binding RING/U-box/finger blocks score differently from globular domains); each stratum gets its prey-share of `n` via largest-remainder allocation, short strata fill from the nearest length bins of the same class | `length_bins: 8`, `cys_his_cutoff: 0.08` |

Sources: [decoys.py](src/nanopulldown/inputs/decoys.py#L1-L48), [decoys.py](src/nanopulldown/inputs/decoys.py#L87-L114), [decoys.py](src/nanopulldown/inputs/decoys.py#L207-L300)

Decoys are drawn once and **reused**: the settings sidecar (`decoys_<run>.json`) is the reuse key, and the prey-reference digest is deliberately excluded from it, so *growing a screen keeps its decoys — and their folds stay valid* (a warning notes the prey drift; `--rebuild-decoys` forces a new draw). Each decoy is written as an explicit region spec in `configs/decoys_<run>.txt` plus a provenance parquet (fragment, domains, length, Cys+His fraction, stratum, UniProt name and subcellular location), and the draw prints a match report — per-stratum prey/decoy fractions, length KS distance, Cys+His percentages — as direct evidence that the exchangeability premise holds.

> [!TIP]
> The conformal validity argument is only as good as the matching: a Cys+His-rich RING fragment scored against a null of globular stroma proteins violates exchangeability, which is why the stratification splits on exactly this compositional axis.

Sources: [decoys.py](src/nanopulldown/inputs/decoys.py#L48-L60), [decoys.py](src/nanopulldown/inputs/decoys.py#L359-L399), [decoys.py](src/nanopulldown/inputs/decoys.py#L138-L146), [decoys.py](src/nanopulldown/inputs/decoys.py#L287-L300), [decoys.py](src/nanopulldown/inputs/decoys.py#L344-L356)

## Validating the Call: Positives, Protein-Level AUC, and the Length Check

Decoys give the null; **positive controls** measure what a good metric should recover. Positives are the baits' known direct partners from the PPI databases (UniProt, IntAct, MINT, BioGRID, STRING, Complex Portal) whose evidence tier reaches `min_tier` (default `high`, tiers ordered curated > high > medium > low), plus hand-curated entries — detailed in [Positive Controls Evidence Tiers](13-positive-controls-evidence-tiers). Calibration enforces two subtleties: positives are *per bait* (a partner counts only for the baits listed in its `known_direct_of` column; control-only partners of other baits are dropped from the family), and each positive carries the fraction of bait/partner actually folded — below 0.9 it is flagged `partial`, since the known interface may lie in a region that was never folded and a miss there says little about the metric.

Sources: [controls.py](src/nanopulldown/inputs/controls.py#L9-L24), [calibration.py](src/nanopulldown/report/calibration.py#L182-L198), [calibration.py](src/nanopulldown/report/calibration.py#L343-L388), [calibration.py](src/nanopulldown/report/calibration.py#L40-L45)

From these three populations (decoys, screen preys, positives), calibration emits a diagnostic battery per bait × metric:

| Diagnostic | Definition | How to read it |
|---|---|---|
| `auc_prey_vs_decoy` | P(prey score > decoy score), Mann-Whitney | ≈0.5: most preys behave like decoys — the median/MAD and adjusted-boxplot fences on the screen alone are justified; well above 0.5 with few hits: the screen is shifted as a whole (a matching or bait problem) |
| `auc_positive_vs_decoy` | same, positives vs decoys | separation quality of the metric; pair-level AUC **understates** in fragment mode — read recall instead |
| `ks` | KS distance, prey vs decoy score distributions | magnitude of the shift behind the AUC |
| `decoy_len_rho` / `prey_len_rho` | Spearman score ~ prey length for decoys / preys | near 0 = the decoys' residual length mismatch is harmless |
| recall (per bait protein × metric) | known partner recovered when *any* of its fragment pairs is a hit | the number to read in fragment mode — a partner binding through one domain is not diluted by its other fragments |

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L25-L38), [calibration.py](src/nanopulldown/report/calibration.py#L107-L116), [calibration.py](src/nanopulldown/report/calibration.py#L230-L239), [calibration.py](src/nanopulldown/report/calibration.py#L46-L51)

Because fragment pairs of one protein are correlated draws, calibration also produces **protein-level AUCs** (`protein_auc()`), one value per bait protein × prey protein over all its fragment pairs, in two flavors:

| Variant | Aggregation | Bias |
|---|---|---|
| `*_best` | best score over the protein's fragment pairs | biased **up** for proteins with more fragment pairs (more draws) |
| `*_fair` | min conformal p over the pairs, Šidák-adjusted: `1 − (1 − p_min)^k`, with decoy p-values computed **leave-one-out** against each decoy's own bait fragment's other decoys | exact for independent fragments, slightly conservative under correlation |

The truth lies between `_best` and `_fair`; in fragment mode these are the AUCs to read. Complementing this, `length_bins()` re-cuts the AUC prey-vs-decoy comparison by prey-length quantile bin (the same 8 strata as the decoy draw): if a bin's AUC drifts from the bait's while `decoy_len_rho` is far from 0, that bin's p-values lean on decoys of other lengths — the known failure mode of a pool short of long proteins (e.g. stroma/lumen/matrix compartments hold few proteins >1,300 aa). P-values themselves always stay pooled per bait.

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L270-L320), [calibration.py](src/nanopulldown/report/calibration.py#L125-L152), [calibration.py](src/nanopulldown/report/calibration.py#L294-L298)

## Outputs and How to Read Them

`nanopulldown calibrate` writes seven artifacts per run (or per bait in the report rules):

| File | Granularity | Contents |
|---|---|---|
| `calibration.csv` | one row per bait × prey | score, conformal p, BH q, hit — per metric |
| `summary.csv` | bait × metric | n decoys / preys / positives, `min_p = 1/(n+1)`, all AUCs, KS, length ρ's, medians, hit count |
| `positives.csv` | bait protein × known partner | n pairs, best q and recovered per metric, bait/prey coverage, `partial` flag |
| `recall.csv` | bait protein × metric | n positives, recovered, recall |
| `protein_auc.csv` | bait protein × metric | `_best` / `_fair` AUCs, fragment pairs per positive/decoy |
| `length_bins.csv` | bait × metric × length bin | counts, medians, per-bin AUC, hits |
| `index.html` | — | decoy/prey/known-partner ECDF grids per bait × metric (protein-level in fragment mode), recall, positives, protein-AUC, summary, length-bin and hits tables |

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L58-L64), [calibration.py](src/nanopulldown/report/calibration.py#L256-L266), [calibration.py](src/nanopulldown/report/calibration.py#L470-L521)

## Running Calibration

Calibration runs automatically as part of the Snakemake workflow and on demand from the CLI. The `decoy_calibration_bait` rule (group `bait_report`) calibrates each bait protein's slice of the results table into the per-bait report category *"Controls: decoy calibration and known partners"*; an older run-wide rule invoking the same command on the full table remains buildable on demand but is no longer included in the report bundle. A run whose decoys were folded as a separate run passes both results tables to `--table`, which concatenates them before the decoy/prey split.

```mermaid
flowchart TD
    A["snakemake --use-conda"] --> B["rule decoy_calibration_bait<br/>input: by_bait/<bait>/results_table.csv"]
    B --> C["nanopulldown calibrate<br/>--decoy-tag decoy --positive-tag known<br/>--length-bins 8"]
    C --> D["by_bait/<bait>/decoy_calibration/<br/>calibration.csv ... index.html"]
```

| Invocation | Purpose |
|---|---|
| `nanopulldown calibrate --table reports_<run>/folding/results_table.csv --outdir reports_<run>/folding/decoy_calibration` | manual calibration of a finished run |
| `... --table <screen>/results_table.csv <decoys_run>/folding/results_table.csv` | decoys folded as a separate run |
| `--alpha`, `--metrics`, `--decoy-tag`, `--positive-tag`, `--length-bins` | overrides of the defaults (`0.05`, `METRICS`, `decoy`, `known`, `8`) |

If no bait has decoys in the table, the command exits non-zero with the remedy printed: add `build_decoys`' list to the run and fold it. Note that the same decoy infrastructure feeds a second, finer-grained consumer — the min-iPAE SLiM detector computes a per-bait conformal p per chain from decoy pairs, described in [min-iPAE SLiM Detection](16-min-ipae-slim-detection).

Sources: [calibration.py](src/nanopulldown/report/calibration.py#L66-L73), [calibration.py](src/nanopulldown/report/calibration.py#L163-L173), [calibration.py](src/nanopulldown/report/calibration.py#L241-L244), [Snakefile](Snakefile#L1781-L1803), [Snakefile](Snakefile#L1620-L1653), [config.yaml](config.yaml#L1907-L1913)

> [!TIP]
> Decoy draws are content-addressed by their settings, not by the screen: add preys freely and the stored decoys (and their GPU-time-expensive folds) carry over. Only a change under `controls.decoys` or the fragment rules triggers a re-draw — plan those edits before long folding runs.

## Reading Progression

Calibration is the statistical endpoint of three upstream pages: the decoy construction itself is fully specified in [Matched Decoy Set Design](14-matched-decoy-set-design), the positive-control evidence tiers in [Positive Controls Evidence Tiers](13-positive-controls-evidence-tiers), and the pair/fragment schema they both consume in [Pair Specification Schema](11-pair-specification-schema) and [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting). The decoy pool's token-budget interplay with the fold engine is covered in [GPU Resource Guarding](24-gpu-resource-guarding), and the calibrated tables surface to end users through the [Datavzrd Report Bundle](19-datavzrd-report-bundle). For the other consumer of decoy-derived p-values, continue to [min-iPAE SLiM Detection](16-min-ipae-slim-detection).
