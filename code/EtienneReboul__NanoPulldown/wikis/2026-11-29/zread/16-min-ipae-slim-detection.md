

This page documents the fold-derived short linear motif (SLiM) detector implemented in `nanopulldown.structure.minipae`, exposed as the `nanopulldown minipae` CLI command and orchestrated by the Snakefile rule `slim_minipae`. It is the stage the module docstring calls **Stage 2d — the third SLiM evidence line**: after folding has produced per-sample PAE matrices, this stage locates, per residue, where the structure model confidently places one side of a pair onto the other, without refolding anything. It consumes `results/<pair>/raw/fold.parquet` from either folding engine and emits three parquet tables plus three ranked report CSVs.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L1-L57), [Snakefile](Snakefile#L36-L41)

## Where This Stage Sits: The Third Evidence Line

The pipeline accumulates SLiM evidence from three deliberately independent signals, and min-iPAE is the only one that derives from the structure prediction itself. The docstring draws the contrast explicitly: ELM is a regex, blind to the partner; SPARROW scores IDR×IDR physicochemistry without motif localization; min-iPAE is specific to the partner and to the motif class, because it measures whether *this* model places *these* residues of one chain onto *that* other chain. The price of that specificity is inherited false positives from the fold — which is exactly what the decoy p-value (below) exists to control.

```mermaid
flowchart TB
    FOLD["fold.parquet<br/>PAE matrices + ipTM/pTM<br/>one row per sample"]
    DEC["decoy pairs<br/>same bait, matched preys"]
    ELM["ELM regex hits<br/>+ partner Pfam domains"]
    DIS["AIUPred disorder / MoRF tracks"]

    subgraph stage["nanopulldown minipae (Stage 2d)"]
        PROF["per-residue profiles<br/>median + sample support"]
        SEG["confident segments<br/>+ slim_like gate"]
        CHAIN["per-chain summary<br/>mini_pae + greedy span"]
        CAL["conformal decoy p"]
        ELMV["ELM × domain support"]
    end

    OUT["minipae_profiles / segments / chains .parquet<br/>minipae_segments / chains / elm_support .csv"]

    FOLD --> PROF
    PROF --> SEG
    PROF --> CHAIN
    DIS --> SEG
    ELM --> SEG
    ELM --> ELMV
    FOLD --> ELMV
    CHAIN --> CAL
    DEC --> CAL
    SEG --> OUT
    CHAIN --> OUT
    ELMV --> OUT
```

| Evidence line | Input signal | Partner awareness | Motif localization | Blind spot | Stage |
|---|---|---|---|---|---|
| ELM regex | sequence pattern in disordered regions | binding-domain matched only post hoc | exact motif classes | regex FPs; partner-blind | annotation |
| SPARROW IDR complementarity | IDR×IDR physicochemistry vs shuffle null | pair-level | none (IDR granularity) | no motif localization | annotation |
| **min-iPAE** (this page) | inter-chain PAE from the fold itself | fully (per-residue argmin placement) | per-residue | inherits the fold's own FPs | post-folding |

The published anchor for the method is Omidi et al. 2024 (PNAS 121:e2406407121), which pinpoints the binding IDR of a full-length protein on its receptor with AUROC 0.91 on AF-Multimer's Rg set, plus the AF2_MiniPAE reference implementation; both citations are embedded in the output table metadata.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L13-L18), [minipae.py](src/nanopulldown/structure/minipae.py#L71-L73)

For the companion evidence lines, see [SPARROW IDR Complementarity](17-sparrow-idr-complementarity) and [ELM Motif Partner Matching](18-elm-motif-partner-matching); for how decoy sets are constructed, see [Matched Decoy Set Design](14-matched-decoy-set-design).

## The min-iPAE Quantity and Its Orientation Semantics

For a residue `j` on the motif side and the partner side's residues `i`, the definition is `min-iPAE(j) = min_i PAE(i, j)` — the error at `j` when aligned on the best partner residue. The implementation is a five-line numpy kernel, but its correctness hinges on one convention: **PAE rows are the aligned residue (the partner), columns are the queried residue (the motif side)**. The function slices the submatrix `pae[partner_idx, motif_idx]`, reduces over axis 0 (partner rows), and returns both the minimum and the `argmin` — the partner token each motif residue is placed on.

> [!TIP]
> Getting the row/column orientation backwards silently inverts the placement map: you would report where the *partner* docks on the *motif* instead of the reverse. `test_min_ipae_uses_partner_rows` pins this by planting a transposed low-PAE entry and asserting it does not leak into the result.

The stage asserts numeric parity with AF2_MiniPAE v7's own computation — for a receptor-first/SLiM-second ordering, `min_ipae` reproduces `pae[:idp_len, idp_len:].min(axis=0)` exactly on random matrices. The `argmin` output is subsequently converted from token indices to *chain numbering* (rank of the token within its own chain), so partner coordinates stay comparable with UniProt/Pfam annotations.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L91-L96), [minipae.py](src/nanopulldown/structure/minipae.py#L275-L278), [test_minipae.py](tests/test_minipae.py#L20-L33)

## From Samples to Profiles: Median, Support, Best Sample

`pair_profiles` is the per-pair workhorse. It assigns each chain a role (`bait` or `prey`) from the pair spec's `bait_chains`/`prey_chains`, validates every sample's PAE matrix against the spec's sequences (chains whose token count differs from the spec sequence are skipped wholesale), and then computes, per chain and per sample, the min-iPAE vector onto *all* chains of the opposite role. Two aggregates are kept: the raw `(S, L)` matrix of per-sample values, and the **best sample**, selected by the AF-Multimer ranking confidence `0.8·ipTM + 0.2·pTM` — the same criterion behind ColabFold's `rank_001`. Only in that best sample are the argmin placements (`partner_chain`, `partner_res`) materialized, which keeps the downstream placement annotation deterministic.

The main loop then collapses the per-sample matrix into two per-residue statistics: the **median** profile across samples (`med`) and the **support** — the fraction of samples whose min-iPAE falls below `pae_threshold` (`sup`). Both, plus the best-sample value, the argmin partner coordinates, and the residue's AIUPred disorder score, are written row-per-residue into `minipae_profiles.parquet`.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L242-L246), [minipae.py](src/nanopulldown/structure/minipae.py#L249-L282), [minipae.py](src/nanopulldown/structure/minipae.py#L407-L415), [test_minipae.py](tests/test_minipae.py#L73-L92)

## Segment Calling: Threshold, Support, and Gap Merging

`call_segments` converts a residue profile into candidate SLiM intervals with four stacked conditions. A residue qualifies only if `median < pae_threshold` **and** `support >= min_sample_fraction` — the comparison is strict, so a profile sitting exactly at 4.0 Å never passes (pinned by `test_call_segments_strict_threshold`). Qualifying runs are then merged when separated by at most `max_gap` non-qualifying residues, and final segments shorter than `min_len` are dropped. Output coordinates are 1-based inclusive, in chain numbering, with a parallel `full_start`/`full_end` pair in full-length numbering.

| Rule | Default | Test expectation |
|---|---|---|
| threshold + support conjunction | 4.0 Å, 0.5 | strict `<`; unsupported residues split a run |
| gap merging | `max_gap = 2` | gap of 1 merges two runs into one segment |
| minimum length | `min_len = 3` | a lone qualifying residue is discarded |
| coordinates | 1-based inclusive | `(2, 6)`, `(10, 13)` in the toy profile |

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L99-L118), [test_minipae.py](tests/test_minipae.py#L36-L47)

## The slim_like Gate: SLiM Versus Domain-Domain Interface

A confident stretch is not automatically a motif — a long, confidently placed, **ordered** region is the signature of a domain-domain interface. The stage therefore annotates every segment with the AIUPred disorder fraction (fraction of residues at or above `annotate.consensus.disorder_cutoff`) and flags `slim_like` only when `length <= max_slim_len` (default 30) **and** `disorder_fraction >= min_disorder_fraction` (default 0.5). Two supporting annotations travel with each segment: `morf_overlap` (residues inside AIUPred MoRF segments) and, critically for fragment runs, correct coordinate projection — disorder is predicted once on the **full-length** sequence and projected onto fragment chains through `full_positions`, which falls back to identity numbering on any length mismatch.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L29-L31), [minipae.py](src/nanopulldown/structure/minipae.py#L398-L406), [minipae.py](src/nanopulldown/structure/minipae.py#L441-L442), [test_minipae.py](tests/test_minipae.py#L62-L65)

The fragment projection logic assumes the domain-cutting conventions described in [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting).

## Per-Chain Summary and AF2_MiniPAE Compatibility

Beyond segments, each (pair, motif chain) gets one summary row: `mini_pae` (the minimum of the median profile), `n_samples`, segment counts, and the **AF2_MiniPAE-native** numbers computed on the best sample — `mini_pae_best`, plus the `span_*` columns produced by `greedy_span`. The span replicates AF2_MiniPAE's motif presentation: residues below the threshold are upper-cased in the sequence, and the reported span runs from the first to the last upper-case residue (non-confident residues in between are included in the sequence but visibly lower-cased); fewer than two confident residues yields `None`. This dual bookkeeping means the report shows both the sample-robust view (median) and the canonical single-model view the original tool would print.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L121-L128), [minipae.py](src/nanopulldown/structure/minipae.py#L450-L457), [test_minipae.py](tests/test_minipae.py#L50-L52)

## Decoy Calibration: The Conformal p-Value

Confidence in absolute Ångströms is not calibrated confidence in a screening context, so each chain row also carries a **conformal p-value** against a paired null. The null is constructed per `(bait, motif side)` group: pair ids are split on `__` to recover the bait, and the `mini_pae` values of that bait's decoy pairs on the same motif side form the null sample. The score is lower-is-better: `p = (1 + #{decoys with mini_pae ≤ x}) / (n + 1)`, computed by `conformal_p` with NaN filtering. Decoy rows themselves are scored **leave-one-out** (excluded from their own null), so `decoy_p` and `n_decoys` remain defined for every row. A small `decoy_p` says: a randomly folded prey of this bait rarely achieves a pose this confident.

> [!TIP]
> The null is grouped by bait *and* motif role, not globally — a decoy that folds well against the bait's ordered domain side will not contaminate the null of IDR-side placements. When interpreting ESMFold2 outputs specifically, the docstring advises trusting the decoy p-values over the raw 4 Å threshold, since that cutoff was calibrated on AlphaFold-Multimer.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L131-L134), [minipae.py](src/nanopulldown/structure/minipae.py#L474-L485), [test_minipae.py](tests/test_minipae.py#L55-L59), [minipae.py](src/nanopulldown/structure/minipae.py#L41-L44)

The statistical framework is elaborated in [Conformal Decoy Calibration](15-conformal-decoy-calibration).

## ELM Cross-Validation: Does the Fold Dock the Regex Hit?

When the ELM annotation parquets are supplied (`--elm-motifs`, `--elm-matches`), every ELM motif × partner-domain match gets a targeted arithmetic check via `domain_min_ipae`: the PAE **rows are restricted to the partner's domain span** (columns stay on the motif), producing `minipae_to_domain` (median over samples), the whole-partner control `minipae_to_partner`, a `domain_support` fraction, and the boolean `supported = minipae_to_domain < threshold`. A `True` here is the strongest convergence in the pipeline: the regex hit, its ELM binding domain, and the structure model all agree. The test suite pins the row-restriction semantics — a motif residue 4 away from the low-PAE placement counts as 20 Å when rows are restricted to domain 1–2, but 2 Å when unrestricted.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L285-L300), [minipae.py](src/nanopulldown/structure/minipae.py#L459-L471), [test_minipae.py](tests/test_minipae.py#L95-L102)

## Outputs and Report Surface

The stage writes three parquet tables whose column dictionaries (`PROFILE_COLUMNS`, `SEGMENT_COLUMNS`, `CHAIN_COLUMNS`, `ELM_EXTRA_COLUMNS`) double as embedded data dictionaries in the parquet metadata, alongside the Omidi/AF2_MiniPAE references and the exact parameter string used for the run. Segments are ranked within each pair (`slim_like` first, then lower `min_pae`, then higher `support`), while the report CSVs rank run-wide with display names injected.

| Artifact | Grain | Key content |
|---|---|---|
| `minipae_profiles.parquet` | pair × chain × residue | median + best min-iPAE, support, argmin partner, disorder |
| `minipae_segments.parquet` | confident segment | chain + full-length coords, stats, `slim_like`, partner span/domains, ELM hits |
| `minipae_chains.parquet` | pair × chain | `mini_pae`, AF2_MiniPAE numbers, `decoy_p` |
| `minipae_segments.csv` | run-wide ranked | display names, SLiM-like first |
| `minipae_chains.csv` | run-wide | sorted by `decoy_p`, then `mini_pae` |
| `minipae_elm_support.csv` | ELM × domain match | domain-restricted vs whole-partner min-iPAE, `supported` |

The Datavzrd bundle renders these as three views (`minipae_segments` is the default), with UniProt/ELM hyperlinks, two-decimal precision on PAE columns, and in-view descriptions restating the semantics. When ELM annotation is disabled, an empty but schema-complete `minipae_elm_support.csv` is still emitted so the report configuration stays valid.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L487-L508), [minipae.py](src/nanopulldown/structure/minipae.py#L517-L539), [minipae.datavzrd.yaml](report/datavzrd/minipae.datavzrd.yaml#L1-L32)

Rendering details belong to [Datavzrd Report Bundle](19-datavzrd-report-bundle); how segments are drawn against actual physical contacts belongs to [PLIP Contact Analysis](10-plip-contact-analysis) and the "PLIP contacts on min-iPAE segments" figures noted in the Snakefile.

## Configuration and CLI

All six thresholds live in the `DEFAULTS` dict and are overridable per run via the `minipae:` block of the config (merged by `mcfg()`); disorder-related cutoffs are read from the shared `annotate:` block.

| Key / Flag | Default | Meaning |
|---|---|---|
| `pae_threshold` | 4.0 Å | median min-iPAE must fall below this (AF2_MiniPAE's cutoff) |
| `min_sample_fraction` | 0.5 | samples below threshold required per residue |
| `max_gap` | 2 | above-threshold residues bridged inside a segment |
| `min_len` | 3 | shortest emitted segment |
| `max_slim_len` | 30 | length ceiling for `slim_like` |
| `min_disorder_fraction` | 0.5 | AIUPred disorder fraction needed for `slim_like` |
| `--decoy-pairs` | — | pair ids feeding the conformal null |
| `--elm-motifs` / `--elm-matches` | — | annotation parquets enabling ELM support |
| `--threads` | 4 | fold.parquet reads in flight |

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L75-L86), [minipae.py](src/nanopulldown/structure/minipae.py#L338-L353), [minipae.datavzrd.yaml](report/datavzrd/minipae.datavzrd.yaml#L92-L99)

Full key listings across the pipeline are consolidated in [Configuration Reference](22-configuration-reference).

## Performance Engineering

Two mechanisms keep this stage fast on large screens. First, `read_fold_pae` reads the parquet **columnar** — PAE float16 lists are flattened to numpy in a single Arrow call instead of round-tripping through Python lists, roughly a 10× win on 1000-token pairs. Second, a generator-based `prefetch` keeps at most `2 × threads` decodes in flight on a thread pool, overlapping the ~1 s/pair PAE decode with computation while bounding resident memory to a few pairs' matrices at a time. Pfam lookups are deliberately fault-tolerant: a cache miss offline degrades to an empty domain list rather than failing the stage.

Sources: [minipae.py](src/nanopulldown/structure/minipae.py#L221-L239), [minipae.py](src/nanopulldown/structure/minipae.py#L303-L321), [minipae.py](src/nanopulldown/structure/minipae.py#L385-L392)

## Interpretation Caveats

The report caption states the epistemic status plainly: this is **model confidence, not experimental evidence**, and it carries the fold's own false positives. Three guards exist — the decoy p-value (statistical calibration), the `slim_like` gate (biophysical plausibility), and the ELM × domain cross-check (sequence-structure convergence) — and the PLIP contact figures provide the structural-contact corroboration per pair. The 4 Å threshold inherits AF2_MiniPAE's AlphaFold-Multimer calibration; on ESMFold2 runs, calibrate against the decoy p distribution before treating raw Ångström values as comparable.

Sources: [minipae.rst](report/captions/minipae.rst#L1-L11), [minipae.py](src/nanopulldown/structure/minipae.py#L16-L18), [minipae.py](src/nanopulldown/structure/minipae.py#L41-L44)

## Verification Strategy: The Test Suite

`tests/test_minipae.py` is a pure-numpy suite (`PYTHONPATH=src python -m pytest tests/test_minipae.py`) that pins every arithmetic primitive against hand-built toy PAE matrices and, in one case, against the reference implementation's exact slicing semantics.

| Test | What it pins down |
|---|---|
| `test_min_ipae_uses_partner_rows` | row/column orientation; transposed entries excluded |
| `test_min_ipae_matches_af2_minipae_v7` | exact parity with AF2_MiniPAE v7 |
| `test_call_segments_threshold_support_gap_len` | strict threshold, support gate, gap merge, `min_len` |
| `test_call_segments_strict_threshold` | boundary value at exactly 4.0 Å never passes |
| `test_greedy_span_like_af2_minipae` | span casing and first/last-confident semantics |
| `test_conformal_p_lower_is_better` | NaN filtering, empty null, rank-based p |
| `test_pair_profiles_*` | role split, best-sample selection, chain numbering, length-mismatch skip |
| `test_domain_min_ipae_restricts_rows` | domain-span row restriction |

Sources: [test_minipae.py](tests/test_minipae.py#L1-L17), [test_minipae.py](tests/test_minipae.py#L20-L59)

## Navigating Further

Natural reading continuations from here: [SPARROW IDR Complementarity](17-sparrow-idr-complementarity) for the IDR-level physicochemical evidence this stage complements, [ELM Motif Partner Matching](18-elm-motif-partner-matching) for how the `elm_partner_matches.parquet` consumed here is produced, [Conformal Decoy Calibration](15-conformal-decoy-calibration) for the statistical framework behind `decoy_p`, and [Datavzrd Report Bundle](19-datavzrd-report-bundle) for how the three tables reach the analyst.
