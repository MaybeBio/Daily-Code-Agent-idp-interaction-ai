

This page explains how NanoPulldown turns "are the disordered regions of bait and prey physicochemically complementary?" into a calibrated, ranked signal — the pipeline's **Stage 1f**. It covers the two-rule design (web reference fetch vs. offline scoring), the numpy-only score arithmetic, the dual null models, SPARROW/ALBATROSS features, phosphorylation overlay, the built-in positive controls, and the reporting surfaces. The scope is deliberately the IDR-IDR channel only; motif×domain matching is [ELM Motif Partner Matching](18-elm-motif-partner-matching) and the structure-level contact check is [PLIP Contact Analysis](10-plip-contact-analysis).

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L1-L12)

## Why IDR-IDR Complementarity Is a Separate Channel

Some associations leave **no ELM regex and no domain to dock**: motif-independent IDR-IDR binding — fuzzy complexes, electrostatic coupling, co-condensation (the docstring's exemplar is histone H1 (+) × prothymosin α (−), Borgia et al. 2018) — cannot be caught by the ELM or MoRF channels. Stage 1f instead ranks pairs by *opposite charge blocks, aromatic/cation-π stickers and hydrophobic patches*, evaluated against two null models. Two framing statements recur throughout the code and reports: it **complements** `annotate.elm` (motif × domain) and the AIUPred MoRFs, and it is a **heuristic ranking of candidates, not a binding energy**.

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L4-L12), [idr_pairs.rst](report/captions/idr_pairs.rst#L1-L10)

## Architectural Layout: A Web/Offline Rule Split

The stage is split into two Snakemake rules with a deliberate network boundary. `fetch_idr_reference` runs on a **web-connected login node** and produces two FASTA artifacts: a background proteome sample (a UniProt query snapshot of `background.taxon` — default taxon 3702 — reviewed entries, seed-pinned sample of `background.n` sequences between 30 and `max_len` aa, fetched as *one* stream to avoid UniProt 429 throttling) and the control proteins' sequences. `idr_compatibility` then runs **fully offline** in `envs/sparrow.yaml`, consuming the pair specs, the shared AIUPred annotation cache, and both FASTAs to produce all outputs. This mirrors the pipeline-wide split described in [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing).

```mermaid
flowchart TD
    subgraph WEB["rule fetch_idr_reference — web, login node"]
        UQ["UniProt query: taxon 3702, reviewed,<br/>30 ≤ len ≤ max_len, standard residues"] --> BG["background FASTA<br/>(n=500, seed-pinned sample)"]
        UC["control accessions<br/>(H1.0 / H1.4 / ProTα / parathymosin)"] --> CF["controls FASTA"]
    end
    subgraph OFF["rule idr_compatibility — offline, envs/sparrow.yaml"]
        PS["configs/pairs.parquet<br/>(chain + fragment specs)"] --> S["Stage 1f scorer"]
        BG --> S
        CF --> S
        AIU["AIUPred disorder + binding tracks<br/>(annotation cache, back-filled here)"] --> S
        S --> F["idr_features.parquet"]
        S --> P["idr_pair_scores.parquet"]
        S --> C["ranked CSVs + figures"]
    end
```

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L14-L17), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L96-L125), [Snakefile](Snakefile#L30-L35)

## Module Interaction: Pure Arithmetic vs. Orchestration

The implementation is a textbook two-layer split. `nanopulldown.annotate.idr_scores` is **numpy only (no SPARROW import)** — IDR calling from a disorder track, per-residue property vectors, windowed profiles, the pairwise scores, and both null models. `nanopulldown.annotate.idr_pairs` adds everything that needs the SPARROW environment: the `Protein` abstraction, SPARROW/ALBATROSS feature extraction, the `Scorer` orchestration class, controls, and pipeline plumbing. This separation is what makes the arithmetic unit-testable without the heavyweight env.

```mermaid
flowchart LR
    subgraph PKG["nanopulldown.annotate"]
        DS["idr_scores<br/>(numpy-only arithmetic)"]
        IP["idr_pairs<br/>(Scorer, Protein, plumbing)"]
    end
    SP["sparrow.Protein +<br/>batch_predict (ALBATROSS)"]
    MP["sparrow predictor.disorder<br/>(metapredict v3 cross-check)"]
    AIU["AIUPred tracks<br/>(disorder / binding)"]
    AIU --> PR["Protein"]
    PR --> CJ["chain_idrs projection"] --> IP
    SP --> IP
    MP --> IP
    IP -->|"summary · shuffle_summary ·<br/>pair_scores · null models"| DS
    DS --> IP
```

Sources: [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L1-L8), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L59-L63)

## From Disorder Track to Chain-Level IDRs

IDR calling is thresholding plus merge rules: runs of AIUPred disorder `>= cutoff` are merged across ordered gaps of `<= max_gap` residues and kept when `>= min_len` (default 30 aa), 1-based inclusive. Crucially, IDRs are called **on the full-length protein** and then *projected* onto each fragment chain (`chain_idrs`): only pieces `>= min_len` survive, each retaining both chain numbering (`start`/`end`) and full-length numbering (`full_start`/`full_end`), plus projected MoRF segments and phosphosite indices. The disorder channel itself (AIUPred, the `morfchibi` binding track) is owned by [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing) and [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting); Stage 1f only back-fills sequences the batch did not cover (background, controls).

A second predictor guards the first: SPARROW's metapredict v3 is run on the same full-length proteins, and each IDR gets a `metapredict_agreement` column — the fraction of its residues metapredict also calls disordered (≥ 0.5). Run IDRs falling below 0.5 trigger an explicit warning about AIUPred/metapredict disagreement, surfacing rather than hiding predictor disagreement.

> [!TIP]
> The same-sequence edge case is handled explicitly: when an IDR is paired with itself (e.g., homotypic pairs where bait and prey chains collapse to one sequence), the shuffle null's arrays are `np.roll`-ed by one — decorrelating the two sides' shuffles so the null does not accidentally reuse identical permutations for both partners (idr_pairs.py L389-L390).

Sources: [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L56-L74), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L141-L191), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L541-L545), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L590-L593), [test_idr_scores.py](tests/test_idr_scores.py#L138-L155)

## The Complementarity Arithmetic

Every pairwise score is a function of a few per-IDR summary statistics — global fractions plus the extremes of windowed profiles — so one formula set (`pair_scores`) serves the observed pair, the shuffle null, and the background null by **broadcasting** scalars or arrays. Charges follow SPARROW's convention: K/R +1, D/E −1, H 0, and (when enabled) a phosphosite −2. Hydropathy is Kyte-Doolittle shifted as SPARROW does (`KD + 4.5`) and rescaled to [0, 1]. Windows are the `L − w + 1` *full* windows (cumsum means, no end padding), explicitly matching SPARROW's `linear_sequence_profile(..., end_mode="")` — an agreement the test suite locks in numerically.

| Score | Formula | Meaning |
|---|---|---|
| `s_charge` | `−NCPR_a · NCPR_b` | > 0 when net charges are opposite |
| `local_charge` | `max_ij −NCPR_win_a[i] · NCPR_win_b[j]` | the most complementary pair of charge blocks (bilinear → realized at the two profiles' extremes) |
| `s_catpi` | `f_arom_a · f_RK_b + f_arom_b · f_RK_a` | cation-π stickers (arom = F/Y/W, cation = R/K) |
| `local_catpi` | `max(max_win arom_a · max_win RK_b, reverse)` | best aromatic-block × cationic-block window pairing |
| `s_pi` | `f_arom_a · f_arom_b` | π-π stickers |
| `local_pi` | `max_win arom_a · max_win arom_b` | best aromatic-block pairing |
| `hydro_local` | `max_win hyd_a · max_win hyd_b` | hydrophobic patch × patch (KD scaled to [0,1]) |

The `local_charge` window search is exhaustive over the four extreme combinations (`max×min`, `min×max`, `max×max`, `min×min`) — correct because the score is bilinear in the two profiles, so its maximum is at a corner. `local_charge_windows` and `mechanism_windows` recover the 0-based window coordinates of the winning segments, which become the `a_seg_w{w}` / `b_seg_w{w}` sequences in the output.

> [!TIP]
> The broadcasting design is the load-bearing architectural decision: `summary()` works on 1-D vectors (one sequence) or 2-D arrays (rows = shuffles, or the stacked background), and `pair_scores` never branches on which case it holds. That is why the shuffle null (1000 permutations) and the background null (hundreds of proteome IDRs) cost essentially one extra matmul-shaped pass each — see `stack_summaries` and the `test_broadcasting_matches_elementwise` equivalence proof.

Sources: [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L10-L53), [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L84-L152), [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L155-L178), [test_idr_scores.py](tests/test_idr_scores.py#L36-L100)

## Dual Null Models: What "Complementary" Is Measured Against

A raw score is uninterpretable without a reference distribution, so every score is calibrated twice, answering two different questions:

| Null model | Question answered | Construction | Statistic |
|---|---|---|---|
| **Shuffle null** | Does the *patterning* matter (vs. composition alone)? | `n_shuffles` (default 1000) composition-preserving permutations of both IDRs; reproducible via an md5-derived seed | z-score + one-sided empirical p with add-one correction: `(1 + #{null ≥ obs}) / (n + 1)` |
| **Background null** | Is this pair more complementary than a *random partner* of either side? | every IDR paired against the taxon's background IDR set — `IDR_a × background` and `background × IDR_b` concatenated | percentile with mid-rank tie handling in [0, 1] |

The mechanism labels sit on top: each of the four mechanisms (`charge`, `cation_pi`, `pi`, `hydrophobic`) is scored by the **max of its scores' background percentiles**, counting only scores with raw value > 0 (a negative charge product cannot claim charge). The `dominant_mechanism` is that argmax when it clears `label_percentile` (default 0.95), else `"none"`; `max_mechanism_pct` is the ranking key, first within each pair (`rank` column) and run-wide in the CSV. Two secondary Boolean flags annotate binding-mode plausibility: `blocky_both` (both IDRs have κ ≥ `kappa_blocky`, since blocky charges bind more strongly than evenly spread ones) and `hydro_patch_both` (both IDRs' best-window hydrophobicity reaches the `hydro_patch_percentile` quantile of the background distribution).

```mermaid
flowchart TD
    SEQ["IDR sequence"] --> PV["property_vectors<br/>charge / arom / cat / hyd"]
    PV --> SU["summary()<br/>fractions + window extremes"]
    SU --> OBS["pair_scores(a, b) — observed"]
    SEQ --> SH["shuffle_summary()<br/>n composition-preserving perms"]
    SH --> N1["pair_scores(shuf a, shuf b)<br/>→ z + empirical p"]
    BG["background IDR stack<br/>(stack_summaries)"] --> N2["pair_scores(a, bg) · pair_scores(bg, b)<br/>→ percentiles"]
    OBS --> M["dominant_mechanism()<br/>label = top mechanism if pct ≥ 0.95, else none"]
    N1 --> M
    N2 --> M
```

Sources: [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L45-L52), [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L127-L135), [idr_scores.py](src/nanopulldown/annotate/idr_scores.py#L181-L215), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L398-L432), [test_idr_scores.py](tests/test_idr_scores.py#L103-L135)

## SPARROW Features and ALBATROSS Ensemble Dimensions

Per unique IDR sequence (keyed by the first 12 hex of the sequence md5, the same `idr_id` used in the pair table), the stage records SPARROW's sequence-grammar parameters and ALBATROSS's predicted ensemble dimensions via `batch_predict`:

| Feature group | Columns | Interpretation |
|---|---|---|
| Charge grammar | `fcr`, `ncpr`, `f_positive`, `f_negative`, `kappa`, `scd` | κ = charge segregation (0 mixed … 1 two blocks); SCD more negative = blockier opposite-charge attraction |
| Hydropathy | `hydrophobicity`, `shd`, `complexity` | SHD = clustered hydrophobics; Wootton-Federhen SEG complexity |
| Sticker content | `f_aromatic`, `f_R`, `f_K`, `f_QN`, `f_GS`, `n_Y`, `n_R`, `pscore_mean` | PScore (Vernon et al. 2018) π-contact phase-separation propensity |
| ALBATROSS ensemble | `rg`, `re`, `nu`, `asphericity`, `prefactor` | ν ≈ 0.5 theta/compact (strong intramolecular interactions) vs ≈ 0.6 self-avoiding expanded |
| Per-IDR provenance | `mean_disorder`, `metapredict_agreement`, `morf_residues`, `n_phospho`, windowed `ncpr_max/min`, `arom_max`, `cat_max`, `hyd_max` | AIUPred cross-checks and the window extremes feeding the local scores |

ALBATROSS scales `rg` with its network below 35 aa. Each row also records which `set` it belongs to (`run` | `background` | `control`), and the parquet carries column descriptions and the citation list (SPARROW/ALBATROSS idptools, Lotthammer 2024, Erdős & Dosztányi 2024, Borgia 2018) as table metadata.

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L196-L232), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L246-L267), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L65-L68)

## Phosphorylation Overlay

Charge complementarity is phosphorylation-sensitive, so Stage 1f optionally rewrites the charge alphabet before rescoring. Sites come from two sources, combinable: a TSV (`phosphosites`, columns `accession`/`position`) and/or SPARROW's own S/T/Y predictors. Each pS/pT/pY contributes **−2** to the charge vector; the pair table then reports `s_charge_phospho`, `local_charge_w{w0}_phospho`, and the deltas `d_*` (> 0 = phosphorylation *strengthens* the complementarity — e.g., phosphorylation flipping a basic IDR acidic so it pairs with K-blocks, exactly the scenario the unit test asserts).

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L31-L32), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L270-L277), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L527-L539), [test_idr_scores.py](tests/test_idr_scores.py#L82-L89)

## Built-In Positive Controls

The stage self-validates on the literature's canonical IDR-IDR pair and three constructed negatives, scored with the identical machinery and reported pass/fail:

| Control | Pair | Expectation | Pass criterion |
|---|---|---|---|
| H1.4 × ProTα | P10412 × P06454 | high | `dominant_mechanism == "charge"` on the best IDR pair |
| H1.0 × ProTα | P07305 × P06454 | high | same |
| H1.4 × H1.0 | P10412 × P07305 | low (both basic) | `pct_charge < label_percentile` even for the best pair |
| ProTα × parathymosin | P06454 × P20962 | low (both acidic) | same |

For each control, the IDR pair with the strongest `pct_charge` is selected, a `run_percentile` places its `max_mechanism_pct` among the run's actual pairs, and any failure prints a stderr warning ("a control misbehaved — read the scores with caution"). Controls are configurable via `annotate.idr_pairs.controls`; these four are the defaults (with a note that Borgia 2018 used H1.0 while the original spec named the somatic H1.4). This self-validation discipline is shared with the structure-side controls of [Positive Controls Evidence Tiers](13-positive-controls-evidence-tiers).

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L70-L76), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L613-L645)

## Configuration Knobs

All tuning lives under `annotate.idr_pairs` in the config YAML (see [Configuration Reference](22-configuration-reference)); defaults are resolved in code:

| Key | Default | Effect |
|---|---|---|
| `windows` | `[15, 25]` | window sizes for local scores; `w0` (first) gets the extended segment/MoRF columns |
| `n_shuffles` | `1000` | permutations per IDR for the shuffle null |
| `label_percentile` | `0.95` | background-percentile threshold for `dominant_mechanism` and the negative-control pass bar |
| `kappa_blocky` | `0.3` | κ threshold for the `blocky_both` flag |
| `hydro_patch_percentile` | `0.9` | background quantile defining a hydrophobic patch |
| `background.{taxon, n, seed, max_len, reviewed}` | `3702, 500, 0, 2000, true` | background proteome sample in `fetch_idr_reference` |
| `controls` | 4 literature pairs | positive/negative control definitions |
| `phosphosites` / `predict_phosphosites` | off | phosphorylation overlay sources |
| `top_n_plots` | `20` | top pairs getting mechanism heatmap + profile figures |
| `disorder_cutoff` / `max_gap` / `min_len` | consensus / `10` / `30` | IDR calling (falls back to `annotate.consensus.disorder_cutoff`) |

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L360-L371), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L486-L490), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L104-L107)

## Reproducible Environment Pinning

The `nanopulldown-sparrow` env is engineered for bit-level reproducibility of a dependency that has *no PyPI release and changes under active development*: SPARROW is installed from a **pinned git commit** (`03aa232…`), and the commit is written into the output metadata. Two non-obvious pins document hard-won platform lessons: `pyfamsa` must come from bioconda (PyPI's 0.6/0.7 Linux wheels need glibc > 2.28 and the sdist needs C++20 — RHEL 8/CAIUS fails both), and `parrot` — SPARROW's unpinned direct-URL git dependency — cannot be pinned in the same YAML (pip sees a duplicate direct URL as `ResolutionImpossible`), so `sparrow.post-deploy.sh` reinstalls it `--no-deps` at commit `8d5c671…` right after env creation. The env is **CPU-only** and cheap: ALBATROSS batch prediction of a few thousand IDRs takes seconds; the only GPU-adjacent line is `torch.set_num_threads` honoring `--threads`. Note the license: SPARROW is CC BY-NC-ND (non-commercial use).

Sources: [envs/sparrow.yaml](envs/sparrow.yaml#L1-L35), [sparrow.post-deploy.sh](envs/sparrow.post-deploy.sh#L1-L8)

## Outputs and Reporting Surfaces

Four artifacts land per run, all with provenance metadata (SPARROW version, IDR thresholds, window sizes, shuffle count, background size/taxon, label percentile, phosphorylation on/off) embedded in the parquet key-value metadata:

| Artifact | Content |
|---|---|
| `<annotation>/idr_features.parquet` | one row per IDR (run, background, control) with all features |
| `<annotation>/idr_pair_scores.parquet` | one row per (pair, bait IDR, prey IDR), ~70 columns |
| `<reports>/preprocessing/idr_pair_scores.csv` | the same, ranked run-wide, with display names inserted |
| `<reports>/preprocessing/idr_controls.csv` + `idr_pairs/` figures | controls with pass/fail; per top pair a mechanism heatmap and windowed-profile figures |

Ranking is stable and two-keyed: within a pair by `max_mechanism_pct` then `local_charge_w0`; run-wide by the same keys descending. The CSV surfaces in the Datavzrd bundle as the "IDR complementarity (SPARROW)" view (datasets `idr_pairs`/`idr_controls`; new score columns render without config edits) — see [Datavzrd Report Bundle](19-datavzrd-report-bundle). The report caption ties the channel into the structure stage: per-pair **"PLIP contacts on SPARROW IDR pairs"** figures overlay the winning IDR segments onto actual inter-chain contacts from the folded models, closing the loop between sequence-level complementarity and structural evidence. Per-IDR windowed profiles on the folded sequences are also reused by the heatmap figures of [Domain Confidence Heatmaps](20-domain-confidence-heatmaps) family.

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L36-L41), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L647-L672), [idr.datavzrd.yaml](report/datavzrd/idr.datavzrd.yaml#L1-L32), [idr_pairs.rst](report/captions/idr_pairs.rst#L6-L15), [Snakefile](Snakefile#L82-L84)

## What the Scores Do and Do Not Tell You

Read `max_mechanism_pct` as *"this IDR pair is more complementary than X% of pairings of the same IDR with random proteins of the taxon"* — a screening prior, not an affinity. The shuffle z asks a narrower question (does block-level patterning beat the same composition randomly arranged?), and `local_charge` windows nominate *where* on each chain the complementarity concentrates — hypotheses the folding stage can then test. The design intent is explicit in three places: the module docstring ("Ranks candidates; it is not a binding energy"), the parquet table description ("Heuristic ranking, not binding energies"), and the report caption. If you need the complementary sequence-level channels, continue to [min-iPAE SLiM Detection](16-min-ipae-slim-detection) (structure-derived motif evidence) and [ELM Motif Partner Matching](18-elm-motif-partner-matching) (regex × domain evidence).

Sources: [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L11-L12), [idr_pairs.py](src/nanopulldown/annotate/idr_pairs.py#L658-L660), [idr_pairs.rst](report/captions/idr_pairs.rst#L10-L14)

## Where to Go Next

- **Upstream inputs**: how chains and fragments are specified — [Pair Specification Schema](11-pair-specification-schema), [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting)
- **Sibling statistical channels**: [Conformal Decoy Calibration](15-conformal-decoy-calibration), [min-iPAE SLiM Detection](16-min-ipae-slim-detection), [ELM Motif Partner Matching](18-elm-motif-partner-matching)
- **Consumers of these outputs**: [PLIP Contact Analysis](10-plip-contact-analysis), [Datavzrd Report Bundle](19-datavzrd-report-bundle)
- **Operational reference**: every knob above in context — [Configuration Reference](22-configuration-reference); running the CLI steps by hand — [CLI Command Reference](23-cli-command-reference)