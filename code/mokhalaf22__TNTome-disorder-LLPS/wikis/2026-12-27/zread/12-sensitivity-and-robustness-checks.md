

Every headline claim in this study — 21.7% of the TNTome highly disordered, 28.1% predicted phase-separation drivers, 86.6% of scored highly disordered proteins flagged as drivers — rests on choices that could in principle manufacture the result: a 0.5 per-residue score cut-off, a 50% PPIDR class boundary, a pLLPS ≥ 0.60 driver threshold, a few special proteins scored with edited sequences, and two web servers (RIDAO, FuzDrop) that might not return identical answers twice. This page documents the dedicated check scripts in `02_analyses/scripts/` that test each of those dependencies. It sits between the control-set pages and covers only the *verification* analyses; control-set construction and matching live in [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching), and membrane reference-set variants in [Membrane Reference Set Comparison](11-membrane-reference-set-comparison).

Sources: [README.md](README.md#L60-L64), [08_llps_and_distribution.py](02_analyses/scripts/08_llps_and_distribution.py#L1-L7), [SCRIPTS.md](SCRIPTS.md#L48-L75)

## The Verification Architecture

The checks form three layers. **Layer 1** asks whether the instruments themselves are stable: RIDAO was re-run on 771 TNTome proteins, and FuzDrop behavior under sequence edits was probed directly. **Layer 2** asks whether the driver fraction survives threshold changes and the removal of suspicious compositions (glycine-extended inputs, tropomyosin isoforms, coiled coils, unreviewed entries). **Layer 3** asks whether the classification scheme depends on one predictor and whether extreme-set selection was arbitrary. Each layer writes a standalone report into `02_analyses/results/`, so every check is auditable in isolation.

```mermaid
flowchart LR
    subgraph SRC["Per-protein data"]
        MT["master_integration_table.tsv"]
        S1["S1_protein_table.tsv"]
        RAW["RIDAO/ raw Dec-2026 jobs<br/>iupred_cache_u2os/"]
    end
    subgraph L1["Layer 1 - Instrument repeatability"]
        P4["04_parse_ridao_jobs.py"]
        G9["09_glycine_check.py"]
    end
    subgraph L2["Layer 2 - Threshold / composition sensitivity"]
        L8["08_llps_and_distribution.py"]
        C10["10_coiled_coil.py"]
    end
    subgraph L3["Layer 3 - Classification concordance"]
        C15["15_concordance_and_checks.py"]
        T23["23_ordered_ties.py"]
    end
    RAW --> P4
    MT --> P4
    S1 --> G9
    MT --> L8
    S1 --> C10
    MT --> C15
    MT --> T23
    P4 --> O1["ridao_rerun_report.txt"]
    G9 --> O2["glycine_check_report.txt"]
    L8 --> O3["llps_sensitivity.tsv<br/>distribution_report.txt"]
    C10 --> O4["coiled_coil_sensitivity.tsv"]
    C15 --> O5["checks_report.txt"]
    T23 --> O6["ordered_ties_report.txt"]
```

| Concern probed | Script | Primary outputs | Needs |
|---|---|---|---|
| RIDAO run-to-run drift | `04_parse_ridao_jobs.py` | `ridao_rerun_tntome.tsv`, `ridao_rerun_report.txt` | raw archive |
| FuzDrop score stability under sequence edits | `09_glycine_check.py` | `glycine_check_controls.tsv`, `glycine_check_report.txt` | manual FuzDrop result file |
| Driver threshold + outlier composition | `08_llps_and_distribution.py` | `llps_sensitivity.tsv`, `llps_by_ppidr_bin.tsv`, `distribution_report.txt` | nothing more |
| Coiled-coil confound in disorder calls | `10_coiled_coil.py` | `coiled_coil_sensitivity.tsv`, `coiled_coil_sensitivity_tntome.tsv` | network (UniProt) |
| Predictor dependence, entry redundancy | `15_concordance_and_checks.py` | `concordance_predictors.tsv`, `checks_report.txt` | nothing more |
| Extreme-selection ties | `23_ordered_ties.py` | `ordered_ties.tsv`, `ordered_ties_report.txt` | nothing more |
| RBP / hub placement in source fractions | `16_rbp_fraction_checks.py` | `rbp_fraction_report.txt`, `rbp_share_by_fraction.tsv` | nothing more |
| Vesicle-fraction alternative explanation | `05_controls.py` | `control_vesicle_fractions.tsv`, `control_report.txt` | nothing more |
| TNTome membership at equal abundance | `22_tntome_membership.py` | `tntome_membership_robustness.tsv` | nothing more |

Sources: [SCRIPTS.md](SCRIPTS.md#L52-L75), [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L1-L11), [08_llps_and_distribution.py](02_analyses/scripts/08_llps_and_distribution.py#L1-L7)

## Instrument Repeatability: the RIDAO Re-run

RIDAO is a login-gated web server, so the study treats its stability as an empirical question rather than an assumption. `03_make_server_inputs.py` prepared a second RIDAO job over 771 TNTome proteins, and `04_parse_ridao_jobs.py` parses both December-2026 jobs — the U2OS control and the repeat run — with *exactly* the parsing rules of part 1 (`03_parse_ridao.py`): PPIDR is the percentage of residues with MDP score ≥ 0.5, disordered regions are runs of MDP ≥ 0.5 at least 4 residues long, and CH-CDF quadrants follow the signs of dCDF and dCH. The script then merges the re-run values against the final-run master table and reports, per protein: sequence-length identity, PPIDR agreement to within 0.01 percentage points plus the largest absolute difference, Pearson r, agreement of disorder class and CH-CDF quadrant, largest dCDF/dCH differences to five decimals, and agreement of both IDR-count features. All of it lands in `ridao_rerun_tntome.tsv` (one row per protein, with a `PPIDR_difference` column) and a human-readable `ridao_rerun_report.txt`.

As a second instrument check, the same script cross-validates the IUPred-long predictor *embedded in RIDAO's output* against the public IUPred2A server, using the cached per-residue files in `results/iupred_cache_u2os/`: it recomputes PPIDR from the API files, restricts to identical sequence lengths, and reports the Pearson r, the mean absolute difference in percentage points, and the agreement rate of the ≥ 50% highly disordered call. A mirror-image cross-check for the TNTome itself (public IUPred2A vs RIDAO) is done by `membrane_control/step4_iupred_score.py` and belongs to the membrane comparison.

> [!TIP]
> The repeatability comparison is only apples-to-apples because `04_parse_ridao_jobs.py` imports `classify` from `common.py` and re-declares the identical `quadrant()` logic — if you adapt the pipeline to another protein set (see [Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets)), keep those two functions synchronized or the rerun report will measure your parser, not the server.

Sources: [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L38-L69), [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L89-L123), [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L100-L121), [README.md](README.md#L110-L113)

## FuzDrop: the Glycine Check and Cross-Run Agreement

FuzDrop received the most targeted verification because two proteins entered it with an artificial edit. PTMA and MARCKSL1 returned no score in the original run and were re-scored after appending one C-terminal glycine — so the study must show that the edit itself does not distort scores. `09_glycine_check.py` is a two-phase script with a deliberate three-arm design:

1. **`make`** writes `server_inputs/fuzdrop_glycine_check.fasta` with 24 sequences: the native PTMA and MARCKSL1, their glycine-extended versions, and 20 highly disordered control proteins of 80–300 residues, each extended with one glycine. The controls are drawn from proteins scored natively in the final run and spread evenly across the observed pLLPS range via `np.linspace` over the pLLPS-sorted pool, so the measured effect is not biased toward one score regime.
2. **`analyse`** reads the returned `results/fuzdrop_glycine_check.csv` and asks three questions: are the native sequences scored now; do the extended sequences reproduce the manuscript values; and how much does one glycine move the score of the 20 controls (median and maximum absolute difference, plus how many driver calls at ≥ 0.60 flipped). Results go to `glycine_check_controls.tsv` and `glycine_check_report.txt`.

```mermaid
flowchart TD
    A["09_glycine_check.py make"] --> B["fuzdrop_glycine_check.fasta<br/>2 native + 2 extended + 20 extended controls"]
    B --> C["FuzDrop submission via<br/>08_run_fuzdrop.py"]
    C --> D["results/fuzdrop_glycine_check.csv"]
    D --> E["09_glycine_check.py analyse"]
    E --> F["Arm 1: native PTMA / MARCKSL1"]
    E --> G["Arm 2: extended reproduce<br/>manuscript values?"]
    E --> H["Arm 3: delta-pLLPS on 20 controls"]
    F --> I["glycine_check_controls.tsv<br/>glycine_check_report.txt"]
    G --> I
    H --> I
```

Beyond the glycine probe, FuzDrop stability was tested structurally. First, 30 TNTome proteins were included in the control-sample submission although they had been scored before — all 30 returned the same score as before. Second, the master table carries a `pLLPS_source` column distinguishing three submission rounds (`final run (highly disordered set)`, `January 2026 run` for 152 proteins, `revision run` for 769 December-2026 scores), and `08_llps_and_distribution.py` explicitly compares the January and revision runs per disorder class (driver fraction and median pLLPS where both runs have members), turning provenance metadata into a reproducibility test rather than a footnote.

> [!TIP]
> The control-pool selection in `09_glycine_check.py` filters on `pLLPS_source == 'final run (highly disordered set)'` — mixing sources would confound the glycine effect with cross-run server drift, which is exactly what arms 1–3 are trying to isolate.

Sources: [09_glycine_check.py](02_analyses/scripts/09_glycine_check.py#L1-L35), [09_glycine_check.py](02_analyses/scripts/09_glycine_check.py#L36-L59), [README.md](README.md#L297-L304), [README.md](README.md#L184-L187), [08_llps_and_distribution.py](02_analyses/scripts/08_llps_and_distribution.py#L55-L60)

## Threshold and Composition Sensitivity of the Driver Fraction

The 0.60 driver cut-off and the composition of the scored set are the two most obvious threats to the "86.6% of highly disordered proteins are drivers" claim, and `08_llps_and_distribution.py` attacks both. **Threshold sensitivity** recomputes the driver fraction per disorder class and overall at cut-offs 0.50, 0.60, 0.70 and 0.80, and additionally bins PPIDR into deciles to show the driver fraction as a fine-grained gradient rather than a binary outcome (`llps_by_ppidr_bin.tsv`). **Composition sensitivity** (`llps_sensitivity.tsv`) recomputes the highly disordered driver fraction on a chain of leave-out sets, each with a Wilson 95% confidence interval from `scipy.stats.binomtest`: all scored highly disordered proteins → without PTMA and MARCKSL1 (the glycine-extended inputs) → without the tropomyosins TPM1/TPM2 → without both pairs → without all `TPM*`-family entries → reviewed Swiss-Prot entries only. The script also prints the offending rows with their PPIDR values across three predictors so a reviewer can see exactly which proteins are being removed and why.

The coiled-coil confound gets its own script because it is a systematic, not incidental, threat: disorder predictors trained on globular proteins tend to call coiled coils disordered. `10_coiled_coil.py` downloads UniProt coiled-coil annotations (batched REST queries of 100 accessions, with retries and a local cache `uniprot_coiled_coil_raw.tsv`), computes the fraction of residues in annotated coiled coils, and recomputes the highly disordered driver fraction after removing proteins with > 50% coiled coil, > 25%, or *any* annotated coiled coil (`coiled_coil_sensitivity.tsv`). A whole-TNTome variant (`coiled_coil_sensitivity_tntome.tsv`) additionally excludes the tropomyosin entries — including the unreviewed TrEMBL isoforms H7BYY1 and Q5TCU3, which carry no UniProt coiled-coil annotation and therefore must be excluded by gene name — and reports how the highly disordered percentage and median PPIDR shift. It also shows the median PPIDR of mostly-coiled-coil proteins across MDP, VSL2B and IUPred-L, quantifying the confound directly.

Sources: [08_llps_and_distribution.py](02_analyses/scripts/08_llps_and_distribution.py#L61-L69), [08_llps_and_distribution.py](02_analyses/scripts/08_llps_and_distribution.py#L103-L122), [10_coiled_coil.py](02_analyses/scripts/10_coiled_coil.py#L13-L43), [10_coiled_coil.py](02_analyses/scripts/10_coiled_coil.py#L49-L99), [SCRIPTS.md](SCRIPTS.md#L58-L61)

## Classification Concordance and Predictor Dependence

The disorder classes come from one predictor (RIDAO's MDP), so `15_concordance_and_checks.py` tests whether the classification is a single-predictor artifact. Its four probes, all consolidated into `checks_report.txt`:

- **Class × CH-CDF quadrant concordance.** The crosstab behind Table 3 (`concordance_class_by_quadrant_table.tsv`) with chi-square and Cramér's V, row percentages, and correlations of PPIDR against dCDF and dCH. A companion set of **Cohen's kappa** comparisons measures agreement between the CDF-based binary division (Q1/Q2) and PPIDR-threshold divisions at 10%, 30% and 50%, plus Q1-vs-highly-disordered and Q3-vs-ordered concordance — quantifying how much the two orthogonal classification schemes of [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification) actually overlap.
- **Predictor dependence.** Class distributions are recomputed for all seven predictors RIDAO reports (MDP, VSL2B, VLXT, VL3, IUPred_S, IUPred_L, PONDR_FIT), each with Spearman correlation to MDP (`concordance_predictors.tsv`). A strictness count then asks how many proteins the *six non-MDP predictors* would call highly disordered unanimously, by ≥ 4 votes, or by none — bounding how much the headline class depends on MDP alone.
- **RIDAO vs D2P2 across the whole TNTome.** Merging the full D2P2 consensus from `external_data/d2p2_full_tntome_2026-03/` (the whole-genome query documented in [D2P2 Consensus and Missing Recovery](7-d2p2-consensus-and-missing-recovery)), it reports Pearson/Spearman correlation, mean absolute difference, same-class rate, and the HD-restricted correlation used in the manuscript (`concordance_d2p2_full.tsv`).
- **Entry redundancy.** Duplicated gene entries are listed, and the class counts and driver fractions are recomputed keeping one entry per gene with reviewed entries preferred — showing the fractions are not inflated by redundant TrEMBL isoforms.

The same script also reports abundance-related checks (TNT iBAQ vs Beck-2011 whole-cell copy numbers, detection across all 12 preparations); those belong narratively to [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching) and are only noted here for completeness. Finally, a distribution-shape test in `08_llps_and_distribution.py` closes the loop on the class thresholds themselves: skewness, excess kurtosis, the bimodality coefficient, and Silverman's critical-bandwidth test with a 500-replicate smoothed bootstrap (`distribution_report.txt`) establish whether the PPIDR distribution genuinely separates into the classes the 50% boundary claims, or whether the boundary slices through a continuum.

Sources: [15_concordance_and_checks.py](02_analyses/scripts/15_concordance_and_checks.py#L22-L56), [15_concordance_and_checks.py](02_analyses/scripts/15_concordance_and_checks.py#L67-L97), [08_llps_and_distribution.py](02_analyses/scripts/08_llps_and_distribution.py#L152-L189), [README.md](README.md#L270-L274)

## Selection Robustness at the Extremes

The 15-most-ordered proteins of Figure 6 were picked from a tie region: the source data contains **26 proteins with no predicted disorder at all**, of which only 15 were carried into the deep-dive analyses. `23_ordered_ties.py` makes that selection auditable by listing all 26 in `ordered_ties.tsv` and statistically comparing the 15 analyzed against the 11 not analyzed in `ordered_ties_report.txt` — the check that the extreme-set conclusions in the AlphaFold and ELM analyses are not an artifact of which tied proteins happened to be chosen. This complements `05_extract_extremes.py` on the part-1 side, which produced the original 15+15 extremes list.

Sources: [README.md](README.md#L151-L155), [SCRIPTS.md](SCRIPTS.md#L75)

## Auxiliary Checks and How to Run Them

Three smaller checks round out the robustness layer. `16_rbp_fraction_checks.py` verifies *where* the RNA-binding proteins and the driver-network hubs sit across the fractionation data of the source study (`rbp_fraction_report.txt`, `rbp_hubs_fraction.tsv`, `rbp_share_by_fraction.tsv`) — guarding the hub/RBP claims against a fraction-allocation artifact. `05_controls.py` computes the TNT-vs-vesicle-fraction comparison (`control_vesicle_fractions.tsv`) as the alternative-explanation check for why the TNTome looks enriched (its membrane-variant arm is covered in [Membrane Reference Set Comparison](11-membrane-reference-set-comparison)). `22_tntome_membership.py` emits `tntome_membership_robustness.tsv` alongside its membership tables, recording which U2OS proteins are found in the TNTome under the equal-abundance comparison.

All commands run from inside `02_analyses/`. The offline checks need nothing beyond the archive:

```bash
cd 02_analyses
python3 scripts/08_llps_and_distribution.py      # threshold + composition sensitivity, bimodality
python3 scripts/15_concordance_and_checks.py     # concordance, predictor dependence, redundancy
python3 scripts/23_ordered_ties.py               # extreme-selection ties
python3 scripts/10_coiled_coil.py                # needs network (UniProt REST)
python3 scripts/09_glycine_check.py make         # then submit via FuzDrop, then:
python3 scripts/09_glycine_check.py analyse      # needs results/fuzdrop_glycine_check.csv
```

`04_parse_ridao_jobs.py` additionally requires the raw-output archive (the `RIDAO/` job folders), stopping with a named-path message if it is missing. Every offline script here is also covered by the automated byte-comparison harness described in [Reproducibility Verification Harness](16-reproducibility-verification-harness).

| Command | Verification delivered | Dependency |
|---|---|---|
| `08_llps_and_distribution.py` | Cut-off sweep, leave-out sets with Wilson CIs, PPIDR bins, bimodality bootstrap | offline |
| `15_concordance_and_checks.py` | Kappas, 7-predictor classes, D2P2 concordance, redundancy | offline |
| `23_ordered_ties.py` | 26-vs-15 tie comparison | offline |
| `10_coiled_coil.py` | Coiled-coil removal sweep + tropomyosin handling | network |
| `09_glycine_check.py make/analyse` | Glycine-effect isolation, cross-run score identity | manual FuzDrop result |
| `04_parse_ridao_jobs.py` | 771-protein RIDAO repeatability + IUPred2A cross-check | raw archive |

Sources: [SCRIPTS.md](SCRIPTS.md#L52-L68), [SCRIPTS.md](SCRIPTS.md#L75), [README.md](README.md#L306-L315)

## Where to Go Next

For the control sets these checks lean on, read [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching) and [Membrane Reference Set Comparison](11-membrane-reference-set-comparison); for the classification machinery being cross-validated, see [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification) and [D2P2 Consensus and Missing Recovery](7-d2p2-consensus-and-missing-recovery); and for the automated re-run-and-compare layer that wraps all offline checks, continue to [Reproducibility Verification Harness](16-reproducibility-verification-harness).
