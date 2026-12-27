

This page explains how the TNTome-disorder-LLPS archive tests whether the tunneling nanotube proteome's unusually high intrinsic disorder is a general property of the protein set rather than an artifact of comparing against an unrepresentative baseline. The membrane reference set — roughly 2,790 proteins from a Human Protein Atlas "cellular membrane" export — is scored with the *same* RIDAO predictor pipeline used for the TNTome, then compared through four-class chi-square tests, an authoritative IUPred2A cross-check, and (in Part 2) ten sensitivity variants of the reference set. The implementation spans five numbered scripts in `01_protein_table/membrane_control/` plus a dedicated analysis block in `02_analyses/scripts/05_controls.py`.

This page assumes familiarity with the PPIDR metric and the four-class disorder scheme described in [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification), and with the overall two-part layout described in [Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture).

## Why a Membrane Control Exists

The scientific question behind this pipeline is a confound: tunneling nanotubes are membrane-delimited structures, so a critic could argue that the TNTome's disorder profile simply reflects what any membrane-associated protein population looks like. The control therefore builds a large, independently sourced reference set of membrane proteins, runs it through the identical scoring machinery, and asks whether the TNTome's distribution of disorder classes still differs significantly. If the answer is yes — and the stored results show it is, with χ² up to 34.8 and p ≈ 1.3×10⁻⁷ — the TNTome's disorder cannot be dismissed as a membrane-protein property.

The design follows one non-negotiable principle visible throughout the code: **same-predictor guarantee**. Membrane proteins are never scored by a different tool or a literature lookup; they are scored by the same RIDAO MDP-mode run format as the TNTome, and the four-group classification thresholds (`<10` Mostly Ordered, `10–30` Partially, `30–50` Moderately, `>=50` Highly Disordered at a per-residue cutoff of 0.5) are identical in every comparison function. The docstring of `step5_final.py` states this explicitly: "Membrane proteins are scored from the RIDAO run of this study… i.e. the SAME predictor pipeline used for the TNTome."

Sources: [step5_final.py](01_protein_table/membrane_control/step5_final.py#L1-L15), [README.md](README.md#L120-L124)

## Pipeline Architecture

The control is a five-step linear pipeline embedded inside Part 1, with one human-in-the-loop server step (RIDAO) between step 2 and step 5, and a Part 2 consumer that reuses the per-protein scores for sensitivity analysis. Steps 1, 2, and 4 require network access; steps 3 and 5 read the raw RIDAO `.dat` files that ship in the second Zenodo archive (marked "(raw)" in the archive's own terminology).

```mermaid
flowchart TD
    A["atlas/atlas.tsv<br/>(HPA 'cellular membrane' export,<br/>2,805 genes)"] --> B["step1_parse_atlas.py<br/>gene→UniProt mapping,<br/>dedup, cleaning flags"]
    B -->|membrane_ids.tsv| C["step2_fetch_seqs.py<br/>batched UniProt FASTA fetch<br/>(batches of 100)"]
    C -->|membrane.fasta| D["RIDAO server<br/>(manual upload, MDP mode)<br/>membrane_control_ridao/MDP-MODE/*.dat"]
    E["ridao_manual/MDP_MODE/*.dat<br/>(TNTome raw RIDAO output)"] --> F["step3_tntome_from_ridao.py<br/>recompute PPIDR_MDP /<br/>PPIDR_VSL2B / PPIDR_IUPL"]
    D --> G["step5_final.py<br/>parse + classify + χ² + figure"]
    F -->|tntome_ppidr_by_predictor.tsv| G
    B -->|in_cleaned flag| G
    H["step4_iupred_score.py<br/>IUPred2A REST API, cached,<br/>8 concurrent workers"] -.->|cross-check only| G
    G --> I["membrane_control_comparison.tsv/.xlsx<br/>membrane_control_chisquare.tsv<br/>membrane_disorder_classified.tsv<br/>figures/membrane_disorder_control.png"]
    I --> J["02_analyses/scripts/05_controls.py<br/>(section B) — 10 sensitivity<br/>variants of the reference set"]
```

Three facts about run order matter for anyone reproducing this: the membrane scripts are invoked from inside `01_protein_table/` (`python3 membrane_control/<name>.py`), not from the subfolder itself; steps 3 and 5 hard-fail with an explanatory message and write nothing if the raw-output archive is missing; and RIDAO itself is a manual upload step, so it sits *outside* the scripted chain. All of this is documented in the archive's own runbook.

Sources: [SCRIPTS.md](SCRIPTS.md#L27-L31), [README.md](README.md#L96-L124), [step3_tntome_from_ridao.py](01_protein_table/membrane_control/step3_tntome_from_ridao.py#L19-L22), [step5_final.py](01_protein_table/membrane_control/step5_final.py#L48-L53)

## Building the Reference Set (Steps 1–2)

Step 1 turns the raw Human Protein Atlas export into two nested protein sets: **FULL** (every unique UniProt accession) and **CLEANED** (FULL minus two systematically biased categories). The script first reads `atlas/atlas.tsv` with string dtypes, extracts the first accession from multi-accession rows, and reports coverage statistics. Rows lacking a UniProt accession are recovered by querying the UniProt REST search endpoint with an `gene_exact` + `organism_id:9606` + `reviewed:true` query, rate-limited with a 100 ms sleep. The result set is then deduplicated on accession, and the cleaned subset is computed from two regex-driven filters written to flag columns (`drop_olf`, `drop_ig`) rather than applied invisibly:

| Filter | Matching rule | Rationale |
|---|---|---|
| Olfactory receptors | gene matches `^OR\d`, or 'olfact' appears in description / molecular function / protein class | 7TM proteins that are intrinsically ordered and would inflate the "ordered" side of the reference |
| Antibody & TCR fragments | `^IGH[VDJ]\|…\|^IGKC\|…` and `^TR[ABGD][VDJ]\d\|^TR[ABGD]C$` | secreted variable-region fragments, not membrane receptors |

The comment block in the source is explicit about why the second filter uses precise gene-name patterns instead of the word "immunoglobulin": a description-keyword match would falsely drop legitimate Ig-superfamily membrane receptors such as IGSF*, ILDR*, KIR*, LILR*, and TMIGD*, and would also catch unrelated genes like TRADD and TRAF*. Only six proteins end up dropped (2,789 FULL → 2,783 CLEANED), which is itself a robustness signal — the conclusion does not hinge on the cleaning.

Step 2 fetches canonical FASTA sequences for every accession from `membrane_control/membrane_ids.tsv` in batches of 100 via a single `accession:A OR accession:B …` query, retrying up to four times with linear backoff (`2*(attempt+1)` seconds), then writes `membrane.fasta` and a `membrane_seq_lengths.tsv` length table. The per-row flags and gene names travel with the set in `membrane_ids.tsv`, which is the join key for every later step.

Sources: [step1_parse_atlas.py](01_protein_table/membrane_control/step1_parse_atlas.py#L5-L77), [step2_fetch_seqs.py](01_protein_table/membrane_control/step2_fetch_seqs.py#L8-L43), [DATA_SOURCES.md](DATA_SOURCES.md#L20-L24)

## Same-Predictor Scoring and the Anchor Assertion (Steps 3–4)

Step 3 recomputes the TNTome's per-protein PPIDR from the stored per-residue RIDAO output in `ridao_manual/MDP_MODE/` — not from the Part 1 summary table — so that the TNTome and membrane baselines are computed by literally the same column-extraction code. It reads the job's `seq.dat` to map job IDs to UniProt accessions, parses each `.dat` file with a fixed 12-column schema (`mdp`, `vsl2b`, `iupred_l`, …), and computes three PPIDR variants: **MDP** (the meta-consensus that drives the published headline numbers), **VSL2B** (the paper's named single predictor), and **IUPred-L** (a completeness fallback). Each is classified into the four groups with the shared `classify()` threshold ladder.

Step 4 is a pure triangulation step: it re-scores accessions against the authoritative IUPred2A REST API at `iupred2a.elte.hu/iupred2a/long/{acc}` to check that the RIDAO-reported IUPred-L values are faithful. Its engineering is worth noting for anyone adapting the pattern — a per-accession file cache (`membrane_control/iupred_cache/`), a ThreadPoolExecutor with 8 workers, five retry attempts with growing sleeps, and output validation (`# POS` or `IUPRED SCORE` must appear in the response before it is cached). PPIDR here means the fraction of residues with IUPred-long score ≥ 0.5, computed identically to step 3.

The architectural payoff arrives at the top of step 5, where the recomputed TNTome MDP distribution is asserted against the published values before any comparison is allowed to run:

```python
assert list(tnt_dist['MDP']) == [443, 304, 174, 255], f"MDP anchor broken: {tnt_dist['MDP']}"
```

This is the pipeline's self-check that the recompute path (step 3) reproduces the paper's headline 443/304/174/255 (N = 1176) exactly. If the raw archive, the parsing schema, or the thresholds ever drift, the comparison refuses to run rather than silently producing numbers that don't match the manuscript.

> [!TIP]
> The anchor assertion makes `step5_final.py` a de facto regression test for the whole disorder-scoring stack: any change to column indices, the 0.5 cutoff, or the class thresholds breaks the run loudly at this line instead of propagating into statistics. Keep it intact when porting the pipeline to a new protein set.

Sources: [step3_tntome_from_ridao.py](01_protein_table/membrane_control/step3_tntome_from_ridao.py#L15-L56), [step4_iupred_score.py](01_protein_table/membrane_control/step4_iupred_score.py#L11-L56), [step5_final.py](01_protein_table/membrane_control/step5_final.py#L74-L79)

## The Statistical Comparison (Step 5)

Step 5 parses the membrane RIDAO output directory with the same `parse_ridao_dir()` logic (including its own `seq.dat` job→accession map), merges in the gene names and `in_cleaned` flags from step 1, and handles one edge case explicitly: a single TrEMBL accession (`A0A087WWS6`) present in the RIDAO output but absent from the gene table is retained in both FULL and CLEANED rather than silently lost. It then builds a 2×4 contingency table (membrane counts vs. TNTome counts across the four disorder classes) and runs `scipy.stats.chi2_contingency` for two predictors × two set variants — four tests total, all recorded with a directional verdict.

The stored results in `membrane_control_chisquare.tsv` are:

| Test | χ² | df | p | Direction |
|---|---|---|---|---|
| VSL2B, membrane-FULL vs TNTome | 17.26 | 3 | 6.26×10⁻⁴ | TNTome MORE disordered than membrane |
| VSL2B, membrane-CLEANED vs TNTome | 17.05 | 3 | 6.90×10⁻⁴ | TNTome MORE disordered than membrane |
| MDP, membrane-FULL vs TNTome | 34.84 | 3 | 1.31×10⁻⁷ | TNTome MORE disordered than membrane |
| MDP, membrane-CLEANED vs TNTome | 34.69 | 3 | 1.42×10⁻⁷ | TNTome MORE disordered than membrane |

The underlying distribution table (`membrane_control_comparison.tsv`) shows where the difference lives. Under the paper's actual MDP metric, the two populations are nearly indistinguishable at the ordered end but diverge sharply at the disordered end — and the same pattern appears under VSL2B, alongside the whole-proteome reference (Antonietti et al., VSL2, N = 20,317) for a three-way context:

| Class | TNTome MDP (N=1176) | Membrane cleaned MDP (N=2783) | TNTome VSL2B | Membrane cleaned VSL2B | Whole proteome VSL2 (Antonietti) |
|---|---|---|---|---|---|
| Mostly Ordered | 443 (37.7%) | 1029 (37.0%) | 30 (2.6%) | 94 (3.4%) | — (5.5%) |
| Partially Disordered | 304 (25.9%) | 883 (31.7%) | 471 (40.1%) | 1200 (43.1%) | — (33.7%) |
| Moderately Disordered | 174 (14.8%) | 460 (16.5%) | 289 (24.6%) | 751 (27.0%) | — (23.5%) |
| Highly Disordered | 255 (21.7%) | 411 (14.8%) | 386 (32.8%) | 738 (26.5%) | — (37.4%) |

Note the deliberate asymmetry in the whole-proteome column: no per-class counts exist for it, so it enters as percent-only values (rendered with the `pcell()` helper as `— (x%)`) with N = 20,317 in the final row. Step 5 also runs the IUPred2A cross-check when the step-4 output files exist, reporting per set (TNTome and membrane) the Pearson r between RIDAO IUPred-L PPIDR and API PPIDR, the mean absolute difference, and the four-class agreement rate — turning "same-predictor guarantee" from a claim into a measured quantity.

The step's outputs are: the comparison table as TSV and Excel (`membrane_control_comparison.tsv` / `.xlsx`, with the Excel write wrapped in a try/except so a missing openpyxl degrades gracefully), the chi-square table (`membrane_control_chisquare.tsv`), the per-protein table `membrane_disorder_classified.tsv` sorted descending by `PPIDR_VSL2B`, and the two-panel figure `figures/membrane_disorder_control.png` (panel A: VSL2 three-way bar chart; panel B: MDP, which the figure caption notes has no whole-proteome counterpart). This figure is Figure 2 of the paper.

Sources: [step5_final.py](01_protein_table/membrane_control/step5_final.py#L56-L105), [step5_final.py](01_protein_table/membrane_control/step5_final.py#L131-L218), [membrane_control_chisquare.tsv](01_protein_table/membrane_control_chisquare.tsv#L1-L6), [membrane_control_comparison.tsv](01_protein_table/membrane_control_comparison.tsv#L1-L7), [README.md](README.md#L120-L124)

## Sensitivity Variants in Part 2

Section B of `02_analyses/scripts/05_controls.py` ("Membrane reference set variants") stress-tests the headline result against ten increasingly restrictive definitions of what counts as a "membrane protein". The script first caches per-protein PPIDR values extracted from the raw membrane RIDAO `.dat` files into `results/membrane_control_ppidr.tsv` (a file-format-agnostic re-parse using `np.loadtxt` on columns 3, 6, and 9 — VSL2B, IUPred-L, MDP), then enriches each protein with four restriction flags: U2OS RNA expression (nTPM ≥ 1 from the Human Protein Atlas cell-line table), detection in the U2OS proteome of Beck et al. 2011, membership in the TNTome, and HPA annotations (plasma-membrane location, "Predicted membrane proteins" class).

For each predictor (MDP, VSL2B, IUPred_L) and each of the ten variants, the script computes a full-distribution chi-square against the TNTome, a Mann-Whitney U test on continuous PPIDR, and a 2×2 Fisher exact test on the highly-disordered share alone (with odds ratio). The variant list, verbatim from the source:

| Variant | Restriction logic |
|---|---|
| All (as in the manuscript) | every RIDAO-scored protein (n = 2,789) |
| TNTome proteins removed | excludes the ~1% overlap between sets |
| Expressed in U2OS (nTPM ≥ 1) | restricts to the cell type under study |
| Expressed in U2OS, TNTome removed | both of the above |
| Detected in U2OS proteome (Beck), TNTome removed | protein-level evidence instead of RNA |
| HPA plasma-membrane location | curated location annotation only |
| Plasma membrane + expressed + TNTome removed | strictest location + expression |
| HPA predicted membrane proteins | HPA protein-class annotation |
| HPA predicted membrane proteins, expressed in U2OS | class + expression |
| Not HPA predicted membrane proteins | complement set, as a negative control |

Every variant yields its own row of χ², Mann-Whitney p, Fisher OR, and Fisher p in `results/control_membrane_variants.tsv`, and the script prints the exact MDP p-values so a reader can verify that significance survives all restrictions. A composition report closes the section, quantifying how much of the scored set is "predicted membrane" vs "plasma-membrane location" vs merely "membrane" in the subcellular-location string — an honest audit of how specific the keyword-derived reference actually is. Section C of the same script separately formalizes the whole-proteome baseline (percentages 5.5 / 33.7 / 23.5 / 37.4, N = 20,317) into a chi-square plus a highly-disordered-only Fisher test, reusing the same statistics.

> [!TIP]
> The variant analysis re-parses the raw `.dat` files rather than reading `membrane_disorder_classified.tsv` from Part 1 — this decoupling means Part 2 depends only on the raw-output archive, not on Part 1 having been run in its entirety. When extending the variant list, add it to the `variants` list in section B and every statistic (χ², Mann-Whitney, Fisher) is computed for it automatically by the shared loop.

Sources: [05_controls.py](02_analyses/scripts/05_controls.py#L91-L119), [05_controls.py](02_analyses/scripts/05_controls.py#L121-L152), [SCRIPTS.md](SCRIPTS.md#L34-L35)

## Outputs, Provenance, and Reproducibility

The complete artifact surface of this comparison, with where each file sits:

| Artifact | Produced by | Content |
|---|---|---|
| `membrane_control/membrane_ids.tsv` | step1 | accession, gene, Ensembl, `in_cleaned` / `drop_olf` / `drop_ig` flags |
| `membrane_control/membrane.fasta`, `membrane_seq_lengths.tsv` | step2 | canonical sequences and lengths |
| `membrane_control/tntome_ppidr_by_predictor.tsv` | step3 | recomputed TNTome PPIDR and class under MDP / VSL2B / IUPred-L |
| `membrane_control/iupred_cache/`, `tntome_iupred_api.tsv`, `membrane_iupred.tsv` | step4 | cached IUPred2A API responses and per-protein API PPIDR |
| `membrane_control_comparison.tsv` / `.xlsx` | step5 | 4-class counts and percentages for both sets × three predictors, plus N row |
| `membrane_control_chisquare.tsv` | step5 | the four contingency-table tests |
| `membrane_disorder_classified.tsv` | step5 | per-membrane-protein PPIDR and classes, sorted by VSL2B |
| `figures/membrane_disorder_control.png` | step5 | Figure 2 of the paper (two panels) |
| `02_analyses/results/control_membrane_set_annotated.tsv` | 05_controls.py | per-protein annotation for variant filtering |
| `02_analyses/results/control_membrane_variants.tsv` | 05_controls.py | statistics for all ten variants |

Provenance is fully declared in `DATA_SOURCES.md`: the starting list is the Human Protein Atlas "cellular membrane" search export (2,805 genes, CC BY-SA 4.0, retrieved July 2026) stored as `atlas/atlas.tsv`; the membrane sequences come from UniProt (CC BY 4.0); the IUPred2A scores come from the ELTE REST API; and the per-residue RIDAO outputs for both sets live in the separate raw-output archive of the Zenodo record, which must be unpacked over the repository before steps 3 and 5 will run. The archive's own server test (17 December 2026, recorded in `SCRIPTS.md`) verified reproducibility of the network steps: `step1_parse_atlas.py` re-mapped 2,795 rows with one gene now resolving to a different accession, `step2_fetch_seqs.py` reproduced 2,794 of 2,795 sequences byte-identically (one, Q6IQ22, has since changed in UniProt), and `step4_iupred_score.py` returned identical per-residue output on a 3-protein probe. Steps 3 and 5 are covered by the offline harness in [Reproducibility Verification Harness](16-reproducibility-verification-harness), since they need no network.

Sources: [SCRIPTS.md](SCRIPTS.md#L27-L31), [SCRIPTS.md](SCRIPTS.md#L93-L96), [DATA_SOURCES.md](DATA_SOURCES.md#L20-L44), [README.md](README.md#L120-L124)

## Where to Go Next

This page sits inside the *Controls and Statistical Comparisons* group. The natural reading path is [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching) first (the other, abundance-matched control that uses the same four-class scheme), then [Sensitivity and Robustness Checks](12-sensitivity-and-robustness-checks) for how variant logic extends to the rest of the study, and finally [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions) to see how `02_analyses/scripts/common.py` locates Part 1's outputs — which is exactly the mechanism `05_controls.py` uses to reach the membrane RIDAO files across the part boundary.