

This page explains how the pipeline obtains **D2P2 consensus disorder predictions** for TNTome proteins and what happens when the consensus database cannot resolve a protein. D2P2 (`d2p2.pro`) is a database of pre-computed predictions from many disorder predictors, exposed through a simple GET API. Because it is a live third-party server, the pipeline pairs a resilient batch query script (`06_run_d2p2.py`) with a dedicated recovery script (`07_recover_d2p2_missing.py`) that retries *unresolvable proteins by sequence instead of accession*. Together they produce the `d2p2_summary.tsv` table consumed by the master integration table, and their complete raw output is preserved under `external_data/` for provenance.

## Pipeline Position and Design Rationale

D2P2 aggregates dozens of disorder predictors into a single per-residue **consensus score**: for each residue, the score is the number of predictors that called it disordered, so `score >= 5` means *at least five predictors agree*. The pipeline derives two headline metrics from this array — the percentage of consensus-disordered residues and the longest continuous disordered region — which later sit alongside the RIDAO/CH-CDF classification described in [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification).

The core architectural decision is a **two-stage fallback strategy**: Stage 1 queries by UniProt accession (fast, batchable); Stage 2 re-queries failures using the raw amino-acid sequence, because accessions can be obsolete, secondary, changed after D2P2's database build, or belong to isoform variants that the ID index never picked up. Both stages guard against a specific data-integrity hazard: an unanswered server request must never be recorded as "protein not in D2P2", since that would silently inflate the recovery queue and corrupt downstream coverage statistics.

```mermaid
flowchart TD
    A["top_disordered_ids.txt"] --> B["Stage 1: 06_run_d2p2.py<br/>batch GET /api/seqid?seqids=..."]
    B --> C{"Batch succeeded<br/>after 3 retries?"}
    C -->|"yes"| D["Parse consensus array<br/>score >= 5"]
    C -->|"no"| E["Log batch failure<br/>proteins marked Found=False"]
    D --> F["d2p2_output/d2p2_summary.tsv"]
    E --> F
    G["sequences/tnt_proteins.fasta"] --> H["Stage 2: 07_recover_d2p2_missing.py<br/>load Found_in_D2P2 == False"]
    F --> H
    H --> I["Query by SEQUENCE<br/>one protein at a time"]
    I --> J{"Assignment returned?"}
    J -->|"yes"| K["Richer parse:<br/>consranges + consensus + conflict"]
    J -->|"no"| L["Mark still missing"]
    K --> M["d2p2_recovery/<br/>d2p2_summary_updated.tsv + recovery report"]
    L --> M
```

Sources: [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L85-L133), [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L1-L17), [SCRIPTS.md](SCRIPTS.md#L24-L25), [SCRIPTS.md](SCRIPTS.md#L109-L110)

## Stage 1: Resilient Batch Queries with `06_run_d2p2.py`

The `D2P2Analyzer` class (declared at [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L29-L41)) queries `https://d2p2.pro/api/seqid` — the `https://` scheme is annotated in-code as a bug fix, since the server otherwise redirects `http` → `https`. Batches of 15 accessions are serialized into a JSON array, URL-encoded, and sent as a single GET: `?seqids=%5B...%5D`. This batching keeps the request count low (≈ 79 requests for 1,177 proteins) while staying under URL-length limits. Every response and failure is mirrored to a log file (`d2p2_analysis_log.txt`) alongside console logging.

The resilience stack is explicit and layered. On `Timeout`, `ConnectionError`, or any unexpected exception, the script sleeps `10 × attempt` seconds (10 s, 20 s, then 30 s) and retries up to three times; a batch that exhausts all retries is logged as failed and its proteins fall through to the missing list rather than crashing the run. A 5-second politeness delay between batches prevents server overload.

| Resilience mechanism | Configuration | Rationale |
|---|---|---|
| Batch size | 15 accessions per GET | Fewer requests than one-per-ID; stays under URL limits |
| Request timeout | 120 s | Consensus assembly on the server side can be slow |
| Retries per batch | 3, with 10 s → 20 s → 30 s backoff | Absorbs transient resets without hammering the server |
| Politeness delay | 5 s between batches | Prevents server overload |
| Scheme | `https://` (bug fix: server redirects http→https) | Avoids redirect round-trips |
| Pre-flight guard | `check_server()` before any write | See next section |

After all batches complete, `run_analysis` ([06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L135-L193)) appends every never-found protein with `NaN` metrics and `Found_in_D2P2=False`, sorts the table so found proteins with high disorder float to the top, and writes `d2p2_summary.tsv`. The metric extraction (`calculate_disorder_metrics`, [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L85-L133)) drills into `records[0][2]` — the assignment object — takes `assignment['disorder']['consensus']`, and scans the per-residue array once to compute both metrics:

| Output column (`d2p2_summary.tsv`) | Meaning |
|---|---|
| `UniProt_ID` | The queried accession |
| `Protein_Length` | Length of the consensus score array |
| `Consensus_Disorder_Pct` | % of residues where ≥ 5 predictors agree |
| `Longest_IDR_Length` | Longest run of consecutive residues with score ≥ 5 |
| `Found_in_D2P2` | `True` if an assignment was parsed, `False` otherwise |

Sources: [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L29-L41), [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L49-L83), [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L135-L193), [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L85-L133)

## The Fail-Fast Server Guard

Both scripts define an identical `check_server()` function that probes D2P2 with a known accession (`P06454`) before any work begins. If the probe fails, the script raises `SystemExit` with an explicit message: *"Nothing was written: an unanswered request would otherwise be recorded as 'protein not in D2P2'. Try again later."* ([06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L197-L205), [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L315-L323)).

This is the guard that `SCRIPTS.md` documents at the archive level: because the D2P2 server answered only intermittently during the recorded reproduction tests, *the D2P2 and ELM scripts test first whether their server answers, and stop with a message if it does not* ([SCRIPTS.md](SCRIPTS.md#L109-L110)). The design principle is that a **blank answer must be distinguishable from a definitive negative** — a distinction that matters because the recovery stage treats `Found_in_D2P2=False` as actionable.

> [!TIP]
> The `Found_in_D2P2=False` flag is downstream semantics, not just bookkeeping: it feeds the recovery queue in Stage 2 and the coverage percentages in the report. Failing fast on a dead server is what keeps "server down" from masquerading as "protein absent from D2P2" — a corruption that no post-hoc retry could cleanly repair.

Sources: [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L197-L205), [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L315-L323), [SCRIPTS.md](SCRIPTS.md#L109-L114)

## Stage 2: Sequence-Based Recovery with `07_recover_d2p2_missing.py`

The recovery script exists for a well-documented reason ([07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L1-L17)): proteins can be missing from the ID-keyed query because of **obsolete or secondary accessions**, **ID changes after the D2P2 database build**, or **isoform variants**. Its solution is to reuse the same API endpoint but pass the *amino-acid sequence itself* in the `seqids` parameter — D2P2 returns results keyed by the sequence, which the script matches back to its UniProt ID.

The workflow, driven by `main()` ([07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L326-L388)), is:

1. **Filter** — `load_missing_proteins` reads `d2p2_summary.tsv` and keeps rows with `Found_in_D2P2 == False`; if none exist the script exits cleanly with "No missing proteins".
2. **Map sequences** — `get_sequences` parses the FASTA with BioPython, extracting UniProt IDs from both `sp|P62861|NAME` and bare-header formats, and warns about missing proteins it cannot resolve to a sequence.
3. **Query by sequence** — `query_by_sequence` sends one sequence per request (30 s timeout, 2 s rate limit), rejects responses containing an `error` key, and extracts the assignment object from `value[0][2]`.
4. **Merge and report** — `update_summary` writes `d2p2_summary_updated.tsv` and `generate_report` writes `d2p2_recovery_report.txt` with original/recovery/final coverage, the list of recovered proteins, and a "STILL NOT FOUND (may need manual check)" list.

The recovery stage also parses the D2P2 assignment **more deeply** than Stage 1, exposing region-level and per-predictor structure that Stage 1 ignores ([07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L128-L186)):

| Assignment field | Recovery-stage metric | Stage-1 equivalent |
|---|---|---|
| `consranges` (consensus region list) | `n_consensus_disorder_regions`, `total_disordered_residues`, `percent_disordered` | — (array scan only) |
| `consensus` (per-residue scores) | `residues_high_consensus_disorder` (≥ 5), `mean_consensus_score` | `Consensus_Disorder_Pct`, `Longest_IDR_Length` |
| `disranges` (individual predictor regions) | `n_predictor_disorder_regions` | — |
| `conflict` (per-residue conflict scores) | `mean_conflict_score` | — |

The two stages contrast as follows:

| Dimension | Stage 1 (`06`) | Stage 2 (`07`) |
|---|---|---|
| Query key | UniProt accession | Amino-acid sequence |
| Query mode | Batched (15 per GET) | One protein per request |
| Retry logic | 3 attempts, 10/20/30 s backoff | Single attempt, guarded by pre-flight check |
| Rate limit | 5 s between batches | 2 s between proteins |
| Timeout | 120 s | 30 s |
| Parser depth | Consensus array only | Regions + consensus + conflict |
| API scheme | `https://` (bug-fixed) | `http://` (relies on redirect) |
| Outputs | `d2p2_summary.tsv`, analysis log | `d2p2_summary_updated.tsv`, recovery report |

```mermaid
flowchart LR
    subgraph Stage1["D2P2Analyzer (06)"]
        A1["load_protein_ids"] --> A2["fetch_d2p2_batch<br/>retries + backoff"]
        A2 --> A3["calculate_disorder_metrics"]
    end
    F1[("d2p2_output/<br/>d2p2_summary.tsv")] --- Stage1
    subgraph Stage2["D2P2Recovery (07)"]
        B1["load_missing_proteins"] --> B2["get_sequences<br/>FASTA header parsing"]
        B2 --> B3["query_by_sequence"]
        B3 --> B4["parse_d2p2_assignment"]
        B4 --> B5["update_summary<br/>+ generate_report"]
    end
    F1 --- Stage2
    F2[("d2p2_recovery/<br/>updated.tsv + report")] --- Stage2
    subgraph Downstream["11_build_master_table.py"]
        C1["rename columns<br/>D2P2_Disorder_Pct ..."]
        C2["merge on UniProt_ID"]
        C1 --> C2
    end
    F1 --- Downstream
```

Sources: [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L40-L85), [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L87-L126), [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L128-L186), [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L224-L251), [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L35)

## Stored Outcomes and Reproducibility

The preserved full-TNTome run (March 2026, under `external_data/d2p2_full_tntome_2026-03/`) tells the definitive story: of **1,177 proteins, 1,145 were found (97.3% coverage) and 32 were not found by accession; the sequence-based recovery attempted all 32 and recovered 0** ([recovery report](external_data/d2p2_full_tntome_2026-03/d2p2_recoverd/d2p2_recovery_report.txt#L5-L21)). The 32 still-missing accessions (e.g. `P0DPH8`, `P62861`, `Q8WX93`) are enumerated in the report for manual follow-up ([recovery report](external_data/d2p2_full_tntome_2026-03/d2p2_recoverd/d2p2_recovery_report.txt#L23-L58)), and the updated summary table is byte-for-byte consistent with the original ([d2p2_summary_updated.tsv](external_data/d2p2_full_tntome_2026-03/d2p2_recoverd/d2p2_summary_updated.tsv#L1-L10)).

The reproduction tests recorded in `SCRIPTS.md` explain *why* recovery failed rather than whether it works: on 17 December the script "runs; none recovered, as in the stored table (the sequence queries ended in connection errors on that day)", and on 18 December "the D2P2 server ... did not answer `07_recover_d2p2_missing.py`" — while Stage 1's three-protein test returned "values identical to the stored table" ([SCRIPTS.md](SCRIPTS.md#L97-L98), [SCRIPTS.md](SCRIPTS.md#L112-L114)). The D2P2 result tables are third-party derived data: per `DATA_SOURCES.md`, the archive's MIT license covers code only, and tables derived from D2P2 carry the source's attribution requirement ([DATA_SOURCES.md](DATA_SOURCES.md#L1-L7), [DATA_SOURCES.md](DATA_SOURCES.md#L28-L37)).

Downstream, two consumers depend on these artifacts: `11_build_master_table.py` reads `d2p2_output/d2p2_summary.tsv`, renames its columns to `D2P2_Disorder_Pct` / `D2P2_Longest_IDR` / `D2P2_Length` / `D2P2_Found`, and merges on `UniProt_ID` ([11_build_master_table.py](01_protein_table/11_build_master_table.py#L132-L139)) — the full mechanics are covered in [Master Integration Table Construction](9-master-integration-table-construction) — and `02_analyses/scripts/15_concordance_and_checks.py` reads the stored full-TNTome copy from `external_data/` ([SCRIPTS.md](SCRIPTS.md#L67)).

> [!TIP]
> Inspect `update_summary` closely: it looks up rows with `df[df['Protein_ID'] == protein_id]` ([07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L231-L243)), but the summary schema's ID column is `UniProt_ID`. Because the lookup matches nothing, a *successful* sequence recovery would still not propagate into `d2p2_summary_updated.tsv` — recovery outcomes should be read from `d2p2_recovery_report.txt`, and anyone adapting the pipeline (see [Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets)) should fix this column name before trusting the merged table.

Sources: [d2p2_recovery_report.txt](external_data/d2p2_full_tntome_2026-03/d2p2_recoverd/d2p2_recovery_report.txt#L5-L21), [d2p2_recovery_report.txt](external_data/d2p2_full_tntome_2026-03/d2p2_recoverd/d2p2_recovery_report.txt#L23-L58), [d2p2_summary_updated.tsv](external_data/d2p2_full_tntome_2026-03/d2p2_recoverd/d2p2_summary_updated.tsv#L1-L10), [SCRIPTS.md](SCRIPTS.md#L97-L98), [SCRIPTS.md](SCRIPTS.md#L112-L114), [DATA_SOURCES.md](DATA_SOURCES.md#L28-L37), [11_build_master_table.py](01_protein_table/11_build_master_table.py#L132-L139)

## Running the Two Scripts

Both commands run from inside `01_protein_table/` and require network access; the recorded archive commands are ([SCRIPTS.md](SCRIPTS.md#L24-L25)):

```bash
# Stage 1: consensus disorder of the highly disordered proteins
python3 06_run_d2p2.py top_disordered_ids.txt d2p2_output

# Stage 2: sequence-based recovery for proteins not found by accession
python3 07_recover_d2p2_missing.py d2p2_output/d2p2_summary.tsv sequences/tnt_proteins.fasta d2p2_recovery
```

| Argument (`06`) | Meaning |
|---|---|
| `<protein_ids_file>` | One UniProt accession per line (e.g. `top_disordered_ids.txt`) |
| `<output_directory>` | Destination for `d2p2_summary.tsv` and the analysis log |

| Argument (`07`) | Meaning |
|---|---|
| `<d2p2_summary.tsv>` | Stage 1 output; supplies the missing-protein list |
| `<fasta_file>` | Sequences for the missing proteins (`sequences/tnt_proteins.fasta`) |
| `<output_dir>` | Destination for `d2p2_summary_updated.tsv` and `d2p2_recovery_report.txt` |

| Symptom | Script behavior | Correct response |
|---|---|---|
| D2P2 server down | `SystemExit` before any file is written | Retry later; no partial state to clean up |
| Batch fails 3× during Stage 1 | Batch logged as failed; proteins appended as `Found_in_D2P2=False` | Re-run Stage 1 (idempotent full rewrite), then Stage 2 |
| Sequence query connection errors in Stage 2 | Proteins listed under "STILL NOT FOUND" in the report | Consult the report; manual check of the accessions |
| No missing proteins found | Clean exit with "No missing proteins!" | Nothing to do |

Note the scope distinction: the archive's recorded pipeline command queries `top_disordered_ids.txt` (the highly disordered subset, stored locally in `d2p2_output/`), while the full 1,177-protein TNTome run is preserved under `external_data/d2p2_full_tntome_2026-03/` — the script itself accepts any ID list, so the same two commands scale to whichever protein set you supply ([SCRIPTS.md](SCRIPTS.md#L24-L25), [d2p2_summary.tsv](external_data/d2p2_full_tntome_2026-03/d2p2_output_r/d2p2_summary.tsv#L1-L10)).

Sources: [SCRIPTS.md](SCRIPTS.md#L24-L25), [06_run_d2p2.py](01_protein_table/06_run_d2p2.py#L208-L220), [07_recover_d2p2_missing.py](01_protein_table/07_recover_d2p2_missing.py#L326-L388), [SCRIPTS.md](SCRIPTS.md#L67)

## Where to Go Next

The consensus scores produced here complement — not replace — the RIDAO-based CH-CDF classification detailed in [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification). To see how `D2P2_Disorder_Pct` and `D2P2_Found` are joined with FuzDrop, STRING and proteomics columns into one row per protein, continue with [Master Integration Table Construction](9-master-integration-table-construction); for how the stored tables are validated against live servers — including the D2P2 answer-only-intermittently caveat — see [Reproducibility Verification Harness](16-reproducibility-verification-harness), and for the licensing obligations attached to the derived D2P2 tables see [Data Provenance and Licensing](18-data-provenance-and-licensing).
