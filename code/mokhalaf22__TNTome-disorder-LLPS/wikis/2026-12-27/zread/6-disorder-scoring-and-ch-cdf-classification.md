

This page explains the analytical heart of Part 1: how the raw, per-residue output of the RIDAO disorder predictor is converted into a per-protein summary — percentage of disordered residues (PPIDR), IDR architecture, a four-class disorder classification, and the CH-CDF plot coordinates — and how the highly disordered subset is then extracted for the phase-separation predictors. Two scripts carry this responsibility: `03_parse_ridao.py` (raw server output → `ridao_summary.tsv`) and `04_filter_fasta_by_disorder.py` (`ridao_summary.tsv` → `top_disordered.fasta` + `top_disordered_ids.txt`). Everything later in the pipeline that says "disorder" descends from the file these two scripts produce.

Sources: [SCRIPTS.md](SCRIPTS.md#L21-L22), [README.md](README.md#L110-L118)

## Where This Step Sits in the Pipeline

Steps 01 and 02 produce the protein accession list and the master FASTA. RIDAO itself is not run by code: the sequences were submitted by hand to `https://ridao.app` in MDP mode, which makes this a *(server)* step in the archive's terminology — a script reads what the server returned, rather than contacting the server. The raw job output lives in a **separate Zenodo archive** (the "raw-output archive"), unpacked over this folder, because per-residue prediction files are too bulky to redistribute inside the main repository. Step 03 parses that raw output offline; step 04 filters offline.

Sources: [README.md](README.md#L85-L91), [SCRIPTS.md](SCRIPTS.md#L7-L9), [DATA_SOURCES.md](DATA_SOURCES.md#L28-L35)

| Command | Role | Reads | Writes | Needs |
|---|---|---|---|---|
| `python3 03_parse_ridao.py ridao_manual/MDP_MODE ridao_summary.tsv` | Per-protein disorder summary: PPIDR, class, IDR architecture, CH-CDF | `ridao_manual/MDP_MODE/` (1,178 files) | `ridao_summary.tsv` | raw-output archive |
| `python3 04_filter_fasta_by_disorder.py ridao_summary.tsv sequences/tnt_proteins.fasta` | Selects the highly disordered proteins | `ridao_summary.tsv`, `sequences/tnt_proteins.fasta` | `top_disordered.fasta`, `top_disordered_ids.txt` | nothing more |

Sources: [SCRIPTS.md](SCRIPTS.md#L21-L22)

## The Raw RIDAO Job: What `ridao_manual/MDP_MODE` Contains

The parser is built around a specific on-disk contract. A RIDAO job folder holds one `.dat` file per protein with per-residue predictions, plus three reserved files: `seq.dat`, which maps internal RIDAO job IDs back to UniProt accessions; `results.tab`, a comma-separated table of pre-calculated per-protein summary statistics; and `fasta.dat`, the submitted sequences, which the parser deliberately skips. SCRIPTS.md records 1,178 files in the job folder; the stored summary that step 03 produces holds 1,177 protein rows, matching the size of the TNTome.

Sources: [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L7-L19), [SCRIPTS.md](SCRIPTS.md#L21), [01_protein_table/ridao_summary.tsv](01_protein_table/ridao_summary.tsv#L1-L3)

## Script 03 — Parsing Architecture

The script follows a three-stage loading pattern, then merges and sorts. First, `load_seq_mapping()` reads `seq.dat` into a `{job_id: uniprot_id}` dictionary, falling back to filenames as identifiers if the file is absent. Second, `load_results_tab()` reads `results.tab` (comma-separated, `skipinitialspace=True`), strips whitespace from headers, and renames server-specific columns to stable names: `SEQ_ID` → `Protein_ID`, `PER(MDP)` → `Percent_Disordered_MDP`, `RNK(MDP)` → `Rank_MDP`, `len(seq)` → `Length`. Third, every remaining `.dat` file is parsed individually into a metrics dictionary. The per-protein dictionaries become a DataFrame, are left-joined with the summary tab, sorted by descending disorder, and written as TSV.

```mermaid
flowchart TD
    A["RIDAO raw job folder ridao_manual/MDP_MODE"] --> B["seq.dat job_id to UniProt mapping"]
    A --> C["results.tab dCDF, dCH, Rank_MDP, PER, length"]
    A --> D["per-residue .dat files"]
    B --> E["load_seq_mapping"]
    C --> F["load_results_tab rename columns"]
    D --> G["parse_protein_dat_file per file"]
    G --> H["calculate_disorder_metrics_detailed threshold 0.5, IDR scan, class"]
    E --> H
    H --> I["merge with dCDF dCH Rank_MDP left join on Protein_ID"]
    F --> I
    I --> J["sort by Percent_Disordered descending"]
    J --> K["ridao_summary.tsv 1177 proteins x 20 columns"]
```

One defensive detail matters for reproduction: the script checks whether you passed the job wrapper folder instead of the folder that actually holds the `.dat` files, and aborts with a hint naming the `MDP_MODE` / `MDP-MODE` subfolder — the kind of path mistake that would otherwise surface as "zero files found".

Sources: [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L24-L47), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L52-L88), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L257-L260), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L313-L330)

## From Per-Residue Scores to Per-Protein Metrics

Each per-protein `.dat` file is whitespace-separated with a `#` comment header, and is read into twelve named columns: `resnum`, `aa`, `vlxt`, `vsl2b`, `vl3`, `iupred_short`, `iupred_long`, `pondrfit`, `fiterror`, `mdp`, `mdperror`, `anchor2`. The **MDP column — the Meta Disorder Predictor consensus — is the score of record**: every headline metric (mean, median, max, standard deviation, the disordered-residue mask) is computed from it, while VLXT and VSL2B means are retained only for cross-predictor comparison. A residue counts as disordered at the standard threshold of **0.5**, and the fraction of disordered residues becomes `Percent_Disordered`, i.e. PPIDR.

> [!TIP]
> The whitespace parsing uses `sep=r'\s+'` with an inline note that `delim_whitespace` was removed in pandas 2.2+. If you adapt this parser for a newer pandas environment, keep the raw-string regex form; older code snippets found in the wild will break on pandas ≥ 2.2.

The IDR detector then scans the disordered mask for contiguous runs, keeping stretches of **at least 4 residues**, and emits `N_IDRs`, `Longest_IDR_Length`, `Mean_IDR_Length`, `Total_IDR_Residues`, `IDR_Positions` (1-based `start-end` pairs joined by `;`), and `N_Long_IDRs` — runs of **30 residues or more**, which serve as the "has a long IDR" flag in later summaries.

Sources: [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L91-L137), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L109-L112), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L139-L166), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L168-L215)

## The Four-Class Disorder Classification

The classification is a plain threshold ladder applied to `Percent_Disordered`, stored in the `Disorder_Classification` column. It is deliberately simple — no clustering, no percentiles — which is exactly what makes it reproducible byte-for-byte in the verification harness and easy to cross against other schemes later.

| Threshold on Percent_Disordered | Class | Verified usage |
|---|---|---|
| ≥ 50% | `Highly Disordered` | the class step 04 selects; 255 of 1,176 proteins (21.7%) in the paper |
| ≥ 30% | `Moderately Disordered` | counts printed at runtime |
| ≥ 10% | `Partially Disordered` | counts printed at runtime |
| < 10% | `Mostly Ordered` | the ordered extreme; ties handled later by step 23 of part 2 |

Note the boundary semantics: the ladder is inclusive on the lower edge of each class (`elif pct >= 50`, `elif pct >= 30`, `elif pct >= 10`), so a protein at exactly 50.0% is Highly Disordered. The paper's headline figure — 255 of 1,176 proteins (21.7%) highly disordered — rests on this exact rule.

Sources: [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L217-L229), [README.md](README.md#L12-L16)

## CH-CDF Coordinates: dCDF and dCH

The CH-CDF part of the page title refers to Uversky's charge-hydropathy/CDF analysis, whose per-protein outcome RIDAO reports as two coordinates in `results.tab`. The parser's docstring states it directly: the file contains "Percent disorder for each predictor, dCDF and dCH values (CH-CDF plot coordinates), Sequence length". Step 03 does **not** recompute these values — it merges the server's numbers onto its own DataFrame with a left join on `Protein_ID`, carrying `dCDF`, `dCH`, and `Rank_MDP` into the output. This is a deliberate division of labor: locally computed metrics (PPIDR, IDR architecture, class) live alongside server-computed coordinates in one row per protein, and the quadrant assignment is performed later, when `15_concordance_and_checks.py` crosses the disorder classes with the CH-CDF quadrants for Table 3.

Sources: [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L57-L63), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L316-L323), [01_protein_table/03_parse_ridao.py](01_protein_table/03_parse_ridao.py#L373-L377), [README.md](README.md#L146-L147)

The resulting `ridao_summary.tsv` has 20 columns in four coherent groups — worth internalizing, because five later scripts read this file by column name:

| Group | Columns | Origin |
|---|---|---|
| Identity & size | `Protein_ID`, `Length` | mapping + per-file parsing |
| MDP score statistics | `Mean/Median/Max/StdDev_Disorder_MDP`, `Mean_Disorder_VLXT`, `Mean_Disorder_VSL2B`, `N_Disordered_Residues`, `Percent_Disordered` | computed locally, MDP consensus |
| IDR architecture | `N_IDRs`, `Longest_IDR_Length`, `Mean_IDR_Length`, `Total_IDR_Residues`, `N_Long_IDRs`, `IDR_Positions` | computed locally, ≥4-residue runs |
| Classification & CH-CDF | `Disorder_Classification`, `dCDF`, `dCH`, `Rank_MDP` | local threshold ladder + merged from `results.tab` |

Sources: [01_protein_table/ridao_summary.tsv](01_protein_table/ridao_summary.tsv#L1-L3)

## Script 04 — Selecting the Highly Disordered Subset

Step 04 is a general-purpose filter, not a hard-coded one: it reads any summary TSV plus a master FASTA and emits the sequences and accessions of the selected proteins. Two filter modes exist, and they are mutually exclusive by precedence — if `--min_disorder` is given, `Percent_Disordered >= value` is applied; otherwise the default categorical filter `Disorder_Classification == 'Highly Disordered'` runs. The manuscript run used the default: the output files `top_disordered.fasta` and `top_disordered_ids.txt` are exactly the highly disordered set.

| Option | Default | Meaning |
|---|---|---|
| `tsv_file`, `fasta_file` (positional) | — | summary table and master FASTA to filter |
| `--category` | `Highly Disordered` | filter on `Disorder_Classification` |
| `--min_disorder` | none | alternative numeric filter on `Percent_Disordered` |
| `--out_fasta` | `top_disordered.fasta` | filtered sequences |
| `--out_ids` | `top_disordered_ids.txt` | sorted plain-text accession list |

Sources: [01_protein_table/04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L19-L32), [01_protein_table/04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L44-L52), [SCRIPTS.md](SCRIPTS.md#L22)

> [!TIP]
> The FASTA produced by step 02 carries UniProt-style headers such as `sp|P04406|G3P_HUMAN`. The filter therefore splits each record's ID on `|` and matches against the accession in position 1 — not the full header. When adapting the script to another protein set, either keep UniProt-style headers or relax that split, or the filter will silently match zero records.

The script also handles the ID-column naming variation defensively (`Protein_ID` if present, otherwise `UniProt_ID`), exits with a clear error if nothing matches the filter, and ends by telling you what to run next: FuzDrop on the FASTA, D2P2 on the ID list.

Sources: [01_protein_table/04_filter_fasta_by_disorder.py](01_protein_table/04_filter_fasta_by_disorder.py#L54-L77)

## Downstream Consumers and Reading Path

`ridao_summary.tsv` is the most-read file of Part 1: step 05 ranks it to pick the 15 most disordered and 15 most ordered proteins, and step 11 merges it into the master integration table. The two filter outputs are the gate to the prediction servers: the ID list drives D2P2 queries, the FASTA drives the FuzDrop submissions. Beyond Part 1, the same parsing rules are re-applied by `02_analyses/scripts/04_parse_ridao_jobs.py` to the U2OS-control and repeat-run RIDAO jobs — "parses these two RIDAO jobs with the rules of part 1" — so any change to step 03's conventions propagates to the control analyses as well.

```mermaid
flowchart LR
    S["ridao_summary.tsv"] --> X["05_extract_extremes.py"]
    S --> M["11_build_master_table.py"]
    S --> F["04_filter_fasta_by_disorder.py"]
    F --> FA["top_disordered.fasta"]
    F --> ID["top_disordered_ids.txt"]
    FA --> FU["08_run_fuzdrop.py"]
    ID --> D2["06_run_d2p2.py"]
```

Sources: [README.md](README.md#L117-L124), [README.md](README.md#L141), [SCRIPTS.md](SCRIPTS.md#L23-L26)

If you arrived here from [Two-Part Numbered Pipeline Architecture](5-two-part-numbered-pipeline-architecture), the natural continuation is [D2P2 Consensus and Missing Recovery](7-d2p2-consensus-and-missing-recovery) — the consumer of `top_disordered_ids.txt` — followed by [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation) for the FASTA consumer; both eventually converge in [Master Integration Table Construction](9-master-integration-table-construction). The reuse of these parsing rules for the control sets is covered in [U2OS Control and Abundance Matching](10-u2os-control-and-abundance-matching).