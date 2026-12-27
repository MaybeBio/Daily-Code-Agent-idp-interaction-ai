

This page documents the control arm of the study: how the archive builds a disorder reference set from the rest of the U2OS proteome, and how it neutralizes the abundance confound that would otherwise distort every TNTome-versus-background comparison. Three scripts carry the workflow — `01_u2os_control_fetch.py` (control construction), `04_parse_ridao_jobs.py` (control disorder scoring), and `06_u2os_control_analysis.py` (unmatched and abundance-matched statistics, Table 2 of the paper) — with `19_fetch_control_locations.py` supplying the location annotations consumed by the downstream location comparison. The methodological crux is that every comparison is computed twice: unmatched, and matched on whole-cell protein copy number.

Sources: [01_u2os_control_fetch.py](02_analyses/scripts/01_u2os_control_fetch.py#L1-L13), [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L1-L16)

## Why the TNTome Needs a Cell-Line Control

The TNTome itself provides no baseline: asking "are tunneling-nanotube proteins unusually disordered?" requires a background drawn from the same cellular context. The archive uses the U2OS whole-cell proteome quantified by Beck et al. 2011 (Mol Syst Biol 7:549, supplementary Table S2, sheet "Copies per cell") as that background, defining the control as **proteins quantified in U2OS that are absent from the TNTome**. Because the same script also records copies per cell for every protein, the control doubles as the abundance reference that enables matched statistics — this is why its docstring calls it "the reference of Tables 2 and 5 of the paper."

```mermaid
flowchart TB
    Q["Is the TNTome unusually disordered?"] --> U["Unmatched comparison:<br/>all TNTome vs all control"]
    Q --> A["Abundance confound:<br/>TNTome median 138,071 copies/cell<br/>control median 1,714 copies/cell"]
    A --> S["Abundance strata =<br/>deciles of TNTome copy numbers"]
    U --> R1["Unmatched verdict:<br/>HD odds ratio 0.87, p = 0.067<br/>TNTome looks LESS disordered"]
    S --> E1["Cochran-Mantel-Haenszel<br/>OR 1.51, p = 2.0e-04"]
    S --> E2["van Elteren stratified ranks<br/>z = 1.99, p = 0.047"]
    S --> E3["5,000 control resamples with<br/>the TNTome abundance profile:<br/>HD 20.9% vs 14.2%"]
    E1 --> R2["Matched verdict:<br/>TNTome IS more disordered"]
    E2 --> R2
    E3 --> R2
```

The confound is not hypothetical. Across all 7,261 quantified U2OS proteins, disorder correlates negatively with abundance (Spearman rho = −0.128, p = 9.0e−28), the highly disordered share falls from 27.9% in the least abundant decile to 14.9% in the most abundant, and the TNTome's share of each abundance decile climbs from 2.2% to 80.2%. A naive comparison would therefore partly measure abundance, not biology.

Sources: [01_u2os_control_fetch.py](02_analyses/scripts/01_u2os_control_fetch.py#L1-L13), [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L58-L60), [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L8-L12)

## Control Set Construction: `01_u2os_control_fetch.py`

The script runs three steps. **Step 1** loads the Beck et al. workbook with `xlrd` from `external_data/beck_2011_u2os_proteome/extracted/msb201182-s2.xls` (guarded by the `need()` preflight from `common.py`, which stops with a clear message before writing anything if the download is missing), parses the "Copies per cell" sheet, and normalizes raw copy strings — the `copies()` helper strips thousands separators and leading `<`/`>` detection-limit markers. It then flags each row with `in_TNTome` by membership in the master integration table and writes both the full copy-number table and the control accession list.

**Step 2** fetches current UniProt sequences for the control in chunks of 100 accessions joined into OR-queries against the REST API, with five retries per chunk and exponential backoff, writing `u2os_control_beck2011.fasta`; accessions no longer resolvable in UniProt are reported to `u2os_control_not_in_current_uniprot.txt`. **Step 3** is opt-in (`--iupred`): it scores every control accession with IUPred2A-long through the ELTE REST API into `results/iupred_cache_u2os`, but the docstring marks it as *superseded* — the RIDAO run of the control already contains IUPred-long as one of its predictors, so this cache survives only as a cross-check.

| Artifact | Produced by | Consumed by |
|---|---|---|
| `results/beck2011_copies_per_cell.tsv` | Step 1 (all Beck rows + `in_TNTome` flag) | `06_u2os_control_analysis.py`, `02_build_protein_table.py`, `15_concordance_and_checks.py` |
| `server_inputs/u2os_control_accessions.txt` | Step 1 (control accessions) | RIDAO upload preparation, `07_fuzdrop_control.py` |
| `server_inputs/u2os_control_beck2011.fasta` | Step 2 (chunked UniProt fetch) | RIDAO job submission, `03_make_server_inputs.py` |
| `server_inputs/u2os_control_not_in_current_uniprot.txt` | Step 2 (missing accessions) | provenance audit |
| `results/iupred_cache_u2os/` | Step 3, `--iupred` only | cross-check of the RIDAO run in `04_parse_ridao_jobs.py` |

Sources: [01_u2os_control_fetch.py](02_analyses/scripts/01_u2os_control_fetch.py#L19-L44), [01_u2os_control_fetch.py](02_analyses/scripts/01_u2os_control_fetch.py#L46-L70), [01_u2os_control_fetch.py](02_analyses/scripts/01_u2os_control_fetch.py#L72-L124), [DATA_SOURCES.md](DATA_SOURCES.md#L44-L58)

> [!TIP]
> The archived server-test log verifies that re-running `01_u2os_control_fetch.py` against live UniProt reproduced **all 4 output files identically for all 6,182 control proteins** — the control set is byte-stable against upstream database drift, which is a prerequisite for the reproduction harness's no-network reruns of the downstream analysis.

## Scoring the Control with the TNTome Pipeline: `04_parse_ridao_jobs.py`

Methodological comparability requires that the control be scored *exactly* like the TNTome, so `04_parse_ridao_jobs.py` reuses the parse rules of Part 1's `03_parse_ridao.py`: PPIDR is the percentage of residues with disorder score ≥ 0.5, disordered regions are runs of MDP ≥ 0.5 at least 4 residues long, and CH-CDF quadrants derive from the signs of dCDF and dCH. The script auto-discovers RIDAO job folders by locating `job.dat` files with an `MDP-MODE` subdirectory, then parses the December 2026 job named `u2os_control` (the 6,182 control sequences) alongside the `remaining` job (771 TNTome proteins re-submitted as a repeatability check). Per protein it extracts PPIDR for all seven predictors (VLXT, VSL2B, VL3, IUPred_S, IUPred_L, PONDR_FIT, MDP consensus), IDR counts and longest-IDR length, and merges the RIDAO summary columns before assigning the four disorder classes and CH-CDF quadrants.

Crucially, the parser validates itself: it compares the locally computed PPIDR against RIDAO's own summary column (`PER(MDP)`) and reports how many proteins agree to within 0.01 and how many class assignments would change. The result lands in `results/u2os_control_ridao.tsv` — 6,182 proteins with the identical schema used for the TNTome, which is what lets `06_u2os_control_analysis.py` concatenate both sets into one frame and treat `set` as the only group label.

Sources: [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L1-L11), [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L39-L58), [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L61-L73)

## The Abundance Confound in Numbers

The headline figures make the confound concrete. Of the 1,176 TNTome proteins with RIDAO scores, 1,079 are quantified in whole U2OS cells by Beck et al.; the control contributes 6,182 scored proteins of the 6,229 quantified-but-not-TNTome rows in the copy-number table. The two sets differ dramatically in physical scale: median length 349 vs 505 residues, and median abundance 138,071 vs 1,714 copies per cell — an 80-fold abundance gap. The stratification table then exposes the sampling asymmetry the matching must handle: stratum 1 (least abundant TNTome decile) contains 4,749 control proteins, while stratum 10 contains only 2.

| Stratum | n TNTome | n control | median copies TNTome | median copies control | % HD TNTome | % HD control |
|---|---|---|---|---|---|---|
| 1 (least abundant) | 108 | 4,749 | 4,205 | 718 | 25.9 | 25.9 |
| 4 | 108 | 154 | 67,672 | 67,138 | 25.9 | 11.7 |
| 7 | 108 | 30 | 272,756 | 264,372 | 21.3 | 10.0 |
| 10 (most abundant) | 108 | 2 | 2,411,759 | 8,462,956 | 8.3 | 0.0 |

Within strata the pattern inverts: the TNTome's highly disordered share is equal or higher in every populated stratum, whereas the pooled (unmatched) control share of 24.2% *exceeds* the TNTome's 21.7%. This is the classic composition artifact that the matching machinery exists to remove.

Sources: [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L1-L17), [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L58-L60)

## Matching Mechanics: Three Independent Estimators

**Strata construction** ([06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L74-L81)) bins every quantified protein (TNTome ∪ control) into deciles of the copy-number distribution *of the TNTome proteins*, with the outer edges pinned to ±∞ so no protein falls outside. The rationale is explicit in the docstring: the strata must be defined by the TNTome's abundance profile so that resampling the control "with the TNTome's abundance profile" is well-defined. Stratum membership per protein is persisted to `u2os_control_strata_membership.tsv`, which becomes a reusable asset for downstream scripts. A parallel `len_bin` (length tertiles) supports the second matching axis.

Three estimators then operate over these strata, each answering a slightly different question:

| Instrument | Code | What it tests | Protection |
|---|---|---|---|
| Cochran-Mantel-Haenszel | `cmh()` | Stratified odds ratio for being highly disordered (PPIDR ≥ 50%) or mostly ordered (< 10%), with continuity correction | Averaging within-stratum effects; immune to between-stratum composition |
| van Elteren test | `van_elteren()` | Stratified Wilcoxon rank-sum on raw PPIDR, stratum weights 1/(n+1), tie-corrected variance | Distribution-level shift without dichotomizing |
| Bootstrap resampling | `matched()` | 5,000 control resamples drawn per stratum at the TNTome's stratum sizes (seed 5), yielding matched HD/MO percentages, mean and median PPIDR with 2.5–97.5 percentile intervals | Effect size under an explicitly abundance-matched counterfactual |

Sources: [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L74-L81), [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L82-L97), [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L98-L113), [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L114-L122)

> [!TIP]
> The `matched()` estimator pools control PPIDR values per stratum and draws **with replacement** at the TNTome's per-stratum counts — this is what makes near-empty high strata survivable (stratum 10 holds 2 controls), but it is also why the sensitivity suite includes a "strata with ≥ 20 control proteins" variant: the pooled bootstrap is only trustworthy where the control pool is non-trivial.

Every analysis is then run twice: once stratified on abundance alone (`stratum`), once on the joint `stratum × len_bin` cells ("matched on abundance and length"), the latter addressing the 349-vs-505 residue length gap. All of this runs per predictor across the seven RIDAO columns, not just the MDP consensus, with results in `u2os_control_by_predictor.tsv`.

Sources: [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L134-L156), [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L173-L175)

## What the Matched Analysis Finds

The unmatched-versus-matched contrast is the intellectual payload of this page. Unmatched, the TNTome appears *less* disordered than the control (HD odds ratio 0.87, Fisher p = 0.067; mostly ordered 37.7% vs 27.8%). After abundance matching, the sign reverses decisively:

| Comparison (MDP consensus) | n TNTome | n control | % HD TNTome | % HD control | Test | p |
|---|---|---|---|---|---|---|
| All TNTome vs control, unmatched | 1,176 | 6,182 | 21.7 | 24.2 | Fisher exact OR 0.87 | 0.067 |
| Quantified TNTome vs control, unmatched | 1,079 | 6,182 | 20.9 | 24.2 | Fisher exact OR 0.83 | 0.018 |
| TNTome vs whole quantified proteome, unmatched | 1,176 | 7,261 | 21.7 | 23.7 | Fisher exact OR 0.89 | 0.138 |
| **TNTome vs abundance-matched control** | 1,079 | 6,182 | **20.9** | **14.2 (12.1–16.3)** | CMH OR **1.51** | **2.0e−04** |

The matched result is corroborated from three directions: not a single one of the 5,000 resamples reached the TNTome's 20.9% HD share (resampling p = 0.0000); the van Elteren stratified rank test gives z = 1.99, p = 0.047 (positive z = TNTome more disordered); and adding length to the matching strengthens rather than erodes the effect (CMH OR 1.55, p = 8.6e−05). Across all seven predictors the abundance-stratified HD odds ratio exceeds 1 (range 1.31 for VSL2B to 1.77 for IUPred_S), so the conclusion is not an artifact of the MDP consensus. The CH-CDF quadrant analysis agrees — the stratified odds ratio for the disordered quadrant is 1.60 (p = 1e−04) — while the raw IDR≥30 comparison favors the control (69.0% vs 52.6%) simply because control proteins are longer (median 505 vs 349 residues); stratified on abundance the OR is 1.08 (p = 0.43), i.e., no TNTome excess in long-IDR *rate* once composition is held fixed.

Sources: [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L19-L34), [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L62-L74), [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L49-L56)

> [!TIP]
> The OR reversal (0.87 unmatched → 1.51 matched) is a textbook Simpson's-pattern artifact, and it is the reason this page exists as its own documentation unit: any consumer comparing the TNTome to a proteome background **must** use the matched columns of `u2os_control_comparisons.tsv`, not the unmatched ones, or the conclusion inverts.

## Sensitivity Design

Because abundance matching involves analyst choices (number of strata, resampling scheme, HD threshold), `06_u2os_control_analysis.py` closes with a six-family sensitivity sweep written to `u2os_control_sensitivity.tsv`. The variants and their CMH odds ratios (HD, MDP):

| Variant | What it varies | OR | p |
|---|---|---|---|
| Strata with ≥ 20 control proteins (1–7) | Drops sparse high strata from stratification | 1.52 | 2e−04 |
| Common abundance range only (≥ 500 copies), 20 finer strata | Trims control below the least abundant TNTome protein | 1.53 | 1e−04 |
| Caliper matching (±0.1 log10 copies per TNTome protein) | Individual pairing instead of strata | 21.97% vs 16.40% | 0.0000 (resampling) |
| Drop ribosomal + mitochondrial TNTome proteins | Removes translation-dominated bulk | 1.72 | < 1e−04 |
| Drop proteins not detected in all 12 preparations | Restricts to most confidently quantified | 2.56 | < 1e−04 |
| HD thresholds 30/40/60/70% instead of 50% | Varies the dichotomization | 1.20 / 1.33 / 1.68 / 1.71 | 0.052 / 0.005 / <1e−04 / 1e−04 |

The result is directionally stable across every variant and *strengthens* when analysis is restricted to high-confidence quantification. The only softened case is the loosest threshold (PPIDR ≥ 30%, OR 1.20, p = 0.052), which is expected: partial-disorder classes are the noisiest dichotomies.

Sources: [06_u2os_control_analysis.py](02_analyses/scripts/06_u2os_control_analysis.py#L177-L223), [u2os_control_report.txt](02_analyses/results/u2os_control_report.txt#L36-L47)

## Downstream Consumers of the Strata

The stratum membership table is deliberately written as a shared artifact. `07_fuzdrop_control.py` (mode `make`) reads `u2os_control_strata_membership.tsv` and builds a stratified FuzDrop sample of the control: every control protein in the sparse strata 4–10, 200 at random from strata 2–3, and 400 from stratum 1, recording the sampling fractions in `fuzdrop_u2os_control_sample_design.tsv` so that both a within-stratum matched comparison and a weighted whole-control estimate are possible; 30 previously scored TNTome proteins are appended (shuffled, with the sample) as a FuzDrop repeatability check. The FuzDrop submission mechanics themselves are covered in [FuzDrop Selenium Browser Automation](8-fuzdrop-selenium-browser-automation).

Separately, `19_fetch_control_locations.py` downloads the curated UniProt subcellular-location text for all 6,182 scored control proteins (100-accession OR-query chunks, four retries, fields `accession,reviewed,gene_primary,length,cc_subcellular_location`) into `external_data/uniprot_location_u2os_control_2026-12/`, enabling like-for-like location-stratified comparisons between TNTome and control in the location/role tables.

Sources: [07_fuzdrop_control.py](02_analyses/scripts/07_fuzdrop_control.py#L2-L15), [07_fuzdrop_control.py](02_analyses/scripts/07_fuzdrop_control.py#L28-L45), [19_fetch_control_locations.py](02_analyses/scripts/19_fetch_control_locations.py#L1-L7), [19_fetch_control_locations.py](02_analyses/scripts/19_fetch_control_locations.py#L9-L27)

## Reproducing This Control

Reproduction has three prerequisites. First, the Beck et al. S2 workbook is *not* included in the archive (CC BY-NC-SA 3.0 redistribution) and must be downloaded to `external_data/beck_2011_u2os_proteome/extracted/` per [Repository Layout and Data Sources](3-repository-layout-and-data-sources); the `need()` guard fails fast with the exact instruction if it is absent. Second, the per-residue RIDAO output for the control lives in the separate raw-output archive (unpacked over `02_analyses/RIDAO/`), which `04_parse_ridao_jobs.py` also guards. Third, the first fetch requires network for UniProt; the December 2026 server test confirmed all four `01_u2os_control_fetch.py` outputs reproduce identically against the live API. Everything downstream — `06_u2os_control_analysis.py` needs "nothing more" — is no-network and is therefore exercised automatically by `check_reproduction.py`, which reruns every offline script and diffs against stored outputs; see [Reproducibility Verification Harness](16-reproducibility-verification-harness). Licensing attribution for the Beck-derived tables is documented in [Data Provenance and Licensing](18-data-provenance-and-licensing).

Sources: [01_u2os_control_fetch.py](02_analyses/scripts/01_u2os_control_fetch.py#L19-L20), [DATA_SOURCES.md](DATA_SOURCES.md#L44-L58), [04_parse_ridao_jobs.py](02_analyses/scripts/04_parse_ridao_jobs.py#L16-L17), [SCRIPTS.md](SCRIPTS.md#L1-L8)

## Where to Go Next

The U2OS control is the first of three control arms. Continue to [Membrane Reference Set Comparison](11-membrane-reference-set-comparison) for the second background (a membrane-protein reference set tested against the TNTome's class distribution), then to [Sensitivity and Robustness Checks](12-sensitivity-and-robustness-checks) for the pLLPS-level sensitivity analyses that complement the abundance-matched sweep documented here. For the shared infrastructure this page leans on — path resolution, the four-class `classify()` function, and `need()` preflight — see [Shared Utilities and Path Conventions](17-shared-utilities-and-path-conventions); for the master integration table that supplies TNTome membership, see [Master Integration Table Construction](9-master-integration-table-construction).
