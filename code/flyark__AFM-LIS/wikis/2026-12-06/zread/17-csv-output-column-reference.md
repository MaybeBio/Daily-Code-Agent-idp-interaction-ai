

Every `lis.py` run ends with a single flat CSV file — the canonical, machine-readable record of your entire analysis. This page is the authoritative field guide to that file: what each of its 44 columns means, where each value comes from in the code, how missing values are represented, and how to parse the file safely. A basic grasp of PAE (Predicted Aligned Error) and the contact-map concepts covered in [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math) will help, but each column is explained from first principles here.

Sources: [lis.py](lis.py#L65-L72), [lis.py](lis.py#L2-L9)

## The CSV at a Glance

The output file is named `<input-basename>_lis_analysis.csv` by default (e.g. `dimer_A_B_lis_analysis.csv` for an input folder called `dimer_A_B`), unless you override it with `--output`/`-o` and `--output-dir`/`-d`. Each row describes **one chain pair of one predicted model** — for a two-chain complex you get one row per model; for a five-chain complex you get ten rows per model (every unordered chain pair, symmetrized). Failed models produce no rows at all; their errors are reported on stderr and the batch continues.

Sources: [lis.py](lis.py#L2866-L2873), [lis.py](lis.py#L2104-L2110), [lis.py](lis.py#L2717-L2770), [tests/test_local_af3.py](tests/test_local_af3.py#L54-L63)

The 44 columns follow a fixed order declared in the `CSV_HEADER` constant at the top of `lis.py`. The table below groups them into six families; the sections that follow document each family in detail.

| Column group | Columns | Purpose |
|---|---|---|
| Identity & provenance | `name`, `rank`, `model`, `chain_i`, `chain_j`, `structure_file` | Locate the row in your input data |
| Headline scores | `iLIS`, `iLIA`, `iLISA`, `ipSAE`, `actifpTM` | The recommended ranking metrics |
| Raw LIS family | `LIS`, `cLIS`, `LIA`, `cLIA`, `ipTM` | Uncorrected PAE statistics and per-pair ipTM |
| Confidence & interface residues | `pLDDT_i/j`, `pLDDT`, `pTM`, `LIR_i/j`, `cLIR_i/j`, `LIpLDDT_i/j`, `LIpLDDT`, `cLIpLDDT_i/j`, `cLIpLDDT`, `len_i/j` | Per-chain and interface confidence |
| Docking-quality estimates | `pDockQ`, `LIpDockQ`, `pDockQ2_i/j`, `pDockQ2`, `LIpDockQ2_i/j`, `LIpDockQ2` | Literature dockq-style scores |
| Interface residue indices | `LIR_indices_i/j`, `cLIR_indices_i/j` | Exact residue lists for visualization |

Sources: [lis.py](lis.py#L65-L72)

**How a row is born.** `analyze_single_model` computes every metric for a model into one *pair dictionary* per chain pair; `format_row` then flattens that dictionary into one comma-joined line, which the pipeline appends to the CSV immediately. After all models finish, the whole file is re-sorted by `name`, then `rank`.

```mermaid
flowchart LR
    A["Structure + PAE + confidence JSON<br/>(one model)"] --> B["analyze_single_model<br/>(per chain-pair dict)"]
    B --> C["pDockQ / pDockQ2 helpers<br/>(interface refinements)"]
    B --> D["format_row<br/>(dict → 44 strings)"]
    C --> D
    D --> E["append row to CSV"]
    E --> F["_sort_csv<br/>(by name, then rank)"]
```

The diagram's prerequisite idea: nothing is averaged across models — the pipeline processes each model independently and appends rows one model at a time, so the CSV is a complete record even if a later model crashes.

Sources: [lis.py](lis.py#L2601-L2664), [lis.py](lis.py#L2946-L2962), [lis.py](lis.py#L2785-L2802)

## Row Anatomy: Identity and Provenance Columns

The first five columns (and the last one) answer "which prediction, which chains, which file." The `name` and `rank` pair is structurally important: the pipeline uses `(name, rank)` as the resume key when you re-run with skip-existing enabled, and the final sort orders rows by these two columns (rank digits are zero-padded during sorting so `rank_2` sorts after `rank_10`).

| Column | Format | Meaning |
|---|---|---|
| `name` | string | Identifier of the prediction/model record |
| `rank` | string | Ranked index of the model within the prediction job |
| `model` | string or empty | Model number extracted from the structure filename via the patterns `model_N`, `sample_N`, or `model_idx_N`; empty if none match |
| `chain_i` / `chain_j` | string | The two chain IDs of this pair (e.g. `A`, `B`), taken from the structure or AF3's `token_chain_ids` |
| `structure_file` (col 44) | string | The structure-file reference carried through the model tuple, so every score row traces back to its input file |

Sources: [lis.py](lis.py#L2875-L2888), [lis.py](lis.py#L2785-L2802), [lis.py](lis.py#L2476-L2487), [lis.py](lis.py#L2111-L2141), [lis.py](lis.py#L2630-L2663)

Note the header's asymmetry: identity columns sit at the far left, but `structure_file` is deliberately placed in the *last* column (44). Keeping traceability data at the end means the score columns never shift position if provenance handling changes — a small forward-compatibility courtesy to anyone parsing the file positionally.

Sources: [lis.py](lis.py#L65-L72), [lis.py](lis.py#L2662)

## Headline Interface Scores (Columns 6–10)

These five columns are the metrics the toolkit is designed around, and the ones you should sort by first. `iLIS` and `iLIA` are geometric-mean combinations of the raw PAE statistics documented in the next section; `iLISA` multiplies the two; `ipSAE` and `actifpTM` are companion metrics from the literature computed directly from the PAE matrix. For the statistical reasoning behind these definitions, see [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean) and [Companion Metrics: ipSAE and actifpTM](8-companion-metrics-ipsae-and-actifptm).

| Column | Format | Definition |
|---|---|---|
| `iLIS` | `%.4f` | Geometric mean `sqrt(LIS × cLIS)` — PAE confidence with contact filtering folded in |
| `iLIA` | `%.1f` | Geometric mean `sqrt(LIA × cLIA)` — the *area* (cell-count) analog of iLIS |
| `iLISA` | `%.1f` | `iLIS × iLIA` — combined confidence-and-area product |
| `ipSAE` | `%.4f` | ipSAE (Dunbrack-style): max per-residue TM-score transform of the PAE block, computed in both directions and taking the maximum, with a **hardcoded PAE cutoff of 10** |
| `actifpTM` | `%.4f` | Approximate actifpTM (Varga & Ovchinnikov 2025): TM-transformed PAE weighted by binary Cβ contacts, `d0` derived from full complex length, max over interface residues and both directions; falls back to `0` |

Sources: [lis.py](lis.py#L2300-L2302), [lis.py](lis.py#L2332-L2335), [lis.py](lis.py#L2421-L2423), [lis.py](lis.py#L2320-L2324), [lis.py](lis.py#L1984-L2002), [lis.py](lis.py#L2326-L2330), [lis.py](lis.py#L2059-L2087), [lis.py](lis.py#L2632-L2633)

The geometric-mean construction is why `iLIS` is the recommended single glanceable number: it can only be high when *both* the unfiltered PAE signal (`LIS`) and the physically-contacting signal (`cLIS`) are high. The end-to-end regression tests assert exactly this property — a well-formed dimer fixture must produce rows with `iLIS > 0`.

Sources: [lis.py](lis.py#L2421-L2423), [tests/test_local_af3.py](tests/test_local_af3.py#L60-L63)

> [!TIP]
> `ipSAE` uses a **fixed internal PAE cutoff of 10**, and `pDockQ2` (below) uses a **fixed Cα contact cutoff of 8 Å** — neither responds to `--pae-cutoff` or `--cb-cutoff`. Their fitted sigmoid constants are only valid for the exact interface definitions they were calibrated against, so the CLI flags deliberately do not touch them.

## The Raw LIS Family and ipTM (Columns 11–15)

These columns expose the uncorrected statistics before geometric-mean combination. Understanding them demystifies the headline scores: `LIS` is the mean of the transformed PAE (`1 − PAE/cutoff`) over all cells with `PAE ≤ cutoff` in the i→j direction — note that a cell *exactly at* the cutoff scores 0 but still counts in the denominator. `cLIS` applies the identical computation but restricted to cells where the two residues are also in physical contact (Cβ distance within `--cb-cutoff`, default 8 Å).

| Column | Format | Definition |
|---|---|---|
| `LIS` | `%.4f` | Mean transformed PAE over confident cells, direction i→j; `0.0` when no cells qualify |
| `cLIS` | `%.4f` | Same, restricted to contact-qualified cells |
| `LIA` | `%.1f` | Count of confident cells (`PAE ≤ cutoff`) **summed over both directions** (i→j plus j→i) |
| `cLIA` | `%.1f` | Contact-filtered cell count, both directions summed |
| `ipTM` | `%.4f` | Per-pair interface pTM from the platform's chain-pair ipTM matrix (AF3 `chain_pair_iptm`, Chai-1 `per_chain_pair_iptm`, ESMFold2 `pair_chains_iptm`, OpenFold3 dict keys); falls back to the global `ipTM` scalar, and for 3+-chain complexes without a matrix, to a PAE-derived estimate |

Sources: [lis.py](lis.py#L2202-L2234), [lis.py](lis.py#L2300-L2301), [lis.py](lis.py#L2251-L2264), [lis.py](lis.py#L2332-L2333), [lis.py](lis.py#L2304-L2318), [lis.py](lis.py#L1259-L1282), [lis.py](lis.py#L2176-L2185)

The directionality subtlety matters: PAE matrices are asymmetric, so `LIS` for pair (A,B) is computed from the A-rows/B-columns block. When both directions are analyzed (the pipeline always computes i→j and j→i), the two are merged into a single symmetrized row per unordered pair — interface residue sets are unioned across directions, while scalar metrics come from the canonical i<j direction. `ipTM` is the one column in this family that is *never empty*: even with no per-pair matrix available, it degrades to the global scalar (or 0).

Sources: [lis.py](lis.py#L2202-L2215), [lis.py](lis.py#L2395-L2430), [lis.py](lis.py#L2304-L2318)

## Confidence and Interface-Residue Columns (Columns 16–29, 38–39)

This family answers "how well-resolved is the interface, residue by residue." The naming convention repeats throughout: a **`_i`/`_j` suffix** means the value belongs to chain_i's or chain_j's side of the pair, and the **bare name** is a pair-level aggregate. All pLDDT-style values come from B-factors in the structure file (which AlphaFold-family outputs store pLDDT in), averaged over the relevant residue set; empty strings appear where a value is genuinely not computable.

| Column | Format | Meaning |
|---|---|---|
| `pLDDT_i` / `pLDDT_j` | `%.1f` or empty | Whole-chain mean pLDDT per chain; falls back to the confidence JSON's global pLDDT if structure B-factors are unavailable |
| `pLDDT` (col 18) | `%.1f` or empty | Pair-level pLDDT: length-weighted mean of the two chains |
| `pTM` (col 19) | `%.3f` or empty | Global predicted TM score from the confidence JSON; empty when the platform doesn't report it (AlphaPulldown recovers it algebraically from the ranking composite) |
| `LIR_i` / `LIR_j` | integer | Counts of *Local Interface Residues*: chain residues with ≥1 confident PAE cell (PAE ≤ cutoff) in **either** direction — a cell-level union, not per-direction |
| `cLIR_i` / `cLIR_j` | integer | Same, additionally requiring the residue to be in physical contact |
| `LIpLDDT_i` / `LIpLDDT_j` | `%.1f` or empty | Mean pLDDT over that chain's LIR residues |
| `LIpLDDT` (col 26) | `%.1f` or empty | Pair-level LIpLDDT, weighted by LIR residue counts |
| `cLIpLDDT_i` / `cLIpLDDT_j` / `cLIpLDDT` | as above | The cLIR (contact-filtered) analogs |
| `len_i` / `len_j` (cols 38–39) | integer | Residue counts of chain_i and chain_j — the weights used for pair-level pLDDT |

Sources: [lis.py](lis.py#L2432-L2447), [lis.py](lis.py#L2637-L2639), [lis.py](lis.py#L2211-L2215), [lis.py](lis.py#L2231-L2234), [lis.py](lis.py#L2337-L2342), [lis.py](lis.py#L2094-L2101), [lis.py](lis.py#L2567-L2584), [lis.py](lis.py#L2612-L2614), [lis.py](lis.py#L2640), [lis.py](lis.py#L2671-L2714)

Three different weighting schemes coexist here, and the distinction is deliberate: pair `pLDDT` weights by chain length (a whole-chain quantity), while pair `LIpLDDT` and `cLIpLDDT` weight by interface-residue counts (interface quantities). If either side's value is missing (e.g. a residue with no atoms has no B-factor), the weighted mean returns nothing rather than a silently skewed number — unless you opt into `--fill-residue-gaps`, in which case a missing side contributes zero weight instead of voiding the pair.

Sources: [lis.py](lis.py#L2610-L2614), [lis.py](lis.py#L2567-L2584)

## Docking-Quality Estimates (Columns 30–37)

These eight columns adapt two published docking-confidence formulas — pDockQ (Bryant, Pozzati & Elofsson 2022) and pDockQ2 (Zhu et al. 2023) — to this toolkit's interface definitions. Each formula appears twice: once in its faithful original form, and once in an "LI" (Local Interface) variant that swaps the original interface definition for this codebase's PAE-filtered cLIR interface — the same relationship `cLIS` has to `LIS`, applied to dockq.

| Column | Format | Interface fed to the formula | What N counts |
|---|---|---|---|
| `pDockQ` | `%.4f` | Pure geometric: all Cβ contacts (no PAE filter) | Total contact **pairs** (cells), not residues |
| `LIpDockQ` | `%.4f` | cLIR: PAE ≤ cutoff **and** physical contact | cLIR-qualifying cell pairs, counted once |
| `pDockQ2_i` / `pDockQ2_j` | `%.4f` or empty | Per-direction: Cα–Cα contacts at a **hardcoded 8 Å** | Each interface residue weighted by PAE-decay `1/(1+(PAE/10)²)` |
| `pDockQ2` | `%.4f` or empty | Simple mean of the two directions | — |
| `LIpDockQ2_i` / `LIpDockQ2_j` | `%.4f` or empty | Per-direction over the cLIR cells | PAE-decay-weighted, cLIR-restricted |
| `LIpDockQ2` | `%.4f` or empty | Simple mean of the two directions | — |

Sources: [lis.py](lis.py#L2615-L2628), [lis.py](lis.py#L2490-L2514), [lis.py](lis.py#L2237-L2241), [lis.py](lis.py#L2291-L2294), [lis.py](lis.py#L2266-L2278), [lis.py](lis.py#L2161-L2165), [lis.py](lis.py#L2517-L2564), [lis.py](lis.py#L2280-L2298), [lis.py](lis.py#L2587-L2598)

A zero in this family is meaningful and verifiable: `pDockQ` returns a literal `0.0` when the interface has zero contact pairs — the reference implementation's own special case — whereas `None` (rendered as an empty cell) means an input was malformed or a required value like pLDDT was missing. The per-direction nature of pDockQ2 is preserved rather than averaged away: because it weights *this chain's* pLDDT by how confidently the PAE matrix places it relative to the partner, the `_i` and `_j` columns can legitimately differ.

Sources: [lis.py](lis.py#L2505-L2514), [lis.py](lis.py#L2551-L2564), [lis.py](lis.py#L2519-L2524)

> [!TIP]
> Empty cell ≠ zero score across the whole file. An empty `pTM`, `pLDDT`, or pDockQ-family cell means *not computable* (missing JSON key, missing B-factors, malformed block); `0.0000` means *computed and genuinely zero* (no confident cells, no contacts). When filtering results, always test for empty strings explicitly.

## Interface Residue Index Columns (Columns 40–43)

The four `_indices` columns are the machine-usable versions of the `LIR`/`cLIR` counts: they list *which* residues form each interface, compressed into human-readable ranges. The `format_indices` helper sorts residue numbers and collapses consecutive runs — the set `{1,2,3,4,10,11,13}` becomes the cell value `"[1-4,10-11,13]"` (with the square brackets included), wrapped in double quotes because the ranges are comma-separated. Residue numbers are **1-based**, matching both PDB conventions and the sets built during analysis.

| Column | Content |
|---|---|
| `LIR_indices_i` / `LIR_indices_j` | Ranges of PAE-confident interface residues per chain (empty string if none) |
| `cLIR_indices_i` / `cLIR_indices_j` | Ranges of the contact-filtered subset — these are the residues to feed into [ChimeraX Visualization Script Generation](16-chimerax-visualization-script-generation) |

Sources: [lis.py](lis.py#L2456-L2473), [lis.py](lis.py#L2211-L2215), [lis.py](lis.py#L2658-L2661)

These columns connect the CSV back to structure space: a beginner's fastest sanity check is to open the structure, select the residues listed in `cLIR_indices_i`/`cLIR_indices_j`, and confirm they physically face each other across the chain boundary.

Sources: [lis.py](lis.py#L2231-L2234), [lis.py](lis.py#L2433-L2449)

## Reading the CSV Correctly: Formatting Conventions

Because the index columns contain quoted commas, naive `line.split(',')` parsing will corrupt rows. Use a real CSV parser — the project's own regression tests demonstrate the canonical pattern with `csv.DictReader`, accessing columns by name (e.g. `row['iLIS']`):

```python
import csv
with open("dimer_A_B_lis_analysis.csv") as f:
    for row in csv.DictReader(f):
        print(row["name"], row["chain_i"], row["chain_j"], float(row["iLIS"]))
```

Sources: [tests/test_local_af3.py](tests/test_local_af3.py#L60-L63), [tests/test_local_af3.py](tests/test_local_af3.py#L119-L122), [lis.py](lis.py#L2460-L2473)

For quick reference, the precision of every formatted column family:

| Family | Decimal places | Example |
|---|---|---|
| `iLIS`, `LIS`, `cLIS`, `ipSAE`, `actifpTM`, `ipTM`, all pDockQ columns | 4 | `0.7431` |
| `iLIA`, `iLISA`, `LIA`, `cLIA` | 1 | `137.0` |
| `pTM` | 3 | `0.812` |
| All pLDDT-family columns | 1 | `92.4` |
| Counts (`LIR_i`, `len_i`, …) | integers | `14` |
| Index ranges | quoted string | `"[1-4,10-11,13]"` |

Sources: [lis.py](lis.py#L2630-L2664)

Also remember the file-level behaviors: the header line is written only when the output file is new, rows are appended incrementally during the run (so you can tail the file mid-run), and the final sort by `(name, rank)` means row order is deterministic regardless of `--workers` parallelism — a property documented further in [Parallel Processing and Resumable Output](12-parallel-processing-and-resumable-output).

Sources: [lis.py](lis.py#L2899-L2902), [lis.py](lis.py#L2946-L2962), [lis.py](lis.py#L2785-L2802)

## Where to Go Next

To act on this reference: review what the numbers mean biologically in [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds); see how the rows are produced end-to-end in [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview); turn the `cLIR_indices_*` columns into 3D selections with [ChimeraX Visualization Script Generation](16-chimerax-visualization-script-generation); and verify column behavior yourself with the runnable fixtures in [Testing with AF3 Fixtures](19-testing-with-af3-fixtures).
