

This page documents the structural-biology segment of the TNTome pipeline: scripts 16–18 of `01_protein_table/`. Scripts 16 and 17 download static AlphaFold Database models for the 15 most disordered and 15 most ordered proteins of the TNTome; script 18 then quantifies **AFflecto conformational ensembles** generated around the ordered proteins' AlphaFold models to expose residual flexibility that a single static prediction cannot show. Together they bridge the sequence-level disorder analysis (earlier pipeline stages) and the structural figures of the paper (Figures 7, 8, and 10).

## Position in the Pipeline and Subsystem Architecture

The subsystem sits at the tail of Part 1, after `05_extract_extremes.py` has produced `tnt_15_extremes.csv` and `11_build_master_table.py` has built the master integration table. It has two distinct data planes: a **network plane** (scripts 16/17 contacting the AlphaFold Protein Structure Database at EBI) and an **offline plane** (script 18, which computes purely from local files). Notably, script 18 does *not* read the downloaded AlphaFold models at all — its input is a separate AFflecto raw-output archive, meaning the model downloads and the ensemble analysis are independent branches that only reconverge at the figure stage in Part 2.

```mermaid
flowchart TD
    A["tnt_15_extremes.csv<br/>(from 05_extract_extremes.py)"] -->|"Category = Top_15_Disordered"| B["16_fetch_alphafold.py"]
    A -->|"Category = Top_15_Ordered"| C["17_fetch_alphafold_ordered.py"]
    B -->|"2-step EBI API"| D[("alphafold_structures/<br/>15 PDB models")]
    C -->|"2-step EBI API"| E[("alphafold_ordered/<br/>15 PDB models")]
    F[("AFflecto/*_AFflecto_results/<br/>1,304 files — Zenodo raw-output archive")] --> G["18_analyze_afflecto.py"]
    H["tables_results/master_integration_table.tsv<br/>(from 11_build_master_table.py)"] -->|"gene names"| G
    G --> I[("outputs/afflecto_rg.json")]
    G --> J[("outputs/afflecto_summary.tsv")]
    G --> K["figures/afflecto_ensembles.png<br/>(paper Figure 10)"]
    D --> L["24_render_alphafold_figures.py<br/>(Part 2 — Figures 7–8)"]
    E --> L
```

Sources: [16_fetch_alphafold.py](01_protein_table/16_fetch_alphafold.py#L14-L22), [17_fetch_alphafold_ordered.py](01_protein_table/17_fetch_alphafold_ordered.py#L14-L22), [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L1-L21), [SCRIPTS.md](SCRIPTS.md#L34-L36), [24_render_alphafold_figures.py](02_analyses/scripts/24_render_alphafold_figures.py#L22-L28)

## The Two-Step AlphaFold Fetch Protocol (Scripts 16 and 17)

Both fetchers implement an identical **two-step API protocol** rather than guessing download URLs. Step 1 queries the official EBI prediction endpoint (`https://alphafold.ebi.ac.uk/api/prediction/{uid}`) and extracts the `pdbUrl` field from the first JSON result; step 2 downloads that URL and writes the PDB text to disk. This indirection insulates the scripts from CDN URL changes — the API is the stable contract, the file location is not.

Robustness is handled defensively at four levels: a `User-Agent: Mozilla/5.0` header guards against connection resets, both HTTP requests use 15-second timeouts, an explicit HTTP 404 branch is reported as "no 3D model exists" (a legitimate outcome for intrinsically disordered proteins), and `ConnectionError` is caught so one dropped connection does not abort the remaining downloads. A **1.5-second politeness delay** follows every protein to avoid overwhelming the EBI servers. A subtlety worth noting: the two scripts select their target sets from the same extremes CSV with a dual strategy — a `Category` column filter (`Top_15_Disordered` / `Top_15_Ordered`) with a fallback to sorting by `Percent_Disordered`, and similarly `Protein_ID` with fallback to `UniProt_ID` for the identifier column.

| Aspect | `16_fetch_alphafold.py` | `17_fetch_alphafold_ordered.py` |
|---|---|---|
| Target set | `Top_15_Disordered` (fallback: descending `Percent_Disordered`) | `Top_15_Ordered` (fallback: ascending `Percent_Disordered`) |
| Output directory | `alphafold_structures/` | `alphafold_ordered/` |
| Filename pattern | `{uid}_alphafold.pdb` | `{uid}_ordered_alphafold.pdb` |
| API endpoint | `alphafold.ebi.ac.uk/api/prediction/{uid}` | identical |
| Error branches | 404 / missing `pdbUrl` / connection reset / generic | condensed generic handler |
| Politeness delay | 1.5 s | 1.5 s |
| Yield | 15 files | 15 files |

Sources: [16_fetch_alphafold.py](01_protein_table/16_fetch_alphafold.py#L26-L32), [16_fetch_alphafold.py](01_protein_table/16_fetch_alphafold.py#L37-L44), [16_fetch_alphafold.py](01_protein_table/16_fetch_alphafold.py#L63-L81), [17_fetch_alphafold_ordered.py](01_protein_table/17_fetch_alphafold_ordered.py#L26-L31), [17_fetch_alphafold_ordered.py](01_protein_table/17_fetch_alphafold_ordered.py#L40-L44)

> [!TIP]
> The `_ordered_alphafold` suffix in script 17's filenames is a deliberate disambiguation: Part 2's rendering script (24) reads both directories by exact filename, so the two download sets must never collide even if a UniProt accession appeared in both extremes — the filename encodes which extreme a model came from.

## AFflecto Ensemble Quantification: The Mathematical Core (Script 18)

AlphaFold produces one static structure; AFflecto (run externally at moma.laas.fr, results shipped in the Zenodo raw-output archive) generates a **conformational ensemble** around that structure by sampling flexible regions. Script 18 is the offline quantifier that turns ~109 raw conformer PDBs per protein into three interpretable metrics. Its input contract is strict and fails loudly: if the glob `AFflecto/*_AFflecto_results/*PDBs/*.pdb` matches nothing, the script exits with instructions to unpack the Zenodo raw-output archive rather than writing partial results.

The computation follows a principled geometric sequence. Each conformer is reduced to its Cα trace by fixed-column PDB parsing (columns 30–54 for x/y/z). Conformers with residue counts differing from the first conformer are filtered out to keep the stack rectangular. Alignment uses the **Kabsch algorithm** — an SVD-based rigid-body superposition with a determinant correction that guarantees a proper rotation (no mirrored structures). The pipeline runs two passes: superposition onto conformer 0, then computation of the ensemble mean structure, then re-superposition onto that mean (one refinement round) — this avoids biasing the mean by an arbitrary reference conformer.

```mermaid
flowchart LR
    A["~109 conformer PDBs<br/>per protein"] --> B["parse Cα coordinates<br/>(fixed-column ATOM records)"]
    B --> C["filter: keep conformers with<br/>equal residue count"]
    C --> D["Kabsch superposition<br/>onto conformer 0"]
    D --> E["ensemble mean structure"]
    E --> F["re-superposition onto mean<br/>(1 refinement round)"]
    F --> G["Rg per conformer<br/→ compactness spread"]
    F --> H["per-residue Cα RMSF<br/>→ which regions flex"]
    F --> I["RMSD to mean per conformer<br/>→ ensemble heterogeneity"]
    H --> J["frac_flexible:<br/>RMSF > 1.0 Å threshold"]
```

The three output metrics answer three distinct questions: **radius of gyration (Rg)** measures global compactness spread per conformer; **per-residue RMSF** localizes *which regions* breathe (residues above `FLEX_THRESH = 1.0 Å` are counted "flexible"); **RMSD to the mean structure** quantifies overall ensemble heterogeneity per conformer. Every conformer-level series is preserved in the JSON output — only the summary is aggregated.

Sources: [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L1-L21), [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L30-L34), [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L49-L66), [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L69-L87), [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L38-L40)

## Rigid-Protein Handling and Gene-Name Resolution

AFflecto found **no flexible region for three proteins** — GLRX (P35754), UBE2K (P61086), and UBL5 (Q9BZL1) — meaning AFflecto itself classified them as truly rigid. Script 18 does not drop them; they are appended to the results with `n_conf: 0` and an explanatory note, so the summary table always covers all 15 ordered proteins. This preserves the negative result explicitly rather than letting it vanish into a missing row — a deliberate reporting decision visible in the stored output, where the three proteins occupy rows with ensemble columns empty.

Gene names are resolved defensively: the script attempts to read `tables_results/master_integration_table.tsv` (built earlier by script 11) into a UniProt→gene dictionary, and falls back to the raw UniProt accession inside a bare `except Exception` if that table is unavailable. This makes script 18 robust to partial archive setups at the cost of less readable figure labels.

Sources: [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L40-L47), [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L103-L105), [outputs/afflecto_summary.tsv](01_protein_table/outputs/afflecto_summary.tsv#L2-L16)

## Outputs and Verified Artifacts

Script 18 writes three artifacts. The stored `afflecto_summary.tsv` confirms the pipeline ran over exactly 15 proteins — 12 with ensembles of 108–109 conformers each, plus the 3 rigid proteins. The spread of results is scientifically meaningful: PHB1 shows the highest ensemble dispersion (Rg CV 23.01%, max RMSF 39.6 Å), while ESD and CD81 are essentially rigid (Rg CV 0.38% and 0.88%).

| Artifact | Format | Contents |
|---|---|---|
| `outputs/afflecto_rg.json` | JSON | Full per-protein metrics, including the complete per-conformer Rg series and per-residue RMSF vector |
| `outputs/afflecto_summary.tsv` | TSV | One row per protein: conformer/residue counts, Rg mean/min/max/CV, RMSF mean/max, flexible fraction, note |
| `figures/afflecto_ensembles.png` | PNG | Paper Figure 10 — Panel A: Rg boxplots per protein (sorted by spread); Panel B: max RMSF bars; rigid proteins annotated |

The downloaded AlphaFold models themselves are genuine database predictions — the stored `P06454_alphafold.pdb` (prothymosin alpha, 908 lines) carries the standard `ALPHAFOLD MONOMER V2.0 PREDICTION` header. A key detail for downstream consumers: **pLDDT confidence is encoded in the B-factor column** (columns 61–66) of these files, which is exactly how the Part 2 figure script colors the models.

Sources: [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L107-L120), [18_analyze_afflecto.py](01_protein_table/18_analyze_afflecto.py#L122-L165), [outputs/afflecto_summary.tsv](01_protein_table/outputs/afflecto_summary.tsv#L1-L16), [alphafold_structures/P06454_alphafold.pdb](01_protein_table/alphafold_structures/P06454_alphafold.pdb#L1-L3)

## Reproducibility Classification: Network vs. Offline

Within the verification harness, this subsystem deliberately straddles the two reproducibility regimes. Scripts 16 and 17 are classified as `'network'` in `check_reproduction.py`, so the default offline check never re-runs them; instead, SCRIPTS.md records a dedicated live test in which **all 30 downloaded models were byte-for-byte identical** to the stored files — strong evidence that the AlphaFold Database content is stable for these accessions. Script 18, by contrast, is classified `'run'` (fully offline) and is part of the default reproduction check; its large raw input directory `01_protein_table/AFflecto` is listed in `RAW_DIRS` and is **symlinked** into the temporary working copy rather than copied, keeping the harness fast and disk-light.

| Script | Harness kind | Raw-archive dependency | Verification evidence |
|---|---|---|---|
| `16_fetch_alphafold.py` | `network` — excluded from offline rerun | none | live re-download of 15 models: all identical |
| `17_fetch_alphafold_ordered.py` | `network` — excluded from offline rerun | none | live re-download of 15 models: all identical |
| `18_analyze_afflecto.py` | `run` — included in offline rerun | `AFflecto/` symlinked via `RAW_DIRS` | output compared byte-for-byte in the harness |

Sources: [check_reproduction.py](check_reproduction.py#L28-L32), [check_reproduction.py](check_reproduction.py#L55-L57), [SCRIPTS.md](SCRIPTS.md#L94-L94)

## Downstream Consumers: How These Artifacts Become Figures 7 and 8

The structural branch completes in Part 2 through `24_render_alphafold_figures.py`, which reads exactly 4 disordered and 4 ordered models from the two directories produced here. Its `prepare` step re-orients each model onto its **principal axes** via SVD of the Cα trace — placing the longest molecular dimension on x, with a determinant check to avoid mirror images — and writes oriented PDBs plus a generated ChimeraX script. The `compose` step then assembles paper Figures 7 and 8, coloring each model by the four standard AlphaFold confidence bands (pLDDT ≥ 90 very high, 70–90 high, 50–70 low, < 50 very low) read from the B-factor column. The AFflecto figure additionally flows through `28_export_figures.py`, which copies `afflecto_ensembles.png` into the final numbered figure set. This closes the loop: static models (scripts 16/17) and ensemble dynamics (script 18) together present both the structure and the residual flexibility of the TNTome at its disorder extremes.

Sources: [24_render_alphafold_figures.py](02_analyses/scripts/24_render_alphafold_figures.py#L1-L13), [24_render_alphafold_figures.py](02_analyses/scripts/24_render_alphafold_figures.py#L22-L33), [24_render_alphafold_figures.py](02_analyses/scripts/24_render_alphafold_figures.py#L36-L55), [SCRIPTS.md](SCRIPTS.md#L76-L81)

> [!TIP]
> When adapting this subsystem to a new protein set, remember the split input sources: the fetchers need only the extremes CSV (regenerable offline), but script 18 requires AFflecto ensembles that must be generated on the external moma.laas.fr server first — it cannot synthesize them from the downloaded AlphaFold models, and will exit cleanly with instructions if the archive is missing.

## Where to Go Next

- For how the extremes CSV that feeds scripts 16/17 is produced, see [Disorder Scoring and CH-CDF Classification](6-disorder-scoring-and-ch-cdf-classification).
- For the master table that supplies gene names to script 18, see [Master Integration Table Construction](9-master-integration-table-construction).
- For the full verification machinery referenced in the reproducibility table above, see [Reproducibility Verification Harness](16-reproducibility-verification-harness).
- For the conventions used when swapping in your own protein IDs, see [Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets).