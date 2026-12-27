

Every number in this repository rests on data borrowed from somewhere else — a published protein list, four public databases, six prediction servers, and one 2011 proteomics dataset. This page documents exactly where that data came from, under which license each piece travels, and what you must do (and avoid doing) when reusing it. The repository handles this with an unusual degree of care: a single registry file, `DATA_SOURCES.md`, tracks every third-party source, and the MIT `LICENSE` file explicitly covers *only the code*, leaving all data under its original terms. For a beginner, this page is the map you need before redistributing, remixing, or building on any file in the archive.

## The Two-Layer License: MIT Code, Source-Licensed Data

The repository's foundational rule is stated in the first lines of `DATA_SOURCES.md`: the MIT license of the archive covers **the code only**, while every third-party file keeps the license of its source, and tables derived from those files carry the same attribution requirement [DATA_SOURCES.md](DATA_SOURCES.md#L1-L7). The `LICENSE` file itself is a standard MIT text copyrighted by Mohamed A. Khalaf, Arjan van der Vaart, and Vladimir N. Uversky — granting free use, modification, and redistribution of the software as long as the copyright notice is preserved [LICENSE](LICENSE#L1-L21). The README's License section reiterates this split and names the specific data licenses: CC BY 4.0 for eLife, UniProt, STRING, and AlphaFold DB; CC BY-SA 4.0 for the Human Protein Atlas; CC BY-NC-SA 3.0 for the Beck et al. 2011 copy numbers [README.md](README.md#L358-L365).

```mermaid
flowchart TD
    A["MIT LICENSE<br/>covers CODE only"] --- B["DATA_SOURCES.md<br/>per-file license registry"]
    B --> C["Tier 1 — Included files<br/>source license travels with them"]
    B --> D["Tier 2 — Server predictions<br/>study's own results, published in archive"]
    B --> E["Tier 3 — Not included<br/>license or size blocks redistribution"]
    C --> F["CC BY 4.0: eLife, UniProt,<br/>STRING, AlphaFold DB"]
    C --> G["CC BY-SA 4.0: Human Protein Atlas"]
    E --> H["CC BY-NC-SA 3.0: Beck 2011<br/>(derived columns inherit NC + SA)"]
    E --> I["No license statement: ELM class<br/>definitions → download yourself"]
```

The practical consequence for a beginner is this: when you copy a `.py` script, MIT applies. When you copy *any* data file or table, you must look up its row in `DATA_SOURCES.md` and honor the license listed there — the MIT notice gives you no rights over the data [DATA_SOURCES.md](DATA_SOURCES.md#L1-L7).

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L1-L7), [LICENSE](LICENSE#L1-L21), [README.md](README.md#L358-L365)

## Third-Party Data Included in the Archive

The first registry table in `DATA_SOURCES.md` lists every external file that **is** redistributed, with five columns: source, what is used, where it sits in the archive, its address, license, and retrieval date [DATA_SOURCES.md](DATA_SOURCES.md#L9-L23). The verified `external_data/` directory matches this registry exactly — eight date-stamped folders such as `elife_99172_supp_files/` (supplementary workbooks 2–8), `string_full_tntome_2026-01/`, `d2p2_full_tntome_2026-03/`, and `uniprot_location_u2os_control_2026-12/`. The registry even flags provenance details you would not expect: the eLife workbooks are redistributed *unchanged*, including an internal folder path from the original authors' computer that remains in their workbook metadata [DATA_SOURCES.md](DATA_SOURCES.md#L25-L26).

| Source | What is used | Location in archive | License | Retrieved |
|---|---|---|---|---|
| Notario Manzano et al., eLife 2024 (doi:10.7554/eLife.99172) | Supplementary 1 (1,177 TNTome proteins + iBAQ); Supp. 2–8 | `01_protein_table/elife99172supp1v1.xlsx`; `external_data/elife_99172_supp_files/` | CC BY 4.0 | Jan 2026; Dec 2026 |
| UniProt | TNTome sequences/annotations; U2OS control + membrane FASTA; locations; keywords | `01_protein_table/sequences/`, `external_data/uniprot_*` | CC BY 4.0 | Jan–Mar 2026 |
| STRING v12.0 | Driver + whole-TNTome networks, enrichment | `01_protein_table/string_results/`, `external_data/string_full_tntome_2026-01/` | CC BY 4.0 | Jan 2026 |
| AlphaFold DB | 30 models (15 most disordered + 15 most ordered) | `01_protein_table/alphafold_structures/`, `alphafold_ordered/` | CC BY 4.0 | models dated 1 Aug 2025 |
| Human Protein Atlas | "Cellular membrane" search export; U2OS RNA rows | `01_protein_table/atlas/atlas.tsv`, `external_data/hpa_cell_line_rna/` | CC BY-SA 4.0 | Jul 2026; Dec 2026 |

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L9-L26)

## License Terms at a Glance

Because the archive mixes four different license regimes, reuse decisions depend on recognizing what each one demands. The table below translates each license found in this repository into plain obligations — this is the comparison a beginner should internalize before sharing any derived material.

| License | Attaches to | Attribution | Share-alike | Commercial use | Practical meaning |
|---|---|---|---|---|---|
| MIT | All code (`LICENSE`) | Keep copyright notice | No | Yes | Reuse scripts freely; preserve the notice |
| CC BY 4.0 | eLife, UniProt, STRING, AlphaFold DB files | Yes | No | Yes | Cite the source; anything else is free |
| CC BY-SA 4.0 | Human Protein Atlas files **and derived tables** | Yes | Yes | Yes | Your derivatives must carry the same license |
| CC BY-NC-SA 3.0 | Beck 2011 copy-number columns in result tables | Yes | Yes | **No** | Non-commercial reuse only, same-license derivatives |
| *(none)* | ELM class definitions (excluded) | — | — | — | Not redistributed; you fetch and self-assess |

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L9-L23), [DATA_SOURCES.md](DATA_SOURCES.md#L50-L57), [README.md](README.md#L358-L365), [LICENSE](LICENSE#L1-L21)

## Predictions Computed on Public Servers

A second provenance category is the study's **own computed results**: predictions obtained by submitting sequences to public servers. `DATA_SOURCES.md` records all six servers — RIDAO, FuzDrop, D2P2, ELM, IUPred2A, and AFflecto — with their addresses, how each was run (manual upload, scripted browser automation, or API calls), and exactly which result tables in the archive came from each [DATA_SOURCES.md](DATA_SOURCES.md#L28-L40). Because these outputs were produced for this study, they are published as the study's results rather than redistributed third-party data. The heavy per-residue and per-conformer raw outputs (~1.1 GB for RIDAO, IUPred2A, and AFflecto) live in a **separate archive of the same Zenodo record**, so the main archive stays small while full provenance remains citable [README.md](README.md#L306-L315).

```mermaid
flowchart LR
    SEQ["Sequences in archive"] --> S1["RIDAO (manual, MDP)"]
    SEQ --> S2["FuzDrop (scripted Chrome)"]
    SEQ --> S3["D2P2 (scripted)"]
    SEQ --> S4["ELM (scripted)"]
    SEQ --> S5["IUPred2A (scripted)"]
    AFDB["AlphaFold models"] --> S6["AFflecto (manual)"]
    S1 --> T["Result tables in archive<br/>(study's own provenance)"]
    S2 --> T
    S3 --> T
    S4 --> T
    S5 --> T
    S6 --> T
```

For the FuzDrop column specifically, provenance even extends to *which run* produced each score: the `pLLPS_source` column in the master tables names the January 2026 run, the final highly-disordered run, or the December 2026 revision run, so every score is traceable to its submission batch [README.md](README.md#L184-L187).

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L28-L40), [README.md](README.md#L306-L315)

## Excluded Files: Why Some Inputs Must Be Downloaded

The third registry table lists inputs that are deliberately **not** included, with an explicit reason for each — a pattern worth studying because it shows how licensing drives packaging decisions [DATA_SOURCES.md](DATA_SOURCES.md#L42-L48). Three files fall in this tier: Beck et al. 2011's Supplementary Table S2 (CC BY-NC-SA 3.0), the ELM class definitions (version 1.4, 353 classes), and the full 206 MB Human Protein Atlas RNA table. Their reasons differ, and each is instructive:

| Excluded file | License situation | Why excluded | Needed by |
|---|---|---|---|
| Beck 2011 Table S2, "Copies per cell" | CC BY-NC-SA 3.0 | (see `DATA_SOURCES.md`) | `01_u2os_control_fetch.py` |
| ELM `elms_index.tsv` | Carries **no license statement**; ELM terms of use could not be confirmed for redistribution | Legal caution | `17_motifs.py` |
| Full HPA `rna_celline.tsv.zip` | CC BY-SA 4.0 | **Size** (206 MB) | `18_u2os_expression.py` (only if the included matrix is deleted) |

> [!TIP]
> The ELM exclusion is the repository's most important licensing judgment call: because the ELM motif-definition file carries no explicit license, the authors redistribute only *derived* tables (counts and densities of motif matches per protein) while keeping the ELM regular expressions themselves out of the archive entirely. If you ever mirror third-party resources of unclear licensing, this "include derivatives, exclude the source of truth" pattern is a defensible middle path.

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L42-L57), [README.md](README.md#L343-L347)

## Attribution That Travels with Derived Tables

Derived tables in `02_analyses/results/` are included **with attribution clauses that preserve the source license** — this is where the "same attribution requirement" rule from the preamble becomes concrete [DATA_SOURCES.md](DATA_SOURCES.md#L50-L57). From Beck et al. 2011, the parsed copy-number table `beck2011_copies_per_cell.tsv` is CC BY-NC-SA 3.0, and the copies-per-cell columns inside broader tables (`S1_protein_table.tsv`, `u2os_control_strata_membership.tsv`, `abundance_*.tsv`, `fuzdrop_control_per_protein.tsv`, and the matching sheets of Supplementary Data 1) inherit that non-commercial, share-alike status [DATA_SOURCES.md](DATA_SOURCES.md#L52-L55). From the Human Protein Atlas, all derived tables matching `u2os_expression_*.tsv` are shared under CC BY-SA 4.0 [README.md](README.md#L363-L365). From ELM, the `motif_*.tsv` tables hold only match counts and densities — the regexes stay out [DATA_SOURCES.md](DATA_SOURCES.md#L56-L57).

> [!TIP]
> The subtle trap for beginners: a mixed table like `S1_protein_table.tsv` is *mostly* study output, but its copies-per-cell columns carry CC BY-NC-SA 3.0. If you reuse such a table commercially, you cannot treat it as MIT-adjacent or CC BY — the most restrictive source license in the file wins. Check `DATA_SOURCES.md` before any redistribution that involves abundance columns.

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L50-L57), [README.md](README.md#L358-L365)

## Provenance Hygiene: Date Stamps, Environment, and Frozen Downloads

Beyond legal licensing, the archive practices *technical* provenance that keeps results reproducible. Retrieval dates are encoded in folder names — the convention is stated directly in `DATA_SOURCES.md`: dates are the retrieval month in the folder name where one is given, otherwise the file's date stamp [DATA_SOURCES.md](DATA_SOURCES.md#L7). This is why you see `string_full_tntome_2026-01/`, `uniprot_keywords_tntome_and_control_2026-12/`, and `fuzdrop_first188_2026-01/` rather than bare names. The environment itself is pinned in `requirements.txt`: Python 3.12.12 on macOS arm64 with exact versions of ten core packages, plus Selenium and webdriver-manager in a separate Python 3.11.14 conda environment for the Chrome-driven FuzDrop submissions, and UCSF ChimeraX 1.11 noted as a non-Python dependency [requirements.txt](requirements.txt#L1-L21).

The frozen downloads also protect against database drift. Public databases change, and a repeated download can differ from the stored file in a few entries — the README explicitly states that the **stored files are the ones the reported numbers rest on** [README.md](README.md#L335-L337). This is why `11_string_api.py` queries the fixed version-12.0 address rather than the live one [README.md](README.md#L223-L225). If you want to verify provenance claims end-to-end, the reproduction harness reruns every offline script and compares outputs byte-for-byte or content-for-content against the stored results [README.md](README.md#L49-L65).

Sources: [DATA_SOURCES.md](DATA_SOURCES.md#L7), [requirements.txt](requirements.txt#L1-L21), [README.md](README.md#L335-L337), [README.md](README.md#L49-L65)

## Citing the Archive

The canonical citation covers the study, and the Zenodo DOI `https://doi.org/10.5281/zenodo.25366589` covers both this archive and the raw-output companion archive [README.md](README.md#L367-L371). When you reuse data from this repository, your citation duty has two layers: cite the archive itself, and honor the per-source attribution listed in `DATA_SOURCES.md` — for instance, crediting Beck et al. 2011 for any abundance column you carry forward [DATA_SOURCES.md](DATA_SOURCES.md#L50-L57).

To go deeper, the natural reading path is: [Repository Layout and Data Sources](3-repository-layout-and-data-sources) for where every file sits, [Reproducibility Verification Harness](16-reproducibility-verification-harness) to see how provenance is verified mechanically, [Adapting Pipeline to Other Protein Sets](20-adapting-pipeline-to-other-protein-sets) for the licensing implications of fetching new data for your own protein list, and [Network and Offline Script Separation](19-network-and-offline-script-separation) for which scripts touch the servers listed in the provenance tables.
