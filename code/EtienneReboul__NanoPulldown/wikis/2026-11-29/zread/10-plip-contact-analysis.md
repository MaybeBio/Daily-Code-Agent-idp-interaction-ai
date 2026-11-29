

This page documents **stage 2e** of the NanoPulldown pipeline: the conversion of every energy-minimized structural sample into **residue-level, typed bait↔prey contact evidence**, and how that evidence is aggregated, visualized, and cross-referenced against sequence annotation. It covers the three Snakemake rules (`run_plip`, `plip_parse`, `aggregate_plip`), the long-chain segfault workaround that makes PLIP usable on full-length plant proteins, the `plip_contacts.parquet` data contract, and the two report figure rules that consume it. Everything here runs on CPU, in containers, with no GPU involvement.

Sources: [Snakefile](Snakefile#L72-L77), [cli.py](src/nanopulldown/cli.py#L62-L67)

## Where PLIP Sits in the Pipeline

PLIP contact analysis is the last *per-sample* structural stage: it runs after `minimize_cif` has produced `results/<pair>/minimized/sample_<i>.pdb.gz` (OpenMM minimization with a PDBFixer pre-pass), and in parallel with `pydock_energy` on the same inputs. The stage is deliberately **protein–protein only**: PLIP is invoked with `--chains`, treating the pair's `bait_chains` as one interaction partner and `prey_chains` as the other — there is no `--dnareceptor` mode and no PLIP `fix_pdb` pass, because the minimization stage's PDBFixer step already restores missing atoms and hydrogens. One PLIP invocation per sample per pair; the number of samples is `num_seeds × num_diffusion_samples` (ESMFold2 engine) or `num_seeds × num_models` (ColabFold engine).

Sources: [Snakefile](Snakefile#L1180-L1187), [Snakefile](Snakefile#L263-L264)

```mermaid
flowchart TD
    A["rule minimize_cif<br/>minimized/sample_i.pdb.gz"] --> B["rule run_plip <i>(group: pair_plip)</i>"]
    B --> B1["gunzip to plain PDB<br/>(PLIP cannot read .pdb.gz)"]
    B1 --> B2["nanopulldown plip split-chains<br/>long chains → piece chain ids"]
    B2 --> B3["PLIP 3.0 container<br/>-f pdb -t --chains bait,prey"]
    B3 --> B4["nanopulldown plip restore-chains<br/>+ delete intermediates"]
    B4 --> C["plip/sample_i_report/<br/>sample_i_report.txt"]
    C --> D["rule plip_parse <i>(group: pair_plip)</i>"]
    D --> D1["pliparser plip2csv<br/>per-type contact CSVs (scratch)"]
    D1 --> D2["nanopulldown plip cxc-config"]
    D2 --> D3["pliparser csv2cxc<br/>sample_i.cxc (self-contained)"]
    D --> E["sample_i_summary.csv <i>(temp)</i>"]
    E --> F["rule aggregate_plip"]
    F --> G["plip_contacts.parquet<br/>(one per pair, all samples)"]
    G --> H["fig_plip_contacts<br/>bait × prey contact heatmap"]
    G --> I["fig_plip_soi<br/>contacts vs CDD / ELM / SPARROW / min-iPAE"]
```

All three PLIP rules share the Snakemake scheduling group `pair_plip`, while the downstream figure rules belong to `pair_post` — so a pair's contact chain completes as one schedulable unit before reporting consumes it.

Sources: [Snakefile](Snakefile#L1189-L1192), [Snakefile](Snakefile#L1236-L1242), [Snakefile](Snakefile#L1267-L1281)

## `run_plip`: Containerized Contact Detection

PLIP never touches a GPU and never installs into a conda env — it runs as a **third-party container image** launched through the pipeline's unified container abstraction. `PLIP_RUN` is resolved once at parse time via `run_command(...)`, producing `docker run ... <image>` on the Mac and `apptainer run ... plip.sif` on the IFB cluster. Critically, the image, memory, and platform parameters remain in the rule's `params:` even though they are baked into the global command — a deliberate compromise so that **changing them still triggers a rerun** of stale PLIP jobs.

Sources: [Snakefile](Snakefile#L1172-L1177), [Snakefile](Snakefile#L252-L253)

| Aspect | Value / behavior |
|---|---|
| Input | `results/<pair>/minimized/sample_{sample}.pdb.gz` |
| Output | `results/<pair>/plip/sample_{sample}_report/sample_{sample}_report.txt` |
| Bait/prey chains | Joined from the pair spec (`SPECS[pair]["bait_chains"]` / `prey_chains`) |
| Chain length guard | `plip.max_chain_len` (default 850 residues) |
| Resource claim | `docker_heavy=1` (shared pool with `run_esmfold2`, `minimize_cif`) |
| Conda env | None — runs in the controller env (split/restore are stdlib-only) |

Sources: [Snakefile](Snakefile#L1188-L1211)

The rule body handles three practical wrinkles. First, **PLIP cannot read gzip**: `.pdb.gz` is decompressed into the report directory before the container call. Second, the shell uses `|| { rm ...; exit 1; }` so a failed PLIP run cleans up its decompressed PDB and chain map instead of leaving debris that looks like a successful output. Third, after a successful run the rule deletes the decompressed PDB, the chain map, and PLIP's own `<name>_protonated.pdb` (~2 MB per sample, read by nothing downstream) — the permanent artifacts are only the TXT report plus what `plip_parse` derives from it.

Sources: [Snakefile](Snakefile#L1213-L1225)

Resource economics deserve attention: each PLIP container claims one slot from the `docker_heavy` pool, which is *the same pool* `run_esmfold2` claims **entirely** while a model is loaded — this prevents folding and contact analysis from overlapping in memory-heavy phases. On Apple Silicon each PLIP instance additionally runs under amd64/Rosetta emulation (via `plip.docker_platform`), making it the heaviest per-instance container job of the three; the config keeps `docker_heavy_pool` modest (default 3) for exactly this reason.

Sources: [Snakefile](Snakefile#L1204-L1211), [Snakefile](Snakefile#L990-L1000)

## The Long-Chain Segfault Workaround: `split-chains` / `restore-chains`

PLIP 3.0 (`pharmai/plip`) **segfaults (exit 139)** in `--chains` mode on any structure containing a chain longer than ~880 residues — independent of atom count or memory. The evidence is sharply quantified from the `dne1_dcp_ip_fragments` run: all 3,448 pairs whose longest chain was ≤ 809 aa passed, while all 24 pairs with ≥ 889 aa crashed. The fix is surgical: give the offending chain two or more chain ids, each under the limit, run PLIP, then map the ids back.

Sources: [src/nanopulldown/plip/chain_split.py](src/nanopulldown/plip/chain_split.py#L4-L8)

```mermaid
flowchart LR
    subgraph split["plip split-chains"]
        P["PDB, chain A = 1200 residues"] --> Q["cut into even pieces<br/>A (keeps id) + Z, Y ...<br/>each ≤ max-chain-len"]
        Q --> R["rewrite PDB in place<br/>residue numbers &amp; atom order unchanged"]
        R --> S["write pdb.chainmap.json<br/>new id → original id"]
    end
    S --> T["PLIP --chains [[A,Z],[B]]"]
    T --> U["PLIP report mentions Z, Y"]
    subgraph restore["plip restore-chains"]
        U --> V["rewrite report tokens<br/>RES:Z:451 → RES:A:451<br/>RESCHAIN / RESCHAIN_LIG columns"]
    end
    V --> W["downstream sees<br/>the pair's own chains"]
```

The `split()` function cuts every chain over `--max-len` into **even consecutive pieces** (first piece keeps its original id; extras draw unused ids from the printable ASCII pool), preserving residue numbering so contact positions stay valid. It writes the piece→original map as `<pdb>.chainmap.json` and prints the exact `--chains` argument with pieces grouped back under their original side — meaning the Snakefile needs no chain bookkeeping of its own. The complementary `restore()` rewrites the PLIP Markdown report in place, patching both the residue tokens (`RES:C:451` shape) and the `RESCHAIN` / `RESCHAIN_LIG` table columns so that `plip_parse` and everything downstream see only the pair's real chain ids. Both commands are stdlib-only and run in the Snakemake controller env.

Sources: [chain_split.py](src/nanopulldown/plip/chain_split.py#L46-L80), [chain_split.py](src/nanopulldown/plip/chain_split.py#L83-L106), [chain_split.py](src/nanopulldown/plip/chain_split.py#L22-L23)

> [!TIP]
> When debugging a suspiciously contact-free pair, check the log for a `split-chains` invocation: a pair whose chains were split will produce a `--chains` argument containing piece ids (e.g. `[[A, Z],[B]]`). If the chain map was lost, `restore-chains` is idempotent on an empty map — it simply returns 0 and leaves the report untouched.

## `plip_parse`: From PLIP Report to ChimeraX Script and Contact CSV

The raw PLIP report is Markdown-shaped and hard to query, so `plip_parse` converts it with **pliparser** (the same tool family PLIP ships for structured extraction) and simultaneously produces a visualization script. Per sample it: (1) runs `pliparser plip2csv` into a scratch `_pliparser/csv/` directory of per-interaction-type CSVs, (2) builds a JSON config via `nanopulldown plip cxc-config`, (3) runs `pliparser csv2cxc` to emit the self-contained `sample_<i>.cxc` ChimeraX script, (4) moves only `summary.csv` out of the scratch tree as a `temp()` output, and (5) deletes the rest.

Sources: [Snakefile](Snakefile#L1228-L1264)

The `cxc_config` JSON encodes three portability decisions. The PDB path is written **relative to the `.cxc`'s own directory** (`../../minimized/...`), because ChimeraX resolves `open` paths in a `.cxc` against the script's folder — so the results tree can be copied off the cluster and the script still opens. Bait chains form one colored chain group and prey chains the other (configurable via `plip.cxc.bait_color` / `prey_color` / `transparency`, defaults gray / cornflowerblue / 65), and the PLIP CSV directory is declared as the single annotation source.

Sources: [cxc_config.py](src/nanopulldown/plip/cxc_config.py#L1-L12), [cxc_config.py](src/nanopulldown/plip/cxc_config.py#L33-L48), [Snakefile](Snakefile#L1243-L1263)

> [!TIP]
> The summary CSV is a Snakemake `temp()` output: once `aggregate_plip` folds all samples into `plip_contacts.parquet`, the per-sample CSVs are **deleted automatically**. If you need per-sample raw contact tables for debugging, either rerun the `plip_parse` job or copy them before aggregation completes.

## `aggregate_plip`: The `plip_contacts.parquet` Data Contract

The final rule merges one pair's per-sample summary CSVs into a single `results/<pair>/plip_contacts.parquet`, tagging every row with the pair name and the sample index parsed from the filename. The parser accepts **both historical layouts** — `sample_<i>_summary.csv` and the older `sample_<i>_report/csv/summary.csv` — via one regex, and coerces empty PLIP outputs (no contacts found) into empty-but-valid frames so aggregation never stalls on a contact-free sample.

Sources: [aggregate.py](src/nanopulldown/plip/aggregate.py#L1-L15), [aggregate.py](src/nanopulldown/plip/aggregate.py#L42-L71)

| Column | Type | Meaning |
|---|---|---|
| `pair` | string | `Bait__prey` pair identifier |
| `sample` | int32 | Diffusion sample index the contact was found in |
| `resnr` / `restype` / `reschain` | int32 / string / string | Residue number, name, chain — receptor (bait-group) side |
| `resnr_lig` / `restype_lig` / `reschain_lig` | int32 / string / string | Same on the partner ("ligand") side |
| `dist` | float64 | Interaction distance reported by PLIP (Å) |
| `ligcoo` / `protcoo` | list[float] | Partner/receptor-side interaction coordinates `[x, y, z]` |
| `interaction_type` | string | PLIP type, e.g. `hydrogen_bonds`, `salt_bridges` |

Sources: [aggregate.py](src/nanopulldown/plip/aggregate.py#L17-L46)

The parquet is written through the shared `write_parquet_with_metadata` helper, embedding a table-level description, per-column descriptions, and the `plip_contacts` reference entry from `core.metric_refs` — making the file **self-describing** when opened cold. Provenance note: the module is adapted from the predecessor ab_initio_pipeline's `aggregate_summaries.py`, simplified because NanoPulldown has a single folding backend and no pose clustering — rows are tagged on one axis (sample) instead of (replica, model).

Sources: [aggregate.py](src/nanopulldown/plip/aggregate.py#L73-L79), [aggregate.py](src/nanopulldown/plip/aggregate.py#L82-L106)

> [!TIP]
> Despite PLIP's naming, the receptor side (`res*`) and the "ligand" side (`*_lig`) are **both protein residues** — the bait/prey group assignment is entirely determined by which chains you pass to `--chains`. Keep this in mind when joining contacts against bait- or prey-side annotation coordinates.

## Reading Contacts in the Report

Two figure rules turn the parquet into report pages, both running in `envs/analysis.yaml`. **`fig_plip_contacts`** renders the aggregate as a bait × prey contact heatmap (`plip_contacts.svg`, category "PLIP contacts", filed under the pair's bait), passed the run's figure theme, output formats, and content digests for spec/curation/labels so renaming a protein or curating a domain redraws the figure.

Sources: [Snakefile](Snakefile#L1284-L1306)

**`fig_plip_soi`** answers the analytical question of the whole stage: *does a predicted complex actually touch what CDD, ELM, SPARROW, and min-iPAE point at?* It computes PLIP contact frequency per residue of each chain against CDD domains and conserved-feature sites, and emits one SVG per "sequence of interest" analysis (`plip_soi/{cdd,elm,sparrow,minipae}.svg`), only for pairs that actually have rows. Its optional inputs — ELM partner matches, IDR pair scores, min-iPAE segments, coiled-coil tests — are wired conditionally, so turning an analysis off in the run config simply drops that figure. Report pages carry the shared caption `report/captions/plip_soi.rst`.

Sources: [Snakefile](Snakefile#L1309-L1347), [cli.py](src/nanopulldown/cli.py#L71-L73)

![PLIP contact analysis in the pipeline overview slides](https://github.com/EtienneReboul/NanoPulldown/blob/main/presentation/figures/pipe_plip_contacts.png?raw=true)

Beyond the per-pair figures, the run-wide bait pages include `plip_type_violins` (contact-type distributions) and a per-bait CDD contact map, both listed among the report's per-bait page inventory.

Sources: [Snakefile](Snakefile#L260-L261), [cli.py](src/nanopulldown/cli.py#L73-L78)

## CLI Surface for Manual Reruns

Every stage is a `nanopulldown` CLI command runnable by hand exactly as the Snakefile calls it (with `src/` on `PYTHONPATH`); there is no hidden rule-only logic.

| Command | Module | Purpose |
|---|---|---|
| `nanopulldown plip split-chains` | `plip.chain_split:split_main` | Give long chains extra ids (PLIP segfaults on them); prints the `--chains` argument |
| `nanopulldown plip restore-chains` | `plip.chain_split:restore_main` | Map a PLIP report's split chain ids back to originals |
| `nanopulldown plip cxc-config` | `plip.cxc_config:main` | Write the JSON config `pliparser csv2cxc` consumes |
| `nanopulldown plip aggregate` | `plip.aggregate:main` | Per-sample summary CSVs → `plip_contacts.parquet` |
| `nanopulldown plot plip-heatmap` | `report.plots.plip_heatmap:main` | Bait × prey domain PLIP contacts figure |
| `nanopulldown plot plip-soi` | `report.plots.plip_cdd:main` | Contacts on CDD sites / ELM motifs / SPARROW IDR pairs / min-iPAE segments |

Sources: [cli.py](src/nanopulldown/cli.py#L62-L79), [Snakefile](Snakefile#L88-L90)

## Summary and Next Steps

Stage 2e is best understood as a **normalization boundary**: everything upstream (folding engines, minimization) is heterogeneous by machine and configuration, everything downstream (reporting, statistics) consumes one flat, self-describing parquet keyed by `(pair, sample, residue pair, interaction_type)`. The design leans on two robustness mechanisms — the chain-split workaround that extends PLIP's usable envelope to full-length proteins, and the container-pool scheduling that keeps Rosetta-emulated PLIP from competing with model loads.

To continue through the catalog: the contact inputs upstream are described in [Minimization and Interface Rescoring](9-minimization-and-interface-rescoring) and [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing); the four analyses PLIP is cross-referenced against are covered in [min-iPAE SLiM Detection](16-min-ipae-slim-detection), [SPARROW IDR Complementarity](17-sparrow-idr-complementarity), and [ELM Motif Partner Matching](18-elm-motif-partner-matching); the report side of the output is detailed in [Datavzrd Report Bundle](19-datavzrd-report-bundle).
