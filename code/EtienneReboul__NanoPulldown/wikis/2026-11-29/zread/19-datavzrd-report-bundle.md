

The Datavzrd Report Bundle is the interactive, sortable HTML table layer of NanoPulldown's single end-of-run report. Four declarative [Datavzrd](https://datavzrd.github.io) configurations in `report/datavzrd/` define table *views* over CSV files the pipeline computes; the `nanopulldown.report.bundle` module renders them with the `datavzrd` binary, skins every generated page dark, embeds the result into the Snakemake `.zip` report, and patches that zip's own Vega charts for dark mode. This page explains the bundle's architecture, its data contracts, the dark-theme injection machinery, and the orchestration rules that gate and group its rendering. For the figures that surround these tables in the same zip, see [Domain Confidence Heatmaps](20-domain-confidence-heatmaps) and [Exploratory Notebooks](21-exploratory-notebooks); for the statistical columns the tables expose, see the stage-specific pages referenced throughout.

Sources: [bundle.py](src/nanopulldown/report/bundle.py#L1-L39), [Snakefile](Snakefile#L82-L86)

## Bundle Architecture: From Parquet Fragments to a Styled Zip

The bundle is the last hop of a long data-refinement chain. Per-pair Parquet outputs (fold scalars, interface metrics, PLIP contacts, pyDock energies) are joined into flat, run-wide CSV tables; Datavzrd turns those CSVs into static HTML with search, sort, and expandable row detail; a dark skin is injected into every generated page; and `snakemake --report` embeds the whole bundle into `reports/report.zip`. The zip form is mandatory, not stylistic: `snakemake --report` only embeds *interactive* HTML items when producing a zip, so a bare `.html` report would lose the Datavzrd tables entirely.

> [!TIP]
> The bundle's dark theme cannot live in one central stylesheet. Datavzrd pages have no `<head>` element — they mount Vue directly into `<body>` — and once embedded in the zip, the bundle can no longer be reached from the parent report's stylesheet. That is why `style_datavzrd` physically inlines CSS into every page, and why `style_report` regex-patches the zip's `report.html` afterwards.

```mermaid
flowchart TD
    subgraph A["Per-pair Parquet outputs — results/&lt;pair&gt;/"]
        F["raw/fold.parquet"]
        IM["interface_metrics.parquet"]
        PL["plip_contacts.parquet"]
        PD["pydock_energy.parquet"]
    end

    subgraph B["Run-wide CSV collectors"]
        CR["rule collect_results_table<br/>nanopulldown table results"]
        CM["rule collect_minimize_failures<br/>nanopulldown table minimize-failures"]
        CT["rule fig_clash_test<br/>nanopulldown plot clash-test"]
    end

    subgraph BB["Per-bait split — by_bait/&lt;bait&gt;/"]
        BT["rule bait_tables<br/>nanopulldown table by-bait"]
    end

    subgraph DV["Datavzrd rendering — rule datavzrd_bait / datavzrd_folding"]
        DC["report/datavzrd/<br/>nanopulldown.datavzrd.yaml"]
        CSS["assets/datavzrd-dark.css"]
    end

    A --> B
    B --> BT
    DC --> DV
    CSS --> DV
    BT --> DV
    DV --> TB["&lt;reports&gt;/folding/tables/<br/>dark-skinned HTML bundle"]
    TB --> RP["snakemake --report<br/>(onsuccess hook, build_main)"]
    RST["report/folding.rst + report/custom.css"] --> RP
    RP --> SR["style_report<br/>Vega + figure-card patches"]
    SR --> OUT["reports/report.zip<br/>unzip → report.html"]
```

Sources: [bundle.py](src/nanopulldown/report/bundle.py#L1-L24), [Snakefile](Snakefile#L1546-L1565), [Snakefile](Snakefile#L1806-L1846)

The join logic lives in `nanopulldown.report.tables` ("Stage 2g"). `table results` merges each pair's `raw/fold.parquet` (pTM, ipTM, mean pLDDT per sample) with `interface_metrics.parquet` (ipSAE/iLIS/Pinc/pDockQ/pair ipTM per bait–prey chain pair), then attaches PLIP contact counts, CDD site statistics, and pyDock energies — producing AlphaPulldown's "results table with confidence scores and interaction metrics" equivalent, built from ab_initio_pipeline's rescoring stack instead of AlphaJudge. Its output, `reports/folding/results_table.csv`, is precisely the file the Datavzrd config's `results` dataset points at.

Sources: [tables.py](src/nanopulldown/report/tables.py#L1-L41)

## The Four Datavzrd Configs

Each YAML config is a self-contained Datavzrd spec: a name, a `default-view`, `datasets` (CSV paths resolved relative to the directory the rule renders from), and `views` with human-readable labels, `desc` prose, UniProt/ELM/InterPro hyperlinks, and `display-mode: detail` hiding of auxiliary columns. The four bundles divide along the pipeline's stage boundary — three cover preprocessing analyses, one covers folding outcomes — and each is rendered into its own directory under the reports tree.

| Config | Default view | Datasets (CSV) | Rendered to | Upstream producer |
|---|---|---|---|---|
| `nanopulldown.datavzrd.yaml` | `results` | `results_table.csv`, `minimize_failure_rate.csv`, `clash_test_stats.csv`, `clash_counts.csv` | `<reports>/folding/tables` (per-bait: `by_bait/<bait>/tables`) | `table results`, `table minimize-failures`, `plot clash-test` |
| `minipae.datavzrd.yaml` | `minipae_segments` | `minipae_segments.csv`, `minipae_chains.csv`, `minipae_elm_support.csv` | `<reports>/folding/minipae_tables` | `slim_minipae` rule |
| `idr.datavzrd.yaml` | `idr_pairs` | `idr_pair_scores.csv`, `idr_controls.csv` | `<reports>/preprocessing/idr_tables` | `idr_compatibility` rule |
| `elm.datavzrd.yaml` | `elm_matches` | `elm_partner_matches.csv` | `<reports>/preprocessing/elm_tables` | `annotate_elm` rule |

Sources: [nanopulldown.datavzrd.yaml](report/datavzrd/nanopulldown.datavzrd.yaml#L1-L18), [minipae.datavzrd.yaml](report/datavzrd/minipae.datavzrd.yaml#L1-L18), [idr.datavzrd.yaml](report/datavzrd/idr.datavzrd.yaml#L1-L16), [elm.datavzrd.yaml](report/datavzrd/elm.datavzrd.yaml#L1-L12), [Snakefile](Snakefile#L324-L353)

The configs are deliberately forward-compatible. The IDR config notes that "columns not listed here are shown (normal mode); new score columns need no edit" — only columns needing labels, precision, links, or detail-hiding are declared, so upstream schema additions surface automatically. Each config's `desc` block is also the primary column semantics documentation: the `results` view's desc, for example, defines `pair_iptm` as ESMFold2's own per-chain-pair ipTM versus the ipSAE/iLIS/Pinc/pDockQ stack as ab_initio_pipeline's PAE-based rescoring, and explains that `prey sources` columns carry IP-MS values from the config `inputs:` that selected the prey.

Sources: [idr.datavzrd.yaml](report/datavzrd/idr.datavzrd.yaml#L1-L32), [nanopulldown.datavzrd.yaml](report/datavzrd/nanopulldown.datavzrd.yaml#L19-L37)

## Inside the Results View: Grain, Semantics, and Ranking Signals

The `results` view is the analytical centerpiece. Its row grain is per **pair × diffusion sample × bait–prey chain pair** — a deliberate choice that preserves per-model uncertainty rather than collapsing to pair summaries. Columns group into four families, each joined by `tables.py` at render time:

| Column family | Examples | Source join |
|---|---|---|
| Global + interface confidence | `ptm`, `iptm`, `pair_iptm`, `mean_plddt`, `ipsae`, `ilis`, `pinc`, `pdockq`, `pdockq2` | `fold.parquet` ⟕ `interface_metrics.parquet` |
| Interface chemistry | `plip_contacts` + eight `plip_<type>` columns (H-bonds, hydrophobic, salt bridges, water bridges, π-stacking, π-cation, halogen, metal) | `plip_contacts.parquet`, counted per sample and unordered chain pair |
| Conserved-site targeting | `bait/prey_cdd_sites_hit`, `*_cdd_sites_enrich`, `*_contacts_in_cdd` | `cdd_sites.parquet` via `report.cdd.cdd_columns` |
| Energy + combined score | `pydock_elec/desolv/vdw`, `pydock_1vdw`, `af_mc` (0.8 ipTM + 0.2 pTM), `z_af_pydock_run`, `z_af_pydock_pair` | `pydock_energy.parquet` + Rodriguez-Lumbreras et al. 2026 Eq. 1 z-scores |

Sources: [nanopulldown.datavzrd.yaml](report/datavzrd/nanopulldown.datavzrd.yaml#L38-L136), [tables.py](src/nanopulldown/report/tables.py#L60-L71)

> [!TIP]
> Read the PLIP columns' NaN semantics carefully when ranking: a pair whose PLIP table exists but has no contacts for a row gets **0** — "no contacts" is a real, rankable value — whereas **NaN** means PLIP never ran for that pair. Filtering or sorting on these columns silently distinguishes experimental absence from pipeline absence.

The two z-score columns encode different questions, and the config labels make the distinction explicit: `Z AF/pyDock (run)` z-scores across every sample of the entire run, ranking preys against each other, while `Z AF/pyDock (pair)` z-scores within a single pair's samples, following the paper's original use to pick a pair's best model — explicitly *not* comparable between pairs. Both are computed over samples rather than rows (a sample repeats once per chain pair) and are NaN where either input score is missing or the spread is zero.

Sources: [tables.py](src/nanopulldown/report/tables.py#L74-L90), [nanopulldown.datavzrd.yaml](report/datavzrd/nanopulldown.datavzrd.yaml#L127-L134)

The three auxiliary views complete the minimization story. `minimize_failures` reports, per pair, how many of the run's diffusion samples minimized cleanly versus diverged (energy → NaN or past `minimize.max_abs_energy`). `clash_stats` holds the paired Wilcoxon signed-rank test of raw versus minimized structures — with `rank_biserial` as the matched-pairs effect size and the H1 direction as a column — while `clash_counts` gives the per-(pair, sample) clash counts feeding that test. The methodological background for this raw-vs-minimized comparison belongs to [Minimization and Interface Rescoring](9-minimization-and-interface-rescoring).

Sources: [nanopulldown.datavzrd.yaml](report/datavzrd/nanopulldown.datavzrd.yaml#L138-L213), [Snakefile](Snakefile#L1632-L1644)

The preprocessing bundles follow the same "ranked, explainable rows" pattern. `minipae_segments` lists stretches of one chain that the fold places confidently on the partner — min-iPAE(j) = min over the partner's residues i of PAE(i, j), median across samples, surviving a sample-fraction threshold — with upper-case residues in the `segment` string marking sub-threshold positions, and SLiM-like rows (short and mostly disordered) ranked first. `minipae_chains` adds `decoy_p`, the conformal p-value of a chain's min-iPAE against the same bait's decoy pairs (see [Conformal Decoy Calibration](15-conformal-decoy-calibration)). `idr_pairs` ranks every bait-IDR × prey-IDR combination by best background percentile over SPARROW's four mechanisms, expanding to kappa/SCD/SHD/ν features in row detail. `elm_matches` ranks ELM motifs whose regex-binding Pfam domain exists on the partner side, linking out to `elm.eu.org` and InterPro, with known ELM instances ranked first.

Sources: [minipae.datavzrd.yaml](report/datavzrd/minipae.datavzrd.yaml#L20-L99), [idr.datavzrd.yaml](report/datavzrd/idr.datavzrd.yaml#L17-L100), [elm.datavzrd.yaml](report/datavzrd/elm.datavzrd.yaml#L13-L96)

## The Dark-Theme Injection Pipeline

Because neither Datavzrd nor Snakemake's report supports dark mode, `bundle.py` performs two surgical passes with plain string/regex manipulation — stdlib only at import time, since `style_report` needs only `pyyaml` beyond that.

| Mechanism | `style_datavzrd` | `style_report` |
|---|---|---|
| Target | Every `*.html` under the rendered bundle directory | `report.html` inside the zip (rewritten in place) |
| Problem solved | Datavzrd (Bootstrap 4) has no dark mode; pages can't be styled from outside | Snakemake's Vega charts draw on `<canvas>`, unreachable by stylesheet; figure cards need the figures' own surface color |
| Technique | Inlines `assets/datavzrd-dark.css` inside a `<style data-ab-dark>` block anchored right after `<meta charset>` (implicit head) | Regex-rewrites the rule graph's hardcoded `"fill": {"value": "black"}` and `#ccc` link strokes; injects a `VEGA_CONFIG` (axis/legend/title ink, no background) into `rulegraph_spec`, `runtimes_spec`, `timeline_spec`; brightens `#007bff` to `#3987e5`; sets `--fig-card` from `nanopulldown.report.theme` |
| Idempotency | Re-running strips the previously injected block first (partition on the marker tags) | Early-returns when the `/* nanopulldown:style_report */` marker is present |

Sources: [bundle.py](src/nanopulldown/report/bundle.py#L54-L109), [bundle.py](src/nanopulldown/report/bundle.py#L112-L134)

The zip-level pass also handles the parent report's stylesheet the conventional way: `build_main` invokes `snakemake --report ... --report-stylesheet report/custom.css`, so the light-controlled parts of the report (figure frames, prose) pick up the theme from `report/custom.css` while the canvas-drawn charts get the programmatic patch above. The `--fig-card` variable is set to the figures' own surface color so a dark matplotlib figure sits on a dark card and a light one on white — the same theme object that drives the plot modules in `nanopulldown.report.plots`.

Sources: [bundle.py](src/nanopulldown/report/bundle.py#L12-L24), [bundle.py](src/nanopulldown/report/bundle.py#L159-L192)

## Snakemake Orchestration and Per-Bait Gating

Rendering is gated by a single config switch — `report.datavzrd` in `config.yaml` becomes `DATAVZRD` in the Snakefile — which conditionally adds the `tables` bundle to `BAIT_PAGES` and to the `ELM_OUTPUTS`, `IDR_OUTPUTS`, and `MINIPAE_OUTPUTS` target lists, so turning Datavzrd off removes the bundles without orphaning the underlying CSVs. The pipeline then renders the bundle **once per bait protein** (all its fragments together) rather than once run-wide: the `bait_report` rule group slices `results_table.csv` and `minimize_failure_rate.csv` per bait via `table by-bait`, and `datavzrd_bait` renders each slice into `by_bait/<bait>/tables`, registered as a report item with `category="Interactive tables"` and the bait's display label as subcategory. Run-level pages stay buildable on demand (`datavzrd_folding` → `<reports>/folding/tables`) but are no longer placed in the report.

This per-bait split is not cosmetic — it is also a scheduling unit. On SLURM clusters, `group-components` packs one bait's tables, violins, calibration, and datavzrd render into a single sbatch job (each member is seconds long; per-member jobs would waste the queue), requesting the sum of members' resources and the longest member's runtime.

Sources: [Snakefile](Snakefile#L256-L264), [Snakefile](Snakefile#L1647-L1669), [Snakefile](Snakefile#L1806-L1826), [Snakefile](Snakefile#L295-L309)

The dependency chain makes the tables honest: `collect_results_table` lists every pair's `interface_metrics.parquet`, `plip_contacts.parquet`, and `pydock_energy.parquet` as inputs plus the run's `cdd_sites.parquet`, and its params include a SHA-1 of the per-pair label digests — so renaming a protein (via `configs/protein_names.yaml`) reruns the table, the per-bait slices, and consequently the Datavzrd bundle.

Sources: [Snakefile](Snakefile#L1546-L1565), [Snakefile](Snakefile#L184-L189)

## Command Surface and the Never-Fail Contract

The module exposes three CLI verbs, each a strict subset of the next: `report tables` renders + skins a bundle directory; `report build` wraps `snakemake --report` + zip patching; `report style` applies only the zip patch to an existing report. Their failure semantics differ fundamentally and are worth memorizing:

| Command | Does | On failure |
|---|---|---|
| `report tables --config <yaml> --outdir <dir> [--css <css>]` | Runs `datavzrd --overwrite-output` via `subprocess(check=True)`, then `style_datavzrd` | Fails loudly — it is a normal Snakemake rule step |
| `report build [--repo] [--out]` | `snakemake --report reports/report.zip` (+ `--report-stylesheet`), then `style_report` | **Never fails**: missing `snakemake` on PATH, a failed report build, or a patching exception are logged as warnings and swallowed; always exits 0 |
| `report style <zip> [figure_theme]` | `style_report` alone, in place | Standard |

The never-fail contract on `report build` is deliberate: the Snakefile's `onsuccess` hook invokes it after a completed run, and a broken report must not retroactively fail an otherwise successful pipeline. The output lands at `<repo>/reports/report.zip`; unzip and open `report.html`. The surrounding report narrative — engine parameters, bullet descriptions of every figure section including "Results table (interactive)" — is templated in Jinja by `report/folding.rst`, which reads the merged Snakemake config (run overlay included, force-fed via `config.update(CFG)`) to adapt its prose to the folding engine in use.

Sources: [bundle.py](src/nanopulldown/report/bundle.py#L137-L192), [Snakefile](Snakefile#L122-L128), [folding.rst](report/folding.rst#L13-L50)

## Operating the Bundle

For a developer adding a score column: compute it into `results_table.csv` (or the relevant stage CSV) in `tables.py`/the producing rule, and Datavzrd will display it unlabeled under normal mode — add a `columns:` entry in the matching YAML only when you want a label, precision, hyperlink, or `display-mode: detail` hiding. For re-rendering without a full pipeline run, call `report tables` directly with the same `--config`/`--css` the rules use; the config's relative dataset paths resolve against the config file's parent, while `--outdir` names a directory under the invoked cwd. For restyling an old zip after theme changes, `report style` is idempotent and safe to re-run. The environment for all of this is `envs/analysis.yaml`, the same env every CPU-side reporting rule requests.

Sources: [idr.datavzrd.yaml](report/datavzrd/idr.datavzrd.yaml#L1-L5), [bundle.py](src/nanopulldown/report/bundle.py#L137-L147), [Snakefile](Snakefile#L1819-L1826)

To interpret what the tables show rather than how they are built, continue with the statistical producers: [Conformal Decoy Calibration](15-conformal-decoy-calibration) for `decoy_p`, [min-iPAE SLiM Detection](16-min-ipae-slim-detection) for the minipae bundle, [SPARROW IDR Complementarity](17-sparrow-idr-complementarity) and [ELM Motif Partner Matching](18-elm-motif-partner-matching) for the preprocessing bundles, and [Configuration Reference](22-configuration-reference) for the `report.datavzrd` toggle and related keys.