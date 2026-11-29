

The domain confidence heatmap is the pair-level figure that answers a question per-residue PAE dumps cannot: *which structural regions of the bait actually lock onto which regions of the prey?* For every pair and every diffusion sample, the pipeline folds the token-level PAE matrix into a **bait-domain × prey-domain grid** whose cells carry AlphaPulldown-style inverse-PAE confidence. This page documents the metric definition, the three-tier domain-axis resolution, the per-sample panel layout, the theme machinery, and the exact Snakefile rule that produces `domain_heatmap.svg` in the final report bundle. Companion figure behavior (the PLIP contact heatmap sharing the same axis machinery) is summarized for contrast, but deep coverage lives in [PLIP Contact Analysis](10-plip-contact-analysis).

Sources: [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L3-L22), [Snakefile](/Snakefile#L82-L86)

## What the Figure Shows

The module docstring states the contract precisely: **one bait-domain × prey-domain heatmap per diffusion sample**, with no clustering or aggregation — five samples are few enough to inspect individually. Each cell is the mean of `max(0, 1 - PAE/pae_cutoff)` over every residue pair whose two chains map into that (bait-domain, prey-domain) cell. Low PAE → bright cell → confident *relative placement* of the two domains; a non-binder's default state is a dark surface. The domain-aggregation idea is ported directly from `ab_initio_pipeline`'s `plot_plip_heatmaps.py::domain_map()`, with PLIP contact counts swapped for PAE confidence because the ESMFold2 engine has no PLIP step at folding time.

```mermaid
flowchart LR
    subgraph A[Inputs]
        FP["raw/fold.parquet<br/>PAE · token_chain · residue_index · sample_index"]
        AY["annotation.yaml<br/>proposed domains"]
        CD["curated_domains.yaml<br/>curated domains (wins)"]
    end
    FP --> DH["plot domain-heatmap<br/>(domain_heatmap.py)"]
    AY --> DH
    CD --> SPEC["spec['domains']<br/>via load_pair"]
    SPEC --> DH
    DH --> P1["panel: sample 0"]
    DH --> P2["panel: sample N-1"]
    P1 --> SVG["domain_heatmap.svg<br/>report category:<br/>Bait x prey domain confidence"]
    P2 --> SVG
```

Sources: [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L3-L22), [Snakefile](/Snakefile#L1350-L1372)

## The Confidence Metric

The transformation is a single clipped line — `conf = np.clip(1.0 - pae / pae_cutoff, 0.0, None)` — applied to the raw PAE array before any aggregation. The `--pae-cutoff` flag defaults to `12.0` Å, but in pipeline runs it is never hardcoded: the Snakefile passes `MET["pae_cutoff"]` from `config.yaml`, so recalibrating the cutoff for a new engine re-scales every existing figure on the next re-render. Cells are rendered with `vmin=0, vmax=1`, and the shared colorbar is labeled with the live formula (`1 - PAE/12`), making the metric self-documenting in the figure itself. The suptitle repeats both the pair label and the formula, so a figure extracted from the report zip remains interpretable in isolation.

Sources: [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L45), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L74), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L93-L94), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L141-L144), [Snakefile](/Snakefile#L1361-L1371)

## Domain-Axis Resolution: Three Tiers

The axes are not residues but *domain labels*, resolved per chain through a deliberate precedence chain implemented in `core.domains.domain_map()`:

| Tier | Source | Behavior | Notes |
|---|---|---|---|
| 1. Curated | `configs/curated_domains.yaml` → merged into the pair spec by `load_pair()` | Residue in `[start, end]` → `"<protein>:<name>"` | Segments with `kind: "morf"` are **excluded** from lookup; uncovered residues fall to `"<protein>:?"` |
| 2. Proposed | `data/annotation/<pair>/annotation.yaml` via `--annotation` | Same lookup shape | Merged as `{**proposed, **(spec.get("domains") or {})}` — **curated entries win on key collision** |
| 3. Fallback | None of the above | 50-residue buckets: `"<protein>:{((r-1)//50)*50+1}"` | Same fallback as the upstream `plot_plip_heatmaps.py`, minus its RNA/DNA branch |

The proposed tier exists because of the Stage 1b annotation loop: `annotate_domains` queries InterPro (MD5-cached match API, with submit-and-poll fallback) and ScanProsite per unique sequence, then `merge` distills the raw TSV hits into a *proposed* `domains:` block that a human curates into `curated_domains.yaml` at leisure — curation is explicitly "not required to proceed." Fragment and region chains never hit the APIs themselves; they inherit the full-length record projected onto fragment numbering, which keeps fragment-mode runs ([Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting)) on consistent axes.

> [!TIP]
> The `{**proposed, **curated}` merge means you can hand-curate *one chain* of a pair and still keep machine-proposed domains for the other chains — per-chain dict keys, not per-pair overrides. That asymmetry is the intended curation workflow, not an accident.

Sources: [core/domains.py](/src/nanopulldown/core/domains.py#L10-L22), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L99-L108), [curated_domains.yaml](/configs/curated_domains.yaml#L1-L3), [annotate/domains.py](/src/nanopulldown/annotate/domains.py#L20-L21), [annotate/domains.py](/src/nanopulldown/annotate/domains.py#L33-L46), [Snakefile](/Snakefile#L17-L20)

## Per-Sample Panels and Index Normalization

The driver reads `raw/fold.parquet` row by row via `read_fold()`, skipping rows with `pae is None`. For each surviving row it collects a panel titled `sample {sample_index}`, guarding two engine-specific pitfalls:

- **Chain identity**: `token_chain` is trusted only if its length matches the PAE matrix dimension `n = pae.shape[0]`; otherwise the panel degrades to empty chain IDs (which then renders the "no bait/prey residues found" placeholder rather than crashing).
- **Residue base**: ESMFold2 emits `residue_index` **0-based per chain**, while curated/proposed domains are 1-based. The code shifts each chain's indices by +1 when that chain's minimum is 0 — a per-chain check (`np.unique(chain_ids)`), not a global one, so mixed conventions across chains cannot corrupt the other chains' numbering.

Panels are laid out on a grid of at most 3 columns, unused axes are switched off, and a single figure-level colorbar spans all panels. A pair with *zero* PAE arrays still produces a valid figure — a placeholder reading `"<pair label>: no PAE arrays available"` — so the report bundle never has a missing-file hole where the figure should be.

Sources: [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L110-L129), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L131-L144), [Snakefile](/Snakefile#L57-L59)

## Reading the Figure: Encoding Decisions

Four deliberate encoding choices shape how the heatmap reads:

1. **Sequence order, not alphabetical.** Row/column labels are sorted by `(chain id, first residue index)`, with the explicit comment that `"A:101"` must not sort before `"A:51"` — alphabetical sorting would scramble multi-domain chains into visual nonsense. The companion PLIP heatmap applies the identical rule (`"BTB"` must not precede an N-terminal `"MATH"`).
2. **Single-hue sequential ramp.** The theme's `cmap()` is a `LinearSegmentedColormap` over the mode's `seq` palette (dark mode: surface navy → mid blue → pale highlight). Near-zero values *recede into the surface color*, so the common case — a non-binder's unconfident grid — visually disappears and confident cells stand out without any threshold line.
3. **In-cell annotations.** Every cell prints its value at `%.2f`, colored by `cell_ink(v)`: dark-mode ink flips to near-black only on cells ≥ 0.75 (the brightest end), guaranteeing readable annotations across the whole ramp.
4. **Label truncation at 28 characters.** Long InterPro names "squash the grid", so `_short()` clips with an ellipsis — the full name survives in the curated YAML or annotation file, not on the axis.

```mermaid
flowchart TD
    CLI["nanopulldown plot domain-heatmap<br/>(cli.py)"] --> MAIN["report.plots.domain_heatmap.main"]
    MAIN --> SPEC["core.specs.load_pair<br/>+ curated/proposed merge"]
    MAIN --> PROT["core.proteins<br/>chain_labels · pair_labels · load_proteins"]
    MAIN --> FT["core.fold_table.read_fold<br/>pae / token_chain / residue_index"]
    MAIN --> DM["core.domains.domain_map<br/>residue → domain label"]
    MAIN --> TH["report.theme.lazy_theme<br/>cmap() · cell_ink() · save_all()"]
    TH -.-> CFG["config.yaml<br/>report.figure_theme / figure_transparent"]
```

Sources: [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L56-L65), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L74-L83), [plip_heatmap.py](/src/nanopulldown/report/plots/plip_heatmap.py#L75-L83), [theme.py](/src/nanopulldown/report/theme.py#L47-L53), [theme.py](/src/nanopulldown/report/theme.py#L100-L109)

## Pipeline Integration: `rule fig_domain_heatmap`

The figure is a `pair_post`-group rule — it fires after folding completes for the pair, in parallel with the other per-pair figures. Its inputs are exactly two files, which makes the DAG edge minimal and reproducible:

| Rule element | Value |
|---|---|
| Inputs | `results/<pair>/raw/fold.parquet`, `data/annotation/<pair>/annotation.yaml` |
| Output | `results/<report>/<pair>/domain_heatmap.svg` as a `report()` artifact — category **"Bait x prey domain confidence"**, subcategory = bait |
| Params | `FIG_THEME`, `MET["pae_cutoff"]`, `FMTS`, plus spec/curation/label digest keys |
| Command | `python -m nanopulldown plot domain-heatmap --pair {pair} --fold … --annotation … --pae-cutoff … --out … --formats …` |

The `report()` wrapper files the figure under the bait's subcategory in the single `report.zip` the pipeline produces, so all fragments of one bait appear grouped rather than interleaved with other baits' pairs. Because the command is an ordinary CLI invocation, you can reproduce or tweak any single figure by hand — rerunning the whole workflow is never required to restyle one heatmap.

```mermaid
flowchart LR
    F["run_esmfold2<br/>raw/fold.parquet"] --> R{"rule<br/>fig_domain_heatmap"}
    A["merge_annotation<br/>annotation.yaml"] --> R
    R -->|"plot domain-heatmap"| SVG["domain_heatmap.svg"]
    SVG --> ZIP["report.zip<br/>(onsuccess hook)<br/>→ report.html"]
```

Sources: [Snakefile](/Snakefile#L1350-L1372), [Snakefile](/Snakefile#L84-L90), [Snakefile](/Snakefile#L1647-L1653)

## Companion: PLIP Contact Heatmap

When the engine is ColabFold (or whenever a PLIP stage ran), a sibling figure occupies the same visual slot with contacts instead of confidence. Comparing them clarifies what each is *for*:

| Aspect | `domain_heatmap.py` | `plip_heatmap.py` |
|---|---|---|
| Data source | `raw/fold.parquet` PAE arrays | `plip_contacts.parquet` (pliparser + aggregate) |
| Aggregation unit | Mean inverse-PAE per domain pair, **per sample** | Mean contact count per domain pair, **averaged over all samples** |
| Panels | One per diffusion sample (no aggregation) | One panel total |
| Color scale | Fixed `vmin=0, vmax=1` | Data-driven `vmax` = observed maximum |
| Needs minimization? | No — raw folding output | Yes — PLIP runs on minimized structures |
| Shared machinery | `core.domains.domain_map`, `chain_labels`/`pair_labels`, theme, sequence-order sorting | identical |

The complementarity is the point: the confidence heatmap says where the models *place* the domains relative to each other; the PLIP heatmap says where minimized structures actually *touch*. Disagreement between the two figures on the same cell is diagnostic signal, not noise.

Sources: [plip_heatmap.py](/src/nanopulldown/report/plots/plip_heatmap.py#L3-L15), [plip_heatmap.py](/src/nanopulldown/report/plots/plip_heatmap.py#L62-L97), [core/domains.py](/src/nanopulldown/core/domains.py#L1-L6)

## Theme Integration Notes

Both heatmap modules instantiate the theme lazily (`TH = lazy_theme()`) so importing the module never reads `config.yaml` — theme resolution happens on first attribute access, and `TH.apply()` is deferred until `main()` starts. `report.figure_theme` selects the light or dark variant; the dark surface color is matched to the report page's `--ab-panel` CSS variable (`report/custom.css`), and `report.figure_transparent: true` saves with no background so the figure sits directly on the report panel. `save_all()` writes one file per comma-joined `--formats` value by swapping the output suffix, which is why the pipeline can request `svg,png` in one invocation without separate rules.

> [!TIP]
> The heatmap never calls `th.color("domain")` — it only uses the sequential `cmap()` and `cell_ink()`. The categorical role palette (`domain` = blue, `disorder` = red, …) belongs to the bait domain-map figures; conflating the two encodings would falsely imply that heatmap hues carry domain-type meaning. They do not — hue encodes only confidence magnitude.

Sources: [theme.py](/src/nanopulldown/report/theme.py#L1-L21), [theme.py](/src/nanopulldown/report/theme.py#L139-L161), [theme.py](/src/nanopulldown/report/theme.py#L130-L136), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L39-L41), [domain_heatmap.py](/src/nanopulldown/report/plots/domain_heatmap.py#L98)

## Where to Go Next

The heatmap is one leaf of the reporting tree; to place it in context, continue along these catalog paths: the packaging side of the figure — categories, subcategories, captions — is covered in [Datavzrd Report Bundle](19-datavzrd-report-bundle); the PAE arrays it consumes and the engine that produces them are documented in [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine) and [Minimization and Interface Rescoring](9-minimization-and-interface-rescoring); the upstream annotation tier that feeds the proposed-domain axes is detailed in [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing); and the `domains:` block format itself, including the `morf` kind, is specified in [Pair Specification Schema](11-pair-specification-schema). For hands-on cell-level PAE exploration beyond the pre-rendered figures, the pocket-focused notebooks in [Exploratory Notebooks](21-exploratory-notebooks) operate on the same fold table schema.