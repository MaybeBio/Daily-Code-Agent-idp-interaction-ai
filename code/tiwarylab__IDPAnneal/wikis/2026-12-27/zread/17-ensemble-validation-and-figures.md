

The `validation/` directory is where IDPAnneal's generated ensembles face their exam. It is **not a pipeline stage** — it produces nothing downstream stages consume. Instead, it is a terminal consumer: it reads the outputs of generation-and-backmapping (module 5), projects everything into a single shared reaction-coordinate space, and renders publication-quality figures that answer one scientific question — *does the generated ensemble match real molecular dynamics?* This page explains the module's architecture, its data contracts, the four figure families, and both entry points (headless script and notebook).

Sources: [README.md](validation/README.md#L1-L31)

## Where This Module Sits: Terminal Consumer, Not a Stage

Every figure the module draws rests on **three ensembles, compared in one coordinate system**. The training MD provides the SPIB reaction coordinate the whole comparison lives in; the validation MD is an independent, longer trajectory *projected through* that same coordinate; the generated ensembles (`idpanneal_<seed>.pkl`, one per seed) are produced and backmapped upstream. Because the validation MD is re-projected rather than re-trained, "state 3" means the same thing in all three pickles — the precondition that makes a direct comparison legitimate at all.

| Ensemble | File | Source | Role in the comparison |
|----------|------|--------|------------------------|
| Training MD | `training.pkl` | the MD the model was trained on | defines the latent space; fallback reference |
| Validation MD | `validation.pkl` | an independent, longer MD | the honest, held-out reference |
| Generated | `idpanneal_<seed>.pkl` | generated and backmapped (module 5) | the method on trial |

The module's inputs land in one directory — `runs/<system>/<run_id>/generation_and_backmapping/` — which is exactly why its loader only needs a single `--gen-dir` argument. The architectural flow is linear and deliberately simple:

```mermaid
flowchart TD
    subgraph M5["Module 5 outputs: generation_and_backmapping/"]
        TR["training.pkl<br/>format 1: temp → idx → props"]
        VP["validation.pkl<br/>format 1, SPIB-projected (optional)"]
        IDP["idpanneal_&lt;seed&gt;.pkl × N<br/>format 2: temp → props"]
    end
    subgraph VAL["validation/"]
        H["helpers.py<br/>load · pool · state bookkeeping"]
        S["style.py<br/>colormaps · palettes · type scale"]
        F1["figures/fig_spib.py"]
        F2["figures/fig_rg.py"]
        F3["figures/fig_dssp.py"]
        F4["figures/fig_states.py"]
    end
    OUT["&lt;gen-dir&gt;/validation_figs/*.png"]
    TR --> H
    VP -. optional .-> H
    IDP --> H
    H --> F1 & F2 & F3 & F4
    S --> F1 & F2 & F3 & F4
    F1 & F2 & F3 & F4 --> OUT
```

The pickles themselves are built upstream: `training.pkl` and the generated ensembles by module 5's normal reference builder, and `validation.pkl` by the same builder in projection mode (`run_reference.sh --validation`, over `traj_joined.nc`). That builder reads its scaler from `training.pkl`, so the training reference must exist first — this production side is covered in [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping).

Sources: [README.md](validation/README.md#L9-L31), [README.md](validation/README.md#L30-L43), [helpers.py](validation/helpers.py#L77-L114)

## The Data Contract: Three Ensembles, Two Formats, One Latent Space

The first thing a developer encounters in this module is that the pickles come in **two shapes**, and nearly every helper is written to hide the difference. Training and validation pickles are *format 1* — `Dict[temp][idx][prop]`, keyed by replica center — while generated pickles are *format 2* — `Dict[temp][prop]`, flat. Everything downstream is written against `get_property`, which detects the format by inspecting the first entry and either pools across centers or returns the flat array:

| Format | Layout | Files using it | Reader |
|--------|--------|----------------|--------|
| Format 1 | `Dict[temp][idx][prop]` (replicas per center) | `training.pkl`, `validation.pkl` | `pool_format1` concatenates across idx |
| Format 2 | `Dict[temp][prop]` (flat) | `idpanneal_<seed>.pkl` | returned as-is |

The properties carried are the validation vocabulary: `rg`, `e2e`, `asph`, raw 8-state `dssp` codes (`frames × residues`), and the latent quantities `spib1`, `spib2`, `spib_label`. `load_run_dir` is the single entry point that assembles the trio, returning `(training, validation_or_None, [idpanneal per seed])` — and its behavior when `validation.pkl` is absent is the module's first degradation rule: it prints a notice and hands back `None`, with every figure falling back to the training MD as its reference. A system can therefore be inspected before its longer validation MD has finished.

> [!TIP]
> `all_states` exists because of a subtle correctness trap: state populations must be computed against the **same state list everywhere**. If a state is absent from one ensemble, computing populations per-ensemble against `np.unique` silently shifts the other ensembles' state indices — a bug that produces plausible-looking, wrong figures. The helper unions state IDs across *all* datasets and temperatures first, then fixes that list for every downstream population computation.

Sources: [helpers.py](validation/helpers.py#L1-L33), [helpers.py](validation/helpers.py#L35-L76), [helpers.py](validation/helpers.py#L77-L163), [README.md](validation/README.md#L19-L21)

## Shared Helpers: Load Once, Reduce, Reuse

The performance philosophy of this module is stated in its figure README: **each module reads the pickles once, computes the summaries its figures need, and draws from those** — with the summary passed back in via `reduced=`, `summary=`, or `data=` so several figures share one read. The pickles hold full frame-level arrays, so raw data is dropped as soon as a summary replaces it; `load_ss`, for instance, explicitly keeps only per-residue profile statistics so "everything downstream fits in memory even when the pickles do not."

```mermaid
flowchart LR
    A["Raw pickles<br/>frames × properties"] -->|"one pass per family"| B["Summaries<br/>stats · histograms · profiles · populations"]
    B -->|"reduced= / summary= / data="| C["Figure drawers<br/>one PNG each"]
```

The shared API in `helpers.py` is small and functional:

| Function | Role |
|----------|------|
| `load_pkl` | read one pickle |
| `load_run_dir` | the three ensembles from a module-5 output directory |
| `pool_format1`, `get_property` | a property at one temperature, from either pickle format |
| `common_temps`, `all_states` | what the ensembles have in common |
| `populations_by_temp`, `seed_populations` | state populations against a fixed state list, and their spread over seeds |
| `dssp_to_fractions`, `ss_fractions_per_frame` | secondary-structure indicators from raw DSSP codes |
| `state_populations`, `spib_labels_unique`, `block_stats` | single-array utilities |

The DSSP convention is derived **here**, not in the pickles: the 8-state codes are collapsed to `helix = {H, G, I}`, `beta = {E, B}`, `coil = everything else`, with an alpha-only class `{H}` available where a figure wants to separate 3-10 and π helix from α-helix. Error semantics are also fixed centrally and stated honestly in the figures README: **error bars are SEM over replicas — trajectories for the MD, seeds for IDPAnneal** — which measures reproducibility across independent runs, not convergence within one. Note also that `spib_labels_unique` targets SPIB's own one-hot `labels0.npy` files, not the 1-D state-ID arrays stored in the pickles.

Sources: [figures/README.md](validation/figures/README.md#L1-L11), [figures/README.md](validation/figures/README.md#L38-L44), [helpers.py](validation/helpers.py#L17-L33), [fig_dssp.py](validation/figures/fig_dssp.py#L48-L66), [fig_dssp.py](validation/figures/fig_dssp.py#L69-L100)

## Figure Families: What Each Panel Answers

The `figures/` directory assigns **one module per figure family**, and each family answers a distinct scientific question. All four follow the same reduce-then-draw contract, and the headless renderer (below) runs them in exactly this order:

| Module | Functions | Output PNGs | Question answered |
|--------|-----------|-------------|-------------------|
| `fig_spib.py` | `figure_spib`, `figure_fes_grid` | `spib.png`, `fes_grid.png` | Does the model occupy the same free-energy landscape and state populations as MD? |
| `fig_rg.py` | `figure_rg_md`, `figure_rg_interp`, `figure_rg_dist_kld` / `figure_rg_dist` | `rg_vs_temp.png`, `rg_interp.png`, `rg_dist_kld.png` | Does mean Rg track temperature, and are the full P(Rg) distributions close? |
| `fig_dssp.py` | `figure_ss_profile`, `figure_ss_parity`, `figure_ss_mean_parity` | `ss_profile.png`, `ss_parity.png`, `ss_mean_parity.png` | Is secondary structure right per residue — or at least in aggregate? |
| `fig_states.py` | `figure_state_heatmap`, `figure_state_panel` | `state_heatmap.png`, `state_panel.png` | Does the ensemble change by weight moving between states, or by states changing internally? |

Sources: [figures/README.md](validation/figures/README.md#L13-L25)

### SPIB landscape and state-population parity

`figure_spib` draws two panels. Panel A shows the free energy, state projection and population profile in the latent space — **one row per ensemble**, with the Validation MD row dropped automatically when no `validation.pkl` exists. Panel B is the state-population parity: per-(temperature, state) populations of Training MD and IDPAnneal, each against the reference, on a **broken axis** so rare states (down to 10⁻⁸ %) and the dominant one are readable in the same figure. Marker *shape* encodes method (`PARITY_MARKER`) because color is already spent on temperature — a point carries its identity even when a column is read on its own. `figure_fes_grid` then shows the same surfaces at every temperature on one shared free-energy scale, ensembles down and temperature across, so a color means the same k_BT everywhere.

Sources: [fig_spib.py](validation/figures/fig_spib.py#L1-L18), [fig_spib.py](validation/figures/fig_spib.py#L43-L52), [figures/README.md](validation/figures/README.md#L13-L18)

### Radius of gyration and the KL divergence

The Rg family produces two figures from **one reduction pass**. `load_rg` computes per-temperature mean/SEM per method plus a per-temperature P(Rg) histogram with a SEM band over replicas — and crucially builds **one shared bin grid spanning every method at the shared temperatures**, so histograms compare bin-by-bin and the KL divergence is mathematically defined. `figure_rg_md` compares model against MD at the temperatures the MD actually ran; `figure_rg_interp` shows every generated temperature, with **open markers where no MD reference exists** — making interpolation visible as interpolation. The trend line is deliberately conservative: `select_polynomial_degree` fits weighted by 1/SEM, scores by BIC, and picks the *simplest* degree within ΔBIC = 0.5 of the best — chosen from the validation MD alone, then applied unchanged to all methods so the guides are comparable. `figure_rg_dist_kld` stacks P(Rg) per temperature above KL(Validation ‖ model) bars computed from exactly those histograms, on a shared `KLD_YMAX = 0.08` ceiling with shaded small/moderate/large severity bands (a reading aid, not a test — KL has no universal significance threshold). The KL estimator floors empty bins with `eps = 1e-10` before renormalising, because one unvisited bin would otherwise send KL to infinity on a sampling artifact.

Sources: [fig_rg.py](validation/figures/fig_rg.py#L1-L23), [fig_rg.py](validation/figures/fig_rg.py#L734-L760), [fig_rg.py](validation/figures/fig_rg.py#L187-L226), [fig_rg.py](validation/figures/fig_rg.py#L260-L320), [fig_rg.py](validation/figures/fig_rg.py#L585-L628)

### Secondary structure

The DSSP family works at two granularities. `figure_ss_profile` plots helix, coil and beta fraction **at every residue**, one panel per class, each method a curve with a SEM band over replicas — structured regions visible as regions. `figure_ss_parity` then collapses this to model-vs-reference points, one per residue per temperature, while `figure_ss_mean_parity` averages over a chosen residue range, one point per temperature with error bars on both axes. The design rationale for the mean version is explicit: a disordered chain with one short helix pins most residues near zero, and those pinned points say nothing about whether *the helix* is right — hence the residue-range option.

Sources: [fig_dssp.py](validation/figures/fig_dssp.py#L1-L25), [figures/README.md](validation/figures/README.md#L19-L22)

### State-resolved view

The states family answers what an ensemble average *cannot*: an ensemble whose mean Rg falls with temperature can do so by every state contracting, or by weight moving from an extended state to a compact one — **different physics, same average**. `figure_state_heatmap` shows populations as a states × temperature grid on a decade/logit scale, with an off-ramp "none" color so an unvisited cell never reads as a tiny population, plus `rest_row` / `annotate` knobs to rescue a dominant row that saturates its color band. `figure_state_panel` takes one temperature apart: each state's population, mean Rg, and secondary structure — and it shows the identity that the ensemble curve *is* the population-weighted sum of the state curves rather than asserting it. Within this figure, color semantics separate the two mechanisms: a **population shift** (weight moving between states) versus an **intra-state shift** (change inside a state).

Sources: [fig_states.py](validation/figures/fig_states.py#L1-L24), [fig_states.py](validation/figures/fig_states.py#L40-L94), [fig_states.py](validation/figures/fig_states.py#L326-L353), [figures/README.md](validation/figures/README.md#L23-L25)

## The Design System: style.py

Every color, colormap and type size lives in **one place** (`style.py`) so panels stay consistent across all figure families. The semantic mapping is strict — a figure needing a variant overrides it locally rather than editing the shared module, so one figure's tuning cannot silently change another's:

| Token | Definition | Semantic role |
|-------|-----------|---------------|
| `cm_fessa` | blue → red sequential colormap | free energy |
| `cm_temp` | plasma | temperature — deliberately *not* fessa, so the two continuous scales are never confused |
| `STATE_PALETTE` | 12 mid-to-dark categorical colors | SPIB states, ranked by population |
| `METHOD_COLORS` | steel blue / burnt orange / slate | Training MD / IDPAnneal / Validation MD — the same identity wherever a method appears |
| `FS` | final physical point sizes (13 pt panel letters down to 5.6 pt stat notes) | type scale — a label's size says what *kind* of thing it is |

The rcParams encode publication constraints directly: Arial first with metric-compatible Linux fallbacks (Liberation Sans) so layout is identical either way; custom mathtext so inline math doesn't clash with surrounding Arial; 300 dpi; and **Type 42 (TrueType) fonts for PDF/PS** because journals reject Type 3 and its text cannot be selected or searched.

Sources: [style.py](validation/style.py#L1-L77), [style.py](validation/style.py#L80-L152), [fig_states.py](validation/figures/fig_states.py#L58-L77)

## Headless Rendering with validation_figs.py

For production use, `validation_figs.py` renders **every figure family for one run without a notebook**, switching matplotlib to the `Agg` backend and writing PNGs to `<gen-dir>/validation_figs/`. Each family is guarded independently — a `do()`/`group()` wrapper catches exceptions, prints `SKIP <name>: ...`, and lets the rest still render, so one underspecified panel never destroys the batch. The script reports the temperature situation up front (MD temps, generated temps, overlap), warns when generated temperatures don't cover every MD temperature, and skips paired panels entirely when there is no overlap at all.

| Flag | Purpose | Default |
|------|---------|---------|
| `--gen-dir` | a run's `generation_and_backmapping/` directory | required |
| `--label` | system label used in figure titles | required |
| `--seeds` | seeds present as `idpanneal_<seed>.pkl` | `0,42,123` |
| `--validation-dir` | the framework `validation/` dir (helpers, figures) | the script's own dir |
| `--first-resid` | residue number of the first residue in the pickles | `1` |
| `--resid-range` | `LO-HI` sub-region, in residue numbers | none |
| `--out-dir` | output directory | `<gen-dir>/validation_figs` |
| `--validation-pkl` | validation pickle filename under `--gen-dir` | `validation.pkl` |
| `--val-hold-out-training` | drop each validation cell's leading training-window frames at figure time | off |
| `--val-skip-frames` | manually drop N leading frames per validation cell | none |
| `--no-training` | omit Training MD from the Rg and secondary-structure figures | off |

The hold-out flags are the module's second degradation escape hatch: `_trim_validation` trims leading frames *in memory*, row-aligned across all properties in a cell, replicating what `--hold-out-training` would rebuild upstream — without rebuilding anything. This matters because a default `validation.pkl` covers the whole `traj_joined.nc`, which overlaps the training window.

> [!TIP]
> `--first-resid` and `--resid-range` are **residue numbers, not array indices**. A fragment numbered from 306 that occupies pickle positions 0–27 takes `(320, 333)`, *not* `(14, 27)`. Passing index-style ranges silently validates the wrong sub-region — the same convention applies inside `fig_dssp` directly.

A typical invocation, run in the pipeline's `idp-env`:

```bash
"$MAMBA_BIN" run -p learning_thermodynamics/tools/idp-env \
  python validation/validation_figs.py \
    --gen-dir <run>/generation_and_backmapping --label NAME \
    --seeds 0,42,123 --first-resid 1 [--resid-range LO-HI]
```

Sources: [validation_figs.py](validation/validation_figs.py#L1-L39), [validation_figs.py](validation/validation_figs.py#L41-L94), [validation_figs.py](validation/validation_figs.py#L96-L196), [README.md](validation/README.md#L63-L90), [README.md](validation/README.md#L45-L61)

## The Interactive Path: validation_examples.ipynb

The notebook in `notebooks/` runs **every figure over one system, in order**, with a markdown note on what each shows — it imports the same modules as the headless script, so the two entry points cannot drift apart. Its setup contract is minimal: set `GEN_DIR` in the first cell to a module-5 output directory (the one holding `training.pkl` and `idpanneal_<seed>.pkl`), and everything else follows. The notebook loads the raw pickles once at the top, prints the situation summary (common temperatures, state count, validation presence, frames per temperature), then passes the shared `raw` tuple into each family's loader — re-reading nothing.

The section sequence mirrors the headless renderer exactly: (1) SPIB landscape with a printed population-RMSE per method against the reference, plus the supplemental FES grid; (2) Rg against temperature with `train_temps`/`ood_temps` reported, then P(Rg) with the per-temperature KL divergence table; (3) secondary-structure profile, then per-residue and averaged parity; (4) the state heatmap and single-temperature panel. For interactive exploration this is the fastest route from pickles to judgment; for batch rendering of many runs, use the script.

Sources: [notebooks/README.md](validation/notebooks/README.md#L1-L12), [validation_examples.ipynb](validation/notebooks/validation_examples.ipynb#L42-L97), [validation_examples.ipynb](validation/notebooks/validation_examples.ipynb#L121-L181)

## Degradation Rules: What Happens When Data Is Missing

The module's robustness is systematic rather than ad hoc — every figure has a defined behavior for every missing input, and the renderer makes thin comparisons *visible* rather than silent:

| Situation | Behavior |
|-----------|----------|
| `validation.pkl` absent | every figure falls back to Training MD as reference; `rg_dist.png` drawn instead of `rg_dist_kld.png` |
| `--val-hold-out-training` / `--val-skip-frames` | leading frames trimmed in memory, per-cell and row-aligned — no rebuild needed |
| `--no-training` | Training MD removed from Rg/SS figures; SS parity reference switches to Validation MD |
| Generated temp the MD never ran | drawn on its own as open marker (interpolated / out-of-distribution) in `figure_rg_interp` |
| MD temp the generated ensemble does not cover | left out of the paired panels; a `NOTE` names the fix (re-sample at MD temps) |
| No MD/generated overlap at all | paired panels skipped with an explicit `WARNING` |

One upstream coupling to keep in mind: when a lag or beta scan leaves several SPIB runs in one directory, `spib_prefix` in `generation.yaml` must point to the run the model was trained on — otherwise the reference can be built in a different latent space than the model lives in, and backmapping accepts nothing. That is a module-5 concern (see [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping)), but it surfaces here as figures computed in the wrong coordinate system.

Sources: [validation_figs.py](validation/validation_figs.py#L41-L94), [validation_figs.py](validation/validation_figs.py#L96-L196), [README.md](validation/README.md#L19-L31), [README.md](validation/README.md#L45-L61)

## Where to Go Next

This page closes the pipeline's scientific loop. To understand where the pickles this module consumes come from, read [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping); the reaction coordinate that defines the shared latent space is built in [SPIB Reaction Coordinates and Metastable States](14-spib-reaction-coordinates-and-metastable-states) and consumed by the generator in [Thermodynamic Maps Generative Model](15-thermodynamic-maps-generative-model). For the directory layout this module assumes, see [Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow), and for the `generation.yaml` keys referenced above (`sample_temperatures`, `spib_prefix`), see [Configuration Reference](18-configuration-reference).