

This page covers the two resources in the AFM-LIS ecosystem that live **outside** this repository's Python scripts: **LIVIA**, a browser-based tool for interactive LIS analysis and visualization, and **FlyPredictome**, a large-scale database of protein-protein interaction (PPI) predictions in *Drosophila* scored with the LIS framework. If the CLI tools (`lis.py`, `lis_to_cxc.py`) are the "batch engine" of this project, LIVIA is its zero-install interactive front end, and FlyPredictome is the flagship scientific application built on top of the same scoring math.

## The AFM-LIS Ecosystem at a Glance

Before diving into each resource, it helps to see how they relate. The same prediction files (structures + PAE matrices from AlphaFold3, ColabFold, Boltz, Chai-1, or OpenFold3) can flow down three different paths depending on your needs: interactive analysis in the browser (LIVIA), batch scoring on your own machine (`lis.py` + `lis_to_cxc.py`), or lookup of pre-computed results (FlyPredictome, for fly proteins).

```mermaid
flowchart LR
    subgraph local["Your Computer"]
        IN["Prediction outputs<br/>(AF3 / ColabFold / Boltz /<br/>Chai-1 / OpenFold3)"]
        LIVIA["LIVIA<br/>browser-based analysis<br/>PAE/LIS/cLIS maps +<br/>ChimeraX/PyMOL scripts"]
        LIS["lis.py CLI<br/>CSV scores"]
        CXC["lis_to_cxc.py<br/>.cxc scripts<br/>(LIVIA convention colors)"]
    end
    subgraph web["Web Resources"]
        FP["FlyPredictome<br/>&gt;1.5M fly PPI predictions<br/>pre-scored with LIS"]
    end
    IN --> LIVIA
    IN --> LIS
    LIS --> CXC
    LIS -. "same LIS framework,<br/>applied at proteome scale" .-> FP
    LIVIA -. "shared visualization convention" .- CXC
```

Note the dashed connections: LIVIA and `lis_to_cxc.py` produce visually identical outputs by design (they share a color convention, detailed below), while FlyPredictome is not a tool you feed files into — it is a **database** you query, built by running the LIS framework over the fly proteome.

Sources: [README.md](/README.md#L149-L155), [README.md](/README.md#L233-L237), [lis_to_cxc.py](/lis_to_cxc.py#L44-L58)

## LIVIA: LIS Analysis in Your Browser

**LIVIA** stands for **L**ocal **I**nteraction **VI**sualization and **A**nalysis. It is hosted at [https://flyark.github.io/LIVIA/](https://flyark.github.io/LIVIA/) and is recommended in the README "for visual analysis with no installation required" — meaning you do not need Python, NumPy, or SciPy on your machine to use it. You simply open the page, **drag & drop your prediction files** onto it, and the tool computes and displays results interactively.

LIVIA supports **all platforms** that the CLI supports: AlphaFold3 (including the official *local* output and the AF3 Server layout), ColabFold/AlphaFold-Multimer, Boltz-1/2, Chai-1, and OpenFold3. Its capabilities map directly onto the concepts covered elsewhere in this documentation:

| Capability | What You Get | Related Concept |
|---|---|---|
| Drag & drop input | Prediction files (structure + confidence data) accepted from every supported platform | [Supported Platforms and Input Formats](3-supported-platforms-and-input-formats) |
| PAE map view | The raw predicted aligned error matrix, the input to all LIS math | [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math) |
| LIS map view | The PAE-transformed score map highlighting confident interface regions | [LIS and LIA: Original Dual-Metric Framework](6-lis-and-lia-original-dual-metric-framework) |
| cLIS map view | The contact-filtered version, showing only residue pairs in physical contact | [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean) |
| Script export | Ready-to-run ChimeraX/PyMOL visualization scripts for your structure | [ChimeraX Visualization Script Generation](16-chimerax-visualization-script-generation) |

A typical LIVIA session follows this flow:

```mermaid
flowchart TD
    A["Open https://flyark.github.io/LIVIA/"] --> B["Drag & drop prediction files<br/>(structure + PAE/confidence files)"]
    B --> C["LIVIA parses files<br/>in your browser"]
    C --> D["Inspect PAE map<br/>(raw errors)"]
    C --> E["Inspect LIS map<br/>(confident interface)"]
    C --> F["Inspect cLIS map<br/>(contact-filtered interface)"]
    D & E & F --> G["Export ChimeraX / PyMOL script<br/>to visualize LIR/cLIR residues"]
    G --> H["Open script in ChimeraX or PyMOL<br/>for publication-quality figures"]
```

The project also provides a dedicated [step-by-step LIVIA tutorial](https://flyark.github.io/LIVIA/tutorials.html) and its own [GitHub repository](https://github.com/flyark/LIVIA) for source code and issues.

> [!TIP]
> The most important design property of LIVIA is that **all analysis runs locally in your browser — no data leaves your device**. The web page is not a server that uploads your files; the computations happen client-side in JavaScript. This makes LIVIA safe for unpublished structures, embargoed collaborators' data, or any confidential prediction output — a genuinely different privacy profile from typical "upload and analyze" web services.

Sources: [README.md](/README.md#L149-L155), [README.md](/README.md#L113)

## The "LIVIA Convention": A Shared Visualization Language

LIVIA is not isolated from the command-line tools — it is the **reference implementation** for how LIS results are rendered. The `lis_to_cxc.py` script, which generates ChimeraX `.cxc` scripts from `lis.py` CSV output, explicitly adopts what its code calls the "LIVIA convention": interface residues are colored **per-chain**, so chain A keeps one consistent color across every chain pair it appears in, even in multi-chain folds with interfaces A–B, A–C, and B–C.

The default color palette is documented as "matches the LIVIA web tool":

| Role | Chain i | Chain j |
|---|---|---|
| LIR residues (confident interface, light shade) | `#80CBC4` light teal | `#FFAB91` light orange |
| cLIR residues (contact-filtered, full shade) | `#00897B` dark teal | `#E64A19` dark red |

For folds with 3 or more chains, additional chains cycle through the standard `tab10` matplotlib color set. The practical consequence for you as a user: a figure made interactively in LIVIA and a figure made via `lis.py` → `lis_to_cxc.py` → ChimeraX will use **the same colors**, so visual results are consistent no matter which path you chose.

The README positions the two paths as complements: LIVIA is for interactive, single-prediction visual analysis, while `lis_to_cxc.py` exists "for large screens" — generating per-fold scripts in bulk "directly from a `lis.py` CSV — no web tool needed." A quick comparison:

| Aspect | LIVIA (web tool) | `lis.py` + `lis_to_cxc.py` (CLI) |
|---|---|---|
| Installation | None — runs in the browser | Python ≥ 3.8 with NumPy and SciPy |
| Scale | One prediction at a time, interactively | Batch folders, zips, thousands of models |
| Output | On-screen PAE/LIS/cLIS maps + exportable scripts | CSV score tables + bulk `.cxc` script files |
| Data privacy | All computation client-side; nothing uploaded | Everything stays on your machine |
| Same look? | Yes — shared per-chain palette | Yes — "matches the LIVIA web tool" |

> [!TIP]
> When preparing figures for a paper or slide deck, you can start in LIVIA to find the interesting interface quickly, then reproduce the exact same coloring at scale with `lis_to_cxc.py` — the matching palette guarantees visual continuity between exploratory and final renders. ChimeraX even supports transparent-background exports (`save myfigure.png transparentBackground true`), a command included as a comment in every generated `.cxc` file.

Sources: [lis_to_cxc.py](/lis_to_cxc.py#L44-L58), [lis_to_cxc.py](/lis_to_cxc.py#L113-L118), [README.md](/README.md#L157-L187)

## FlyPredictome: LIS Scores at Drosophila Scale

**FlyPredictome** is the large-scale scientific application of the LIS framework: a structural atlas of predicted protein-protein interactions in the fruit fly *Drosophila*, available at [www.flyrnai.org/tools/fly_predictome/web/](https://www.flyrnai.org/tools/fly_predictome/web/). Unlike LIVIA, you do not supply files to it — FlyPredictome already contains **more than 1.5 million AlphaFold-Multimer PPI predictions, each scored with the LIS framework**, so you can simply look up whether a fly protein pair of interest has a confident predicted interaction.

The repository carries the project's identity in several concrete ways:

- **The headline figure** `Figure1_FlyPredictome.svg` in the repository root is Figure 1 from the FlyPredictome paper. Panel (A) shows the iLIS calculation scheme — how the Local Interaction Area (LIA) map is filtered by direct contacts into a cLIA map, and how LIS and cLIS combine as `iLIS = √(LIS × cLIS)` — while panels (B–I) demonstrate iLIS identifying true positive interactions.

![Figure1_FlyPredictome](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

- **The recommended citation** for the iLIS metric is the FlyPredictome paper itself: Kim et al (2026), *FlyPredictome: a structural atlas of predicted protein-protein interactions in Drosophila*, bioRxiv.
- **The flagship threshold** was calibrated with fly data: the recommended iLIS cutoff of **≥ 0.223** was established using large-scale yeast-two-hybrid (Y2H) reference sets including the fly reference set (Tang et al., 2023), alongside yeast and human sets.

For a beginner, the takeaway is this: the same numbers you can compute locally with `lis.py` (and see rendered in LIVIA) are the numbers that populate FlyPredictome at proteome scale. If you work on *Drosophila*, checking FlyPredictome first may save you an entire prediction-and-scoring run; if you work on another organism or unpublished proteins, LIVIA and the CLI bring the identical framework to your own files.

Sources: [README.md](/README.md#L233-L237), [README.md](/README.md#L19-L21), [README.md](/README.md#L226-L230), [README.md](/README.md#L60-L66)

## Where to Go Next

The natural reading path depends on what you want to do after this page:

- To understand **what the numbers mean** before interpreting LIVIA's maps or FlyPredictome's scores, read [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds), then the underlying metric definitions in [iLIS: Contact-Filtered Geometric Mean](7-ilis-contact-filtered-geometric-mean).
- To understand **what happens inside the box** when LIVIA or `lis.py` processes your files, follow the pipeline walkthrough in [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview).
- To go deeper into the **script-export workflow** that LIVIA and `lis_to_cxc.py` share, continue to [ChimeraX Visualization Script Generation](16-chimerax-visualization-script-generation).
- To decode the **CSV columns** that `lis_to_cxc.py` consumes (and that mirror LIVIA's computed metrics), see [CSV Output Column Reference](17-csv-output-column-reference).
- For the **historical connection** — how the interactive notebooks in this repo evolved into the single-metric iLIS used by FlyPredictome — see [Notebooks and Metric Evolution History](18-notebooks-and-metric-evolution-history).

For a quick hands-on start with LIVIA itself, the official [LIVIA tutorial](https://flyark.github.io/LIVIA/tutorials.html) walks through a drag-and-drop session step by step, and the tool's source lives in the [LIVIA GitHub repository](https://github.com/flyark/LIVIA).
