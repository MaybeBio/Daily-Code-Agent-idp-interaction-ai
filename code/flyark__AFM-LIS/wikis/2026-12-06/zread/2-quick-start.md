

This page gets you from zero to your first **Local Interaction Score (LIS)** result in about five minutes. You will install two Python dependencies, point the single command-line tool `lis.py` at a folder (or zip archive) of structure-prediction outputs, and receive a CSV file that scores every chain pair in every predicted model. No configuration files, no flags required for the happy path — the tool auto-detects which prediction platform (AlphaFold3, ColabFold, Boltz, Chai-1, OpenFold3) produced your data.

Sources: [README.md](README.md#L79-L88), [lis.py](lis.py#L1-L12)

## What You Will Accomplish

The entire Quick Start is three shell commands: one to install dependencies, one to score your predictions, and (optionally) one to turn the scores into ChimeraX visualizations. Everything in between — file scanning, platform detection, structure/PAE pairing, and metric computation — happens automatically inside `lis.py`.

![Figure1_FlyPredictome](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

```mermaid
flowchart TD
    A["Step 1<br/>Install: Python 3.8+<br/>pip install numpy scipy"] --> B["Step 2<br/>Collect prediction outputs<br/>in one folder or zip"]
    B --> C["python lis.py /path/to/predictions/"]
    C --> D["Scan files + auto-detect platform"]
    D --> E["Pair each structure<br/>with its PAE matrix"]
    E --> F["Compute LIS / cLIS / iLIS<br/>per chain pair, per model"]
    F --> G["Step 3<br/>Open *_lis_analysis.csv<br/>(iLIS ≥ 0.223 ⇒ confident)"]
    G --> H["Optional<br/>python lis_to_cxc.py<br/>→ ChimeraX .cxc scripts"]
```

Sources: [README.md](README.md#L85-L103), [lis_to_cxc.py](lis_to_cxc.py#L1-L18)

## Which Tool Should You Use?

AFM-LIS ships one recommended batch tool and several alternatives. For a first run, `lis.py` is the right choice: it has the fewest dependencies and requires no notebook server.

| Tool | Best for | Dependencies |
|------|----------|--------------|
| `python lis.py <path>` | Batch scoring → CSV (recommended) | Python ≥ 3.8, NumPy, SciPy |
| `python lis_to_cxc.py` | ChimeraX `.cxc` visualization scripts from a `lis.py` CSV | Same as `lis.py` |
| [LIVIA web tool](https://flyark.github.io/LIVIA/) | Drag-and-drop visual analysis, no installation | None — runs entirely in your browser |
| `lis_analysis_colabfold.py` | Standalone ColabFold-only scoring script (legacy/simple) | pandas, Biopython, NumPy, SciPy |
| `seq_extract.py` | Deduplicated FASTA extraction from ColabFold PDB folders | Python 3 standard library only |

Sources: [README.md](README.md#L149-L163), [lis_analysis_colabfold.py](lis_analysis_colabfold.py#L1-L8), [seq_extract.py](seq_extract.py#L1-L13)

## Step 1: Install Prerequisites

`lis.py` is deliberately dependency-light — a single self-contained script that imports only NumPy and SciPy beyond the standard library. If your environment has Python 3.8 or newer, one pip command completes the setup.

```bash
git clone https://github.com/flyark/AFM-LIS.git
cd AFM-LIS
pip install numpy scipy
```

| Requirement | Minimum version | Used for |
|-------------|-----------------|----------|
| Python | 3.8 | The `lis.py`, `lis_to_cxc.py`, and test scripts |
| NumPy | latest | PAE matrix math, distance computation |
| SciPy | latest | `pdist` / `squareform` Cβ distance calculations |

Sources: [README.md](README.md#L218-L223), [lis.py](lis.py#L24-L43)

## Step 2: Run Your First Scoring Job

Place all outputs from one prediction job (or many) into a folder, or keep them zipped — `lis.py` reads zip, `.tar.zstd`, and transparently decompresses `.gz`/`.xz` files on the fly. Then run:

```bash
# Basic usage — auto-detects platform, processes all models
python lis.py /path/to/prediction_folder/

# Process a zip archive instead of a folder
python lis.py alphafold3_output.zip
```

That is the whole command. The tool scans filenames, identifies the platform, pairs every structure file with its PAE matrix, and starts scoring. The filename patterns it recognizes out of the box:

| Platform | Recognized files (auto-detected) |
|----------|----------------------------------|
| AlphaFold3 | `*_model_N.cif` + `*_full_data_N.json` + `*_summary_confidences_N.json` (also the official *local* layout) |
| ColabFold | `*_unrelaxed_rank_N*.pdb` + `*_scores_rank_N*.json` |
| AlphaPulldown | `ranked_N.pdb` / `unrelaxed_model_N_*.pdb` + `pae_model_N_*.json` + confidence JSONs |
| Boltz | `*.pdb/.cif` + `confidence_*.json` + `pae_*.npz` |
| Chai-1 | `pred.rank_N.cif` + `scores.model_idx_N.json` + `pae.*.npy/.npz` |
| OpenFold3 | `result_sample_N_model.pdb` + `result_sample_N_confidences*.json` |
| Generic | any `.pdb`/`.cif` paired with a PAE `.json` |

> [!TIP]
> If auto-detection cannot place your files, drop a `lis.json` manifest into the prediction folder declaring globs like `{"structure": "*_model.cif", "pae": "*_confidences.json", "pae_key": "pae"}` — it is checked *before* auto-detection and needs no code changes. Details in [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration).

Sources: [README.md](README.md#L85-L120), [lis.py](lis.py#L2993-L3011)

## Step 3: Read the Terminal Output

As the job runs, you will see the pipeline announce each stage. Understanding these four lines tells you exactly what the tool did — and helps you diagnose the rare failure:

```text
[LIS] Scanning files from: /path/to/prediction_folder/
[LIS] Found 42 files
[LIS] Platform: AlphaFold3
[LIS] 3 model(s) found
[LIS] ██████████░░░░░░ 40% (2/5) 4s elapsed, ETA 6s | dimer_AB rank_0 OK
[LIS] 5 done in 10.2s — /path/to/prediction_folder/prediction_folder_lis_analysis.csv
```

Internally this is a four-stage architecture, all inside one script:

```mermaid
flowchart LR
    subgraph Input["Input layer"]
        P1["folder / zip /<br/>tar.zstd"]
        P2["lis.json manifest<br/>(optional)"]
    end
    subgraph Engine["lis.py pipeline"]
        S["scan_files()<br/>filename listing only"] --> D["detect_platform()<br/>or --platform override"]
        D --> F["find_models()<br/>structure + PAE pairing"]
        F --> C["per-model compute<br/>numpy + scipy"]
    end
    subgraph Out["Output layer"]
        CSV["incremental CSV append<br/>→ sorted at the end"]
    end
    P1 --> S
    P2 --> D
    C --> CSV
```

> [!TIP]
> The CSV is written **incrementally, one model at a time**, and rerunning the same command skips every `(name, rank)` pair already present in the output. This means you can safely interrupt a large batch with Ctrl+C and simply re-run the identical command — it resumes where it left off, then re-sorts the final CSV.

Sources: [lis.py](lis.py#L2820-L2894), [lis.py](lis.py#L2896-L2962)

## Step 4: Inspect the Results CSV

Unless you pass `--output`, the results land next to your input as `<input_basename>_lis_analysis.csv` — scoring `alphafold3_output.zip` produces `alphafold3_output_lis_analysis.csv`. Each row is one chain pair from one model, with the headline column being **iLIS**: a single robust score that is high only when a broad confident interface (`LIS`) *and* direct physical contacts (`cLIS`) are both present, since `iLIS = √(LIS × cLIS)`. As a first pass, treat **iLIS ≥ 0.223** as the published high-confidence cutoff.

| Column group | What it answers |
|--------------|-----------------|
| `name`, `rank`, `model`, `chain_i`, `chain_j` | Which prediction, which rank, which chain pair |
| `iLIS`, `iLIA`, `iLISA` | The recommended integrated scores (start here) |
| `LIS`, `cLIS`, `LIA`, `cLIA` | The component metrics behind iLIS |
| `ipSAE`, `actifpTM`, `ipTM`, `pTM`, `pLDDT*` | Companion confidence metrics for cross-checking |
| `LIR_*`, `cLIR_*`, `LIR_indices_*` | Which residues form the interface (for visualization) |
| `structure_file` | The model file the row was computed from |

The full 44-column schema is documented in [CSV Output Column Reference](17-csv-output-column-reference), and how to turn numbers into biological calls in [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds).

Sources: [README.md](README.md#L190-L215), [lis.py](lis.py#L65-L72), [lis.py](lis.py#L2865-L2873)

## Essential CLI Options

The default run needs no flags, but these four cover the most common beginner needs. Every option also appears in `python lis.py --help`.

| Flag | Default | When to use |
|------|---------|-------------|
| `-o FILE` / `--output` | `<input>_lis_analysis.csv` | Choose your own results filename |
| `-w N` / `--workers` | 1 | Parallelize across N CPU cores (folders only — zips always run sequentially) |
| `-d DIR` / `--output-dir` | input folder | Write the CSV somewhere else |
| `-v` / `--verbose` | off | Print full error details for failed predictions |
| `--no-skip-existing` | resume mode | Force full reprocessing, ignoring previous results |
| `--pae-cutoff` / `--cb-cutoff` | 12 Å / 8 Å | Change the confidence/contact definitions (rarely needed) |

Sources: [README.md](README.md#L92-L103), [lis.py](lis.py#L3013-L3037)

## Verify Your Installation with the Built-in Test

Before trusting results on your own data, you can validate the whole pipeline in one command. The test suite constructs a synthetic minimal AlphaFold3 dimer fixture, runs `lis.py` on it end-to-end, and asserts that a positive iLIS comes out the other side:

```bash
python tests/test_local_af3.py    # exit 0 = all checks pass
```

If this prints a series of `ok` lines and exits cleanly, your Python/NumPy/SciPy environment is fully capable of running real analyses.

Sources: [test_local_af3.py](tests/test_local_af3.py#L1-L6), [test_local_af3.py](tests/test_local_af3.py#L54-L63)

## Optional Next Step: Visualize an Interface in ChimeraX

A CSV tells you *that* two chains interact; a picture shows you *where*. The companion script `lis_to_cxc.py` consumes your results CSV and emits one ChimeraX script per fold, which — when opened — loads the structure, colors interface residues, and annotates the scores:

```bash
# 1. Score a prediction (as above)
python lis.py prediction.zip -o results_lis_analysis.csv

# 2. Generate ChimeraX visualizations from the CSV
python lis_to_cxc.py --csv results_lis_analysis.csv --pdb-root . --out cxc/

# 3. Open any .cxc in ChimeraX (double-click)
```

By default, chain pairs scoring below the iLIS cutoff of 0.223 are filtered out; pass `--ilis-cutoff 0` to keep everything. The full flag set (`--top-n`, `--pairs`, `--metadata`, …) is covered in [ChimeraX Visualization Script Generation](16-chimerax-visualization-script-generation).

Sources: [README.md](README.md#L157-L179), [lis_to_cxc.py](lis_to_cxc.py#L1-L18), [lis_to_cxc.py](lis_to_cxc.py#L51-L58)

## Suggested Reading Progression

You have now scored predictions and (optionally) visualized an interface. The natural next steps in this documentation set:

- Want to understand *what the numbers mean* before drawing conclusions? → [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds)
- Your files were not auto-detected, or you want to see every accepted layout? → [Supported Platforms and Input Formats](3-supported-platforms-and-input-formats) and [Platform Auto-Detection Strategies](10-platform-auto-detection-strategies)
- Curious what happens between your command and the CSV? → [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview)
- Need to script against the output? → [CSV Output Column Reference](17-csv-output-column-reference)
- Prefer a zero-install, browser-based walkthrough of the same metrics? → [LIVIA Web Tool and FlyPredictome](20-livia-web-tool-and-flypredictome)
