

AFM-LIS works by reading the raw outputs of protein-complex structure predictors and computing interface confidence metrics from them. This page answers two beginner questions precisely: **which prediction tools can I use to generate the data**, and **what files does `lis.py` expect to find**. Everything here concerns inputs and platform recognition only — scoring math and CSV columns are covered by later catalog pages. The repository officially supports AlphaFold3, ColabFold/AlphaFold-Multimer, Boltz, Chai-1, and OpenFold3, with additional readers for AlphaPulldown, Protenix-v2, and ESMFold2 outputs.

![Figure 1 — iLIS calculation scheme from the FlyPredictome paper](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

Sources: [README.md](README.md#L1-L20), [lis.py](lis.py#L5-L9)

## Supported Platforms at a Glance

Every platform below is *auto-detected*: you point `lis.py` at a folder or archive, and it identifies the layout from filenames alone — no flags required. The table lists the canonical name each platform maps to internally, which you will also see in error messages and in the `--platform` flag choices.

| Platform | Typical origin tool | Structure file | Confidence / PAE file | Notes |
|---|---|---|---|---|
| AlphaFold3 (`alphafold3`) | AlphaFold 3 web/CLI, AF3 Server, local AF3, Tamarind | `*_model_N.cif`, `model.cif` | `*_full_data_N.json`, `*_summary_confidences_N.json`, `confidences.json` | Covers 4 layout variants, incl. Protenix-v2 (routed here) |
| ColabFold (`colabfold`) | ColabFold / AlphaFold-Multimer | `*_unrelaxed_rank_N.pdb/.cif` | `*_scores_rank_N.json` (PAE under `pae` key) | Zero-padded ranks (`rank_001`) handled |
| AlphaPulldown (`alphapulldown`) | AlphaPulldown (AF-Multimer) | `unrelaxed_*` / `relaxed_*` / `ranked_N.pdb` | `pae_*.json`, `confidence_*.json`, `ranking_debug.json` | ipTM/pTM columns stay empty (live only in `.pkl`) |
| Boltz (`boltz`) | Boltz-1/2 | `*_model_N.pdb/.cif` | `confidence_*.json`, `pae_*_model_N.npz` | PAE read from `.npz` or confidence JSON |
| Chai-1 (`chai`) | Chai-1 | `pred.rank_N.cif` / `pred.model_idx_N.cif` | `scores.rank_N.json`, `pae.rank_N.npy/.npz` | Scalars may be wrapped in 1-element arrays |
| OpenFold3 (`openfold3`) | OpenFold3 (Tamarind layout) | `result_sample_N_model.pdb` | `result_sample_N_confidences.json` | Distinguished from Tamarind AF3 via `experiment_config.json` |
| ESMFold2 (`esmfold2` / `esmfold2_native`) | EvolutionaryScale biohub API | `*_model.pdb` or any `.pdb/.cif` | `*_pae.json` or any `.npy/.npz` | Native mode is filename-agnostic (folder-per-pair) |
| Generic (`generic`) | Anything else | any `.pdb` / `.cif` | any JSON/`.npz` carrying a PAE matrix | Best-effort name→index→positional pairing |

Sources: [README.md](README.md#L150-L156), [lis.py](lis.py#L5-L9), [lis.py](lis.py#L269-L398)

> [!TIP]
> AlphaFold-Multimer users: with AlphaPulldown outputs, the CSV's `ipTM`/`pTM` columns will be empty by design — those scalars only exist inside `result_*.pkl`, which the tool deliberately skips. The PAE-derived metrics (`iLIS`, `cLIS`, `ipSAE`) are the intended screening signals there.

## What `lis.py` Accepts as Input: Containers and Compression

You never need to unpack anything manually. The scanner accepts a **plain folder** (walked recursively), a **`.zip` file** (including zips nested inside zips, which are transparently extracted), and **`.tar.zstd` / `.tar.zst` archives** (decompressed via the `zstd` command-line tool into a temp directory). On top of that, individual files compressed with **`.gz` or `.xz`** — e.g. `model.cif.gz` — are decompressed in memory on read, and the `.gz`/`.xz` suffix is stripped from filenames before pattern matching, so detection rules never see the compression extension.

```mermaid
flowchart TD
    A["Your input: folder / .zip / .tar.zstd"] --> B["scan_files<br/>flatten contents, strip .gz/.xz"]
    B --> C{"lis.json manifest<br/>in the inputs?"}
    C -- "yes" --> D["Declared models<br/>globs or explicit list"]
    C -- "no" --> E["detect_platform<br/>filename pattern matching"]
    E --> F{"Layout recognized?"}
    F -- "yes" --> G["Platform-specific finder<br/>pairs each structure with its PAE"]
    F -- "no" --> H["Generic finder<br/>best-effort pairing"]
    D --> I["extract_pae<br/>.json / .npy / .npz / .pkl*"]
    G --> I
    H --> I
    I --> J["One CSV row per model"]
```

The unit of work is a **model**: one structure file paired with one PAE-carrying file. `find_models` scans the flattened file list and yields exactly these `(name, rank, model, structure, pae, scores, format)` tuples — grouping and averaging across models is intentionally not done here.

Sources: [lis.py](lis.py#L97-L131), [lis.py](lis.py#L133-L160), [lis.py](lis.py#L179-L222), [lis.py](lis.py#L390-L427)

## How Auto-Detection Recognizes Each Platform

Detection is a fixed sequence of filename checks — the **first** pattern that matches wins. The order encodes real disambiguation logic worth knowing when you mix outputs in one folder. AlphaPulldown is checked *before* Boltz because both produce `confidence_*.json` files; the bare `*_confidences.json` local-AF3 layout is checked *last* so it can only claim folders every other detector rejected.

| Order | Platform | Triggering filename patterns (all must co-occur unless noted) |
|---|---|---|
| 1 | Tamarind AF3 / OpenFold3 | `result_sample_N_model.pdb` **and** `result_sample_N_confidences.json`; → OpenFold3 if `experiment_config.json` has `of3` in `inference_ckpt_path` |
| 2 | Standard AlphaFold3 | `*_model_N.cif` + `*_summary_confidences_N.json` + `*_full_data_N.json` |
| 3 | Protenix-v2 | `*_sample_N.cif` + `*_summary_confidence_sample_N.json` + `*_full_data_sample_N.json` → processed via the AF3 path |
| 4 | AF3 Server | `seed-N_sample-M/model.cif` + `seed-N_sample-M/confidences.json` |
| 5 | ColabFold | `*_unrelaxed_rank_N.pdb/.cif` + `*_scores_rank_N.json` |
| 6 | AlphaPulldown | `pae_model_N_*.json` + `confidence_model_N_*.json` |
| 7 | Boltz | `confidence_*.json` + any `.cif`/`.pdb` |
| 8 | Chai-1 | `pred.rank_N.cif` or `pred.model_idx_N.cif` (scores `.json`/`.npz` optional) |
| 9 | ESMFold2 (API) | `*_model.pdb` + `*_pae.json` |
| 10 | ESMFold2 native | Any folder containing a structure (`.pdb/.cif`, +`.gz/.xz`) **and** a PAE array (`.npy`/`.npz`) |
| 11 | Local AlphaFold3 | `*_model.cif` + `*_confidences.json` + `*_summary_confidences.json` (name-prefixed, no `_N` index) |
| 12 | Generic | Fallback for anything unmatched |

If detection lands on `generic`, the finder still tries hard: obvious non-PAE JSONs (`*_data.json` inputs, ranking/summary/config files) are excluded from the candidate pool, pairing follows name → numeric-index → positional order, and if the chosen JSON has no readable PAE, remaining candidates are probed for one that does.

Sources: [lis.py](lis.py#L269-L317), [lis.py](lis.py#L321-L398), [lis.py](lis.py#L920-L963)

> [!TIP]
> Naming matters more than content: detection never opens your structure files to guess the platform — it reads filenames only. If your AF3 files were renamed, the folder will silently classify as `generic`. Check the first line of `lis.py`'s console output (or pass `--platform`) when results look off.

## The Two Ingredients: Structure Files and PAE Carriers

Regardless of platform, every analysis needs the same pair of ingredients. **Structure files** carry the 3-D coordinates used to compute residue–residue contacts: accepted extensions are `.pdb` and `.cif` (optionally `.gz`/`.xz`-compressed). **PAE files** carry the Predicted Aligned Error matrix — the confidence grid the entire LIS framework transforms — and come in three container types: JSON (the most common), NumPy arrays (`.npy`, `.npz`), and pickles (`.pkl`, restricted). Confidence JSONs additionally supply scalar scores (`ptm`, `iptm`, `chain_pair_iptm`, per-residue pLDDT) that enrich the CSV.

Sources: [lis.py](lis.py#L1055-L1070), [lis.py](lis.py#L1243-L1260), [README.md](README.md#L8-L14)

## PAE Carriers: JSON Keys, `.npy`, `.npz`, and `.pkl`

The extractor tries known JSON keys in a fixed priority order, so you rarely need to care which key your platform uses. Flat (1-D) matrices are reshaped to N×N via a perfect-square check, and 3-D arrays are unwrapped to their first slice.

| Carrier | Key / layout | Used by |
|---|---|---|
| JSON | `pae` (nested list or flat N²) | AF3 full_data, ColabFold scores |
| JSON | `predicted_aligned_error` (list-of-lists, or list-of-dict "AlphaFold DB" style) | AlphaFold DB, generic AF2 exports |
| JSON | `pae_matrix` / `predicted_aligned_error_matrix` | Boltz confidence JSON |
| JSON | `pde` (list, or flat N²) | Tamarind AF3 / OpenFold3 confidences |
| JSON | `token_pair_pae` | Protenix-v2 |
| `.npy` | raw 2-D array (3-D → first slice) | Chai-1 |
| `.npz` | `pae` key, else first array with ndim ≥ 2 | Boltz, Chai-1 |
| `.pkl` | `predicted_aligned_error` (+ `pae`/`pae_matrix` fallbacks) | Raw AF2/AF-Multimer `result_*.pkl` — **manifest + `--allow-pickle` required** |

The pickle path is deliberately hard to reach: auto-detection never selects a pickle, the manifest must explicitly name it as the `pae` file, and you must pass `--allow-pickle` on the command line. This is a security boundary, not a convenience feature — unpickling executes arbitrary code, so only enable it for `result_*.pkl` files you produced yourself. In most AF2 pipelines an equivalent JSON PAE already sits next to the pickle, which needs no flag at all.

Sources: [lis.py](lis.py#L1055-L1130), [lis.py](lis.py#L1132-L1233), [README.md](README.md#L185-L193)

## The Escape Hatch: Declaring Your Layout with `lis.json`

When auto-detection fails — custom pipelines, irregular filenames, higher-order complexes, mixed sub-directories — drop a `lis.json` (or `lis_manifest.json`) into the prediction folder, or pass `--manifest path/to/lis.json`. Globs match filenames relative to the manifest's folder. The manifest is consulted *before* auto-detection and overrides it.

| Field | Meaning |
|---|---|
| `structure` | Filename glob for structure files (`.cif`/`.pdb`) |
| `pae` | Filename glob for PAE files |
| `summary` | Filename glob for confidence/scores files |
| `pae_key` | JSON key holding the PAE when it's non-standard |
| `platform` | Force a specific finder (same values as `--platform`) |
| `models` | Explicit `[{name, structure, pae, summary}]` list for full control |

Two modes exist. **Glob mode** pairs one PAE per matched structure automatically — e.g. `{"structure": "*_model.cif", "pae": "*_confidences.json", "pae_key": "pae"}`. **Explicit `models` mode** names every file of every model, which is the right choice for irregular layouts or higher-order complexes; pairing a `pae` with a `.pkl` there is also what unlocks the pickle path described above.

Sources: [lis.py](lis.py#L965-L1048), [README.md](README.md#L158-L183)

## Quick Checklist: Am I Ready to Run?

Before invoking `python lis.py <path>`, confirm three things: your input is a folder, `.zip`, or `.tar.zstd`; it contains at least one structure file (`.pdb`/`.cif`, compressed variants fine) and one PAE carrier per model (JSON/`.npy`/`.npz`); and filenames match one of the documented patterns — or you've added a `lis.json`. Each detected model then becomes one row of the output CSV, sorted by name and rank.

Sources: [lis.py](lis.py#L133-L160), [lis.py](lis.py#L89-L95), [README.md](README.md#L118-L156)

## Where to Go Next

You now know what to feed the tool. Logical next steps in this catalog: score your first folder hands-on with [Quick Start](2-quick-start), then learn what the numbers mean in [Interpreting Scores and Thresholds](4-interpreting-scores-and-thresholds). If you want the machinery behind this page, continue into the Deep Dive: the full input→CSV flow is dissected in [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview), the exact matching logic in [Platform Auto-Detection Strategies](10-platform-auto-detection-strategies), and manifest/model enumeration in [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration). Column-by-column CSV details live in [CSV Output Column Reference](17-csv-output-column-reference).