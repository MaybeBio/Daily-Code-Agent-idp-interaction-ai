

The `tutorial.ipynb` notebook is the fastest path from a raw protein sequence to quantitative LLPS (liquid–liquid phase separation) predictions in LLPS_Predict. Instead of invoking training or evaluation scripts, it demonstrates the repository's **library-first usage mode**: you load a pretrained ensemble checkpoint, prepare two complementary sequence representations, and call one high-level function per analytical task. This page walks through the notebook's three concrete use cases — protein-level propensity scoring, residue-level critical region profiling, and in-silico mutagenesis — exactly as they are laid out in the notebook, so a beginner can reproduce every cell end to end on a GPU (the notebook was authored in Google Colab with a T4 accelerator).
Sources: [README.md](README.md#L34-L40), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L2-L17)

## The Notebook at a Glance

The notebook is organized as four sequential blocks: **Installation**, **LLPS Propensity Scores**, **Critical Regions**, and **Mutagenesis Analysis**. The first block is one-time environment preparation; the remaining three are independent use cases that share a common input convention — every task consumes an amino-acid `sequence` string plus a structure-aware `saprotseq` string, and every task is a three-line pattern of *build model → prepare inputs → call scoring function*.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L360-L368), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L569-L577), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L710-L718)

```mermaid
flowchart TD
    A["Block 0: Installation<br/>git clone + pip install -r requirements.txt"] --> B["bash checkpoints/download_ckpts.sh<br/>→ 4 ensemble .pth checkpoints"]
    B --> C["Shared inputs:<br/>sequence + get_saprotseq(sequence)"]
    C --> D["Use Case 1: get_llps_score<br/>protein-level scores"]
    C --> E["Use Case 2: get_critical_region<br/>per-residue profile"]
    C --> F["Use Case 3: get_mutagenesis<br/>L x 20 heatmap"]
    D --> G["PS / PS-Self / PS-Part scalars"]
    E --> H["L scores + 0.5 threshold plot"]
    F --> I["Substitution heatmap via VOCABULARY"]
```

The high-level functions imported by the notebook (`get_llps_model`, `get_llps_score`, `get_critical_region`, `get_mutagenesis`) live in the `src/lib` package, which the README explicitly designates as the *"High-level functions for users"* layer — meaning the notebook exercises the same public API surface you would use in your own scripts.
Sources: [README.md](README.md#L48-L55), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L369-L387)

A compact view of the files this page touches:

```
├── checkpoints/
│   └── download_ckpts.sh          # one-time weight download (Hugging Face)
├── requirements.txt               # torch, transformers, esm, finches, ...
└── src/
    ├── notebooks/
    │   └── tutorial.ipynb         # ← the notebook documented here
    ├── lib/                       # user-facing API (imported by the notebook)
    │   ├── llps_model             # get_llps_model()
    │   ├── llps_score             # get_llps_score()
    │   ├── critical_region        # get_critical_region()
    │   └── mutagenesis            # get_mutagenesis()
    └── utils/
        ├── saprotseq.py           # get_saprotseq() — sequence → structure-aware tokens
        └── window.py              # VOCABULARY — the 20 substitution residues
```

Sources: [README.md](README.md#L41-L55), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L371-L380), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L1018-L1026)

## Block 0: Environment Setup and Checkpoint Download

The installation block runs three shell commands. First, clone the repository; second, install pinned dependencies from `requirements.txt` (the notebook output confirms torch, torchvision, transformers, scikit-learn, esm, httpx, pandas, numpy, PyYAML, tqdm, and a Git-installed `finches` package from idptools); third, execute the checkpoint script that pulls four ~159 MB `.pth` weight files from the project's Hugging Face repository into `checkpoints/trained_models`.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L52-L68), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L260-L350)

```mermaid
flowchart LR
    S1["1. git clone LLPS_Predict"] --> S2["2. pip install -r requirements.txt"]
    S2 --> S3["3. bash checkpoints/download_ckpts.sh"]
    S3 --> S4["checkpoints/trained_models ready<br/>→ proceed to use cases"]
```

Each downloaded checkpoint maps to exactly one model name used later by `get_llps_model(...)`. The download log even names them semantically: *first-step ensemble PS*, *second-step PS-Self*, *second-step PS-Part*, and *critical region*.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L277-L346), [README.md](README.md#L26-L32)

| Model name (API) | Checkpoint file | Download-log label | What it predicts |
|---|---|---|---|
| `ensemble` | `ensemble_baseline_h4_l1.pth` | first-step ensemble PS | Protein-level LLPS propensity |
| `ensemble_driver` | `ensemble_driver_baseline_h4_l1.pth` | second-step PS-Self | Propensity to drive homotypic LLPS |
| `ensemble_partner` | `ensemble_partner_baseline_h4_l1.pth` | second-step PS-Part | Propensity to act as an LLPS partner |
| `ensemble_critical_region` | `ensemble_critical_region_h4_l1.pth` | critical region model | Residue-level LLPS profile |

Sources: [README.md](README.md#L27-L30), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L278-L344)

**Before/after: what changes in your workspace**

| Stage | State of `checkpoints/` | Consequence |
|---|---|---|
| Before `download_ckpts.sh` | Script present, weights absent | `get_llps_model()` will fail to find project weights |
| After `download_ckpts.sh` | Four `*_h4_l1.pth` files in `trained_models` | All three use cases runnable; foundation models auto-cache on first inference |

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L346-L359), [README.md](README.md#L19-L32)

## Use Case 1: Protein-Level LLPS Propensity Scores

This use case answers the question *"how likely is this protein to phase separate?"* with three scalar scores. The cell imports the model factory `get_llps_model`, the scoring function `get_llps_score`, and the sequence converter `get_saprotseq`, then selects a device (`cuda` if available, otherwise `cpu`).
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L369-L387)

The input preparation step converts a plain amino-acid string into a **SaProt sequence** — a doubled-token representation where each residue is paired with a structure-derived 3Di token (e.g., `GFNQTQ...` becomes `GdFpNpQpTpQp...`). Note the inline comment: `get_saprotseq(sequence)` *requires an Internet connection*, because structure tokens are fetched from an external service.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L388-L418), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L603-L607)

The inference pattern is identical for all three models, differing only in the model name string:

```python
# model
model = get_llps_model('ensemble', local_files_only=False)
model = model.to(device)

# inference
score = get_llps_score(model, sequence, saprotseq)
```

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L429-L442), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L479-L492), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L529-L542)

The notebook demonstrates the two-stage architecture on a real 396-residue protein and prints the following verified outputs:

| Cell | Model name | Printed output | Interpretation |
|---|---|---|---|
| First-step | `ensemble` | `Predicted LLPS propensity: 0.9342018961906433` | Strong LLPS candidate |
| Second-step | `ensemble_driver` | `Predicted LLPS driver propensity: 0.5024207830429077` | Borderline homotypic driver |
| Second-step | `ensemble_partner` | `Predicted LLPS partner propensity: 0.44992321729660034` | Below-threshold partner |

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L460-L467), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L510-L517), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L551-L567)

```mermaid
flowchart LR
    SEQ["sequence (amino acids)"] --> SAP["get_saprotseq()"]
    SAP --> SSP["saprotseq (AA + 3Di tokens)"]
    SSP --> M1["ensemble"]
    SSP --> M2["ensemble_driver"]
    SSP --> M3["ensemble_partner"]
    M1 --> O1["PS score (0-1)"]
    M2 --> O2["PS-Self score"]
    M3 --> O3["PS-Part score"]
```

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L360-L368), [README.md](README.md#L27-L29)

> [!TIP]
> The notebook comments recommend `local_files_only=False` on the **first run** — this lets Hugging Face `transformers` download and cache the SaProt_650M_AF2 foundation backbone — and `local_files_only=True` on **subsequent runs** to skip redundant network calls. Every use-case cell in the notebook repeats this exact instruction verbatim. Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L431-L435), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L631-L635), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L772-L777)

## Use Case 2: Residue-Level Critical Regions

The second use case moves from one-score-per-protein to one-score-per-residue, identifying *which segments* of a protein drive phase separation. It loads the dedicated `ensemble_critical_region` checkpoint and calls `get_critical_region(model, sequence, saprotseq)`. The demo input is a 40-residue peptide, `GFNQTQSSAPWMGPNYGVQPPQGQNGSMLPNQPSGYRVAG`.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L578-L627)

Two sanity checks are printed immediately after inference: the returned score list has exactly the same length as the input sequence (40 → 40), and the values themselves are printed in full — they range from roughly 0.19 at the N-terminus up past 0.48 in the middle of the peptide, showing a clear position-dependent profile.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L628-L671)

The notebook then converts the continuous profile into a binary *critical region* mask with a hard threshold of **0.5** and plots both curves with matplotlib:

```python
# binarize the per-residue scores using the threshold 0.5
scores_binary = [1 if score > 0.5 else 0 for score in scores]

# plot scores
plt.plot(scores, label='LLPS score')
plt.plot(scores_binary, label='Critical region')
plt.legend()
plt.show()
```

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L673-L709)

| Aspect | Protein-level (Use Case 1) | Residue-level (Use Case 2) |
|---|---|---|
| Model name | `ensemble` / `ensemble_driver` / `ensemble_partner` | `ensemble_critical_region` |
| Function | `get_llps_score(...)` | `get_critical_region(...)` |
| Return value | Single float | List of floats, `len == len(sequence)` |
| Post-processing | None | Binarize at 0.5 → critical-region mask |

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L439-L442), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L639-L643)

## Use Case 3: In-Silico Mutagenesis Analysis

The third use case quantifies how **every possible single-point substitution** at **every position** would change the predicted LLPS propensity. It reuses the first-step `ensemble` model but calls `get_mutagenesis(model, sequence, saprotseq)` instead, wrapping the result in a NumPy array. The notebook explicitly verifies the output contract: for the same 40-residue peptide, the heatmap shape is `(40, 20)` — one row per sequence position, one column per substituted amino acid.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L719-L786)

Interpreting the heatmap: entries near `0.0` mean the substitution barely moves the prediction, negative values mean the substitution *reduces* LLPS propensity (i.e., the wild-type residue was promoting phase separation), and positive values mean the substitution would *increase* propensity.
Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L770-L1014)

Visualization uses `VOCABULARY` from `src.utils.window` — the canonical 20-residue substitution alphabet — to label the y-axis, and a diverging `PiYG` colormap fixed to `vmin=-1.0, vmax=1.0` so that the color scale is comparable across proteins:

```python
from src.utils.window import VOCABULARY

plt.figure(figsize=(12, 8))
plt.imshow(scores.transpose(), cmap='PiYG', vmin=-1.0, vmax=1.0)
plt.xlabel('Sequence position')
plt.ylabel('Substituted residue')
plt.yticks(np.arange(len(VOCABULARY)), VOCABULARY)
plt.colorbar()
plt.show()
```

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L1015-L1053)

> [!TIP]
> The three use cases are **independent cells** — each one re-imports its functions and re-loads its model — so you can run Critical Regions or Mutagenesis directly after the installation block without executing Use Case 1 first. All three share the same `(sequence, saprotseq)` input tuple, so once you have prepared inputs, switching tasks costs only a different `get_llps_model(...)` name and function call. Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L578-L596), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L719-L738)

## API Quick Reference

Everything the notebook calls, in one table — this is the complete public surface exercised by the tutorial:

| Function | Import path | Arguments | Returns | Used in |
|---|---|---|---|---|
| `get_llps_model(name, local_files_only)` | `src.lib.llps_model` | name: `ensemble`, `ensemble_driver`, `ensemble_partner`, or `ensemble_critical_region`; flag: `bool` | `nn.Module` (move to device with `.to(device)`) | All use cases |
| `get_saprotseq(sequence)` | `src.utils.saprotseq` | amino-acid `str` (needs Internet) | SaProt-style `str` with paired AA + 3Di tokens | All use cases |
| `get_llps_score(model, sequence, saprotseq)` | `src.lib.llps_score` | loaded model + two strings | Single propensity `float` | Use Case 1 |
| `get_critical_region(model, sequence, saprotseq)` | `src.lib.critical_region` | loaded model + two strings | List of per-residue floats, length `L` | Use Case 2 |
| `get_mutagenesis(model, sequence, saprotseq)` | `src.lib.mutagenesis` | loaded model + two strings | NumPy array of shape `(L, 20)` | Use Case 3 |

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L371-L380), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L581-L589), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L722-L731)

**Before/after: first run vs. cached run** — the only code difference between the first and every later invocation is one boolean, as annotated in all three model-loading cells:

| Scenario | Code | Behavior |
|---|---|---|
| First run (cold cache) | `get_llps_model('ensemble', local_files_only=False)` | Downloads/caches SaProt_650M_AF2 backbone, then loads the `.pth` head weights |
| Subsequent runs (warm cache) | `get_llps_model('ensemble', local_files_only=True)` | Loads everything from local cache — faster and offline-safe |

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L431-L435), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L772-L777)

## Troubleshooting Guide

| Symptom you will see | Root cause | Recommended action |
|---|---|---|
| `Some weights of EsmModel were not initialized from the model checkpoint at westlake-repl/SaProt_650M_AF2...` | Informational message from `transformers` while loading the fine-tuned checkpoint | **Expected and harmless** — appears in every inference cell; proceed |
| "requires Internet connection" failure from `get_saprotseq` | Structure-derived 3Di tokens are fetched online | Re-run with network access enabled |
| Slow first inference / extra downloads | Foundation-model backbone being cached | First run: `local_files_only=False`; later runs: `True` |
| No GPU used | Colab/machine without CUDA | The notebook auto-falls back: `torch.device("cuda" if torch.cuda.is_available() else "cpu")` |
| Model weights not found | Checkpoint script not yet executed | Run `bash checkpoints/download_ckpts.sh` from repo root |

Sources: [tutorial.ipynb](src/notebooks/tutorial.ipynb#L454-L458), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L395-L395), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L431-L434), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L380-L380), [tutorial.ipynb](src/notebooks/tutorial.ipynb#L260-L350)

## Where to Go Next

The notebook is deliberately minimal; the Deep Dive pages explain *why* each call works the way it does. A logical reading progression after completing this tutorial:

1. Revisit environment prerequisites in [Checkpoints and Dataset Download Guide](3-checkpoints-and-dataset-download-guide) if the download script needs troubleshooting.
2. Understand the shared input representation in [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences) — this explains what `get_saprotseq` produces and why it needs Internet.
3. Deepen Use Case 2 with [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling), which details the sliding-window mechanics behind `get_critical_region`.
4. Deepen Use Case 3 with [Mutagenesis Delta-LLPS Scoring](14-mutagenesis-delta-llps-scoring), the systematic version of the notebook's heatmap.
5. See the library applied at scale in [ClinVar Variant Impact Analysis](19-clinvar-variant-impact-analysis) and [de novo Mutations and Proteome Scanning](20-de-novo-mutations-and-proteome-scanning).
6. For model internals behind the checkpoint names used here, continue to [Architecture Overview](5-architecture-overview) and [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers).
