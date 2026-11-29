

The repository's classifier produces a single binary LLPS probability per protein — useful for filtering, but blind to *where* phase separation propensity actually lives inside the sequence. Sliding window critical region profiling resolves this by turning the whole-protein classifier into a residue-resolution propensity scanner: a 21-residue context window is slid across the protein one residue at a time, and each window is scored independently. This page explains the window slicing algebra in `src/utils/window.py`, the per-residue scoring function `compute_critical_region`, and the orchestration script `src/scripts/predict_critical_region.py` that turns these mechanics into a production CSV output.

Sources: [window.py](src/utils/window.py#L1-L10), [predict_critical_region.py](src/scripts/predict_critical_region.py#L72-L81)

## The Profiling Concept

The trained model (an `EnsembleClassifier` scoring a sequence pair through sigmoid) treats LLPS propensity as a *local* property: 21 residues of context are sufficient for the model to express a confident phase-separation judgment. Profiling exploits this by asking the model the same question at every position — "given this residue and its 10 flanking neighbors on each side, is this region LLPS-active?" — yielding one probability per residue. A high-scoring contiguous run of residues is exactly what the documentation calls a **critical region**: the segment the model believes drives condensate formation.

This is distinct from the two sibling functions in the same module: `compute_llps` scores the *entire* protein in one pass, and `compute_llps_mean` averages the per-window scores into a whole-protein scalar used for normalizing delta scores elsewhere in the analysis suite. `compute_critical_region` is the only function that returns the full per-residue curve, and it does so without mutating the sequence — it profiles the wild-type only.

Sources: [window.py](src/utils/window.py#L163-L182), [window.py](src/utils/window.py#L185-L208), [window.py](src/utils/window.py#L211-L221)

The complete pipeline flows from CSV input through window generation, independent model scoring, and semicolon-delimited serialization:

```mermaid
flowchart TB
    subgraph INPUT["Inputs"]
        CSV["PhaSePro CSV<br/>Sequence + SaProtSeq columns"]
        CFG["YAML config<br/>+ optional CLI overrides"]
    end
    subgraph ORCH["predict_critical_region.py"]
        LOAD["Build EnsembleClassifier<br/>load checkpoint (strict=False)"]
        LOOP["Per-protein loop (tqdm)"]
        OUT["';'-joined per-residue scores<br/>→ Prediction column → CSV"]
    end
    subgraph WIN["window.py"]
        GEN["get_all_windows<br/>N × 21-residue AA windows"]
        GENS["get_all_saprot_windows<br/>N × 42-char SaProt windows"]
    end
    subgraph MODEL["EnsembleClassifier (per window)"]
        EMB["Frozen ESM2 + SaProt encoders<br/>(eval, detached)"]
        TR["Parallel SequenceTransformer encoders"]
        CA["Cross-attention fusion + residual"]
        CLS["[CLS] token → linear → sigmoid"]
    end
    CSV --> LOAD
    CFG --> LOAD
    LOAD --> LOOP
    LOOP --> GEN & GENS
    GEN & GENS --> EMB
    EMB --> TR --> CA --> CLS
    CLS --> OUT
```

Sources: [predict_critical_region.py](src/scripts/predict_critical_region.py#L53-L81), [window.py](src/utils/window.py#L211-L221), [model_ensemble.py](src/models/model_ensemble.py#L74-L95)

## Module Interaction Architecture

The profiling workflow is a clean three-party interaction between the orchestration script, the windowing utility, and the model class. The script never touches tensor logic; the window module never touches I/O; the model never knows it is being called window-by-window rather than protein-by-protein. This separation means the same `EnsembleClassifier` instance serves whole-protein scoring, critical region profiling, and (with different window functions) mutagenesis scans.

```mermaid
sequenceDiagram
    participant S as predict_critical_region.py
    participant W as window.py
    participant M as EnsembleClassifier
    participant P as Frozen PLM encoders (ESM2 + SaProt)
    S->>W: compute_critical_region(sequence, saprot_sequence)
    W->>W: get_all_windows / get_all_saprot_windows
    loop for each residue i ∈ [0, N)
        W->>M: model([window_i], [saprot_window_i])
        M->>P: embed both windows (no_grad, detached)
        P-->>M: embeddings + attention masks
        M->>M: encoders → cross-attn → [CLS] → logits
        M-->>W: sigmoid(logits)[0] — scalar LLPS score
    end
    W-->>S: prob_list (length N)
    S->>S: join with ';', round to 2 decimals → Prediction
```

Two details in this interaction are load-bearing for correctness. First, `EnsembleClassifier.forward` accepts *lists of raw strings* (`sequence_list1`, `sequence_list2`), not tensors — tokenization and embedding happen inside the forward call under an internal `no_grad` block, with embeddings explicitly detached, so the frozen backbone contract holds regardless of the caller. Second, the window function independently enforces `model.eval()` and its own `torch.no_grad()` wrapper, giving inference-mode guarantees at both layers of the call stack.

Sources: [window.py](src/utils/window.py#L211-L221), [model_ensemble.py](src/models/model_ensemble.py#L74-L95), [model_ensemble.py](src/models/model_ensemble.py#L81-L84)

The cross-attention fusion step that produces each window's logit is covered in depth in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion) and the downstream encoder in [Downstream Transformer Encoder Design](11-downstream-transformer-encoder-design); here it suffices to know that a window pair (plain AA window + SaProt window) reduces to a single logit via the `[CLS]` token path.

Sources: [model_ensemble.py](src/models/model_ensemble.py#L60-L64), [model_ensemble.py](src/models/model_ensemble.py#L92-L95)

## Window Slicing Mechanics

All window extraction is defined by two module constants: `WINDOW_SIZE = 21` and `HALF_WINDOW_SIZE = 10`. For a residue at position `p`, the plain-sequence window is the slice `sequence[max(0, p-10) : min(p+11, len(sequence))]`. Because Python slices clamp automatically here, **windows at the two sequence ends are deliberately shorter**: a residue at position 0 gets an 11-residue window, residues in the interior get the full 21. The SaProt variant `get_saprot_window` applies identical residue logic but doubles both slice indices — `2*(p-10)` to `2*(p+11)` — because SaProt sequences interleave one amino-acid character and one 3Di structure character per residue (see [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences)).

> [!TIP]
> The doubled-index slicing in `get_saprot_window` is what keeps AA and SaProt windows in exact residue alignment. Since SaProt alternates `<AA><3Di>` pairs, slicing `[2*(p-10) : 2*(p+11)]` yields the identical residue span as the plain-sequence slice — without this 2× factor, paired windows would drift out of register and silently corrupt every score.

Sources: [window.py](src/utils/window.py#L6-L10), [window.py](src/utils/window.py#L13-L28), [window.py](src/utils/window.py#L31-L46)

The module provides paired enumeration helpers that generate one window per residue, so the returned list length equals the protein's residue count (for SaProt, one window per *pair* of characters, i.e. `len(sequence) // 2` windows). The docstrings include a worked toy example with window length 5 that makes boundary truncation visible:

| Residue position | Plain window (`get_window`, len-5 example) | SaProt window (`get_saprot_window`) |
|---|---|---|
| 0 | `AGF` (left-truncated) | `AdGdF#` |
| 1 | `AGFQ` | `AdGdF#Qv` |
| 2 | `AGFQP` (full) | `AdGdF#QvPv` |
| 3 | `GFQPQ` (full) | `GdF#QvPvQd` |
| 4 | `FQPQ` (right-truncated) | `F#QvPvQd` |
| 5 | `QPQ` (right-truncated) | `QvPvQd` |

Note how the SaProt column preserves the same truncation pattern while doubling character counts — and how the `#` separator between the AA block and 3Di block rides along inside windows that straddle it.

Sources: [window.py](src/utils/window.py#L49-L62), [window.py](src/utils/window.py#L65-L78)

For completeness, the slicing API decomposes as follows:

| Function | Input | Output | Used by |
|---|---|---|---|
| `get_window(seq, pos)` | plain AA sequence | one AA window (≤21 residues) | `compute_llps_window`, `get_all_windows` |
| `get_saprot_window(seq, pos)` | SaProt sequence | one SaProt window (≤42 chars) | `compute_llps_window`, `get_all_saprot_windows` |
| `get_all_windows(seq)` | plain AA sequence | list of N windows, N = residues | `compute_critical_region`, `compute_llps_mean` |
| `get_all_saprot_windows(seq)` | SaProt sequence | list of N windows, N = residues | `compute_critical_region`, `compute_llps_mean` |

Sources: [window.py](src/utils/window.py#L13-L78)

## Residue-Level Scoring: `compute_critical_region`

The scoring function is deliberately minimal: generate all plain and SaProt windows, then evaluate each window pair as a **batch of one**. For every residue `i`, the pair `[wt_window_i], [saprot_window_i]` goes through a full forward pass, the single resulting logit is squashed by sigmoid, and the scalar is appended to `prob_list`. The return value is a plain Python list of per-residue LLPS probabilities, positionally aligned with the input sequence.

Sources: [window.py](src/utils/window.py#L211-L221)

Two properties of this design deserve explicit attention. First, unlike `compute_mutagenesis` (which anchors every comparison against a reference windowed score via `compute_llps_window`), critical region profiling performs **zero sequence modification** — it is a pure wild-type readout. Second, the cost model is one full forward pass per residue: a 500-residue protein triggers 500 independent embedding + encoder + cross-attention evaluations, and the frozen PLM embeddings are recomputed for every overlapping window with no caching, even though adjacent windows share 20 of 21 residues.

> [!TIP]
> Each window is inferred as an independent batch of 1 (`model([wt1], [wt2])`), so runtime scales linearly with protein length and is dominated by redundant frozen-encoder computation across overlapping windows. There is no batched or cached path in `compute_critical_region` — if you profile proteome-scale sets (as in [de novo Mutations and Proteome Scanning](20-de-novo-mutations-and-proteome-scanning)), expect per-residue inference cost, not per-protein.

Sources: [window.py](src/utils/window.py#L224-L241), [window.py](src/utils/window.py#L129-L160), [model_ensemble.py](src/models/model_ensemble.py#L78-L84)

The downstream interpretation is straightforward: plot `prob_list` against residue index and threshold to delineate critical regions. Scores near 1.0 indicate regions the model reads as strongly LLPS-driving; the `compute_llps_mean` function provides a window-averaged scalar if a single normalized confidence per protein is needed alongside the curve.

Sources: [window.py](src/utils/window.py#L185-L208)

## Orchestrating a Profile Run

`src/scripts/predict_critical_region.py` is a thin CLI wrapper: it requires `--config` (a YAML file), with optional `--data_path`, `--score_path`, and `--dropout` flags that override the YAML values via a dictionary merge. Note the override surface is intentionally narrow — dataset column names, encoder choices, and architecture hyperparameters are **not** CLI-overridable and must be edited in the YAML. The script then reads the CSV, instantiates the ensemble classifier from config, and iterates rows with `tqdm`, extracting the plain sequence and SaProt sequence from the columns named by `sqn_column1` / `sqn_column2`.

Sources: [predict_critical_region.py](src/scripts/predict_critical_region.py#L15-L45), [predict_critical_region.py](src/scripts/predict_critical_region.py#L53-L70)

Output serialization is a single `Prediction` column: per-residue scores rounded to two decimals and joined with semicolons (e.g. `0.12;0.45;0.98;...`), positionally aligned with residue index, written to `score_path` with the index dropped. The full operational parameters for the PhaSePro experiment:

| Config key | Role | Value in critical-region config |
|---|---|---|
| `data_path` | input CSV with sequences | `data/llps_driving_region/PhaSePro_LLPS.csv` |
| `sqn_column1` / `sqn_column2` | plain AA / SaProt columns | `Sequence` / `SaProtSeq` |
| `sqn_embed_model1` / `sqn_embed_model2` | frozen encoders | `esm2_650m` / `saprot_650m` |
| `sqn_embed_dim` | shared embedding width | `1280` |
| `n_layer` / `n_head` / `feedforward_dim` | transformer architecture | `1` / `4` / `1280` |
| `dropout` | attention/positional dropout | `0.6` (inert at inference — `model.eval()`) |
| `sqn_embed_load_local` | local vs. hub checkpoints | `True` |
| `checkpoint_path` | trained weights | `checkpoints/trained_models/ensemble_critical_region_h4_l1.pth` |
| `score_path` | output CSV | `src/experiments/critical_region/output/PhaSePro_Critical_Region.csv` |

Sources: [phasepro_critical_region_config.yml](src/experiments/critical_region/phasepro_critical_region_config.yml#L7-L46), [phasepro_critical_region_config.yml](src/experiments/critical_region/phasepro_critical_region_config.yml#L14-L33)

The checkpoint filename encodes the architecture it was trained with (`h4_l1` = 4 heads, 1 layer, matching the config), and it is loaded with `load_state_dict(..., strict=False)` — missing or unexpected keys are tolerated rather than raising. Encoder checkpoint acquisition is handled by [Checkpoints and Dataset Download Guide](3-checkpoints-and-dataset-download-guide). The experiment shell wrapper `phasepro_critical_region.sh` computes the repository root by walking up four parent directories, creates the `logging/` and `output/` subdirectories if absent, then invokes the script as a module with explicit `--data_path` and `--score_path` overrides.

Sources: [predict_critical_region.py](src/scripts/predict_critical_region.py#L69-L70), [phasepro_critical_region.sh](src/experiments/critical_region/phasepro_critical_region.sh#L19-L35)

For the broader machinery behind config-driven experiment runs, see [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines).

## Design Trade-offs and Edge Cases

The sliding window formulation trades several properties against each other, and understanding the trade space explains both the method's interpretability and its cost profile:

| Dimension | Strength | Cost / Caveat |
|---|---|---|
| Interpretability | Per-residue scores map directly onto sequence positions; contiguous high-score runs are candidate critical regions | Scores are *local* judgments — long-range LLPS determinants (>21 residues apart) are invisible to any single window |
| Cost | No gradient tracking (`no_grad`) and frozen detached encoders keep each pass cheap | O(N) full forward passes per protein, each re-embedding overlapping context; no batching across residues |
| Boundary handling | Clamped slicing produces graceful shorter windows (11 residues at the extreme ends) | Edge windows see reduced context; attention masks absorb variable lengths, but edge scores are systematically less informed |
| Reusability | Same window algebra serves whole-protein scoring, profiling, and mutagenesis reference scores | Window size is a hardcoded module constant (`WINDOW_SIZE = 21`), not a config parameter |

Sources: [window.py](src/utils/window.py#L9-L10), [window.py](src/utils/window.py#L26-L28), [window.py](src/utils/window.py#L211-L221), [model_ensemble.py](src/models/model_ensemble.py#L78-L84)

One behavioral subtlety: the config sets `dropout: 0.6`, an aggressive regularization value — but this has no effect during profiling because both the window function and the model's internal embedding path force `eval()` mode before any forward pass. The dropout value only matters for parity with the training-time architecture definition when loading the checkpoint state dict.

Sources: [phasepro_critical_region_config.yml](src/experiments/critical_region/phasepro_critical_region_config.yml#L38-L40), [window.py](src/utils/window.py#L215-L216), [model_ensemble.py](src/models/model_ensemble.py#L76-L78)

## Position in the Residue-Level Analysis Suite

`compute_critical_region` is the wild-type anchor of the residue-level toolchain. The mutagenesis workflow ([Mutagenesis Delta-LLPS Scoring](14-mutagenesis-delta-llps-scoring)) reuses the same window slicing primitives but inverts the question: it mutates each residue across all 20 vocabulary amino acids and reports the *delta* against the windowed wild-type score computed by `compute_llps_window`. Conceptually:

```mermaid
flowchart LR
    A["compute_llps<br/>whole-protein scalar"] --> B["compute_critical_region<br/>WT per-residue curve<br/>(this page)"]
    B --> C["compute_llps_window<br/>windowed reference score"]
    C --> D["compute_mutagenesis<br/>Δ-LLPS per residue × 20 substitutions"]
```

If you want to understand how the window pair becomes a logit internally, proceed to [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion); to see the delta-based inversion of this workflow, continue to [Mutagenesis Delta-LLPS Scoring](14-mutagenesis-delta-llps-scoring); for hands-on invocation patterns, [Tutorial Notebook Use Cases](4-tutorial-notebook-use-cases) demonstrates the notebook-side usage of the same window utilities.
