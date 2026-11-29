

This page documents the residue-level mutation analysis system: how LLPS_Predict quantifies the effect of an amino-acid substitution on phase-separation propensity. The framework exposes **two complementary entry points** — variant-pair scoring (`predict_delta_llps.py`) and full saturation mutagenesis (`predict_mutagenesis.py`) — both built on a shared windowed-scoring engine in `src/utils/window.py` and both reusing the critical-region ensemble checkpoint. This page focuses on the scoring mechanics; the trained ensemble fusion model itself is covered in [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion).

Sources: [predict_delta_llps.py](src/scripts/predict_delta_llps.py#L1-L108), [predict_mutagenesis.py](src/scripts/predict_mutagenesis.py#L1-L101), [window.py](src/utils/window.py#L1-L242)

## The Delta-LLPS Score Concept

The central quantity is the **mutation delta score**, defined as `ΔLLPS = P_LLPS(mutant) − P_LLPS(wild-type)`, where `P_LLPS` is the sigmoid-activated LLPS probability produced by the ensemble classifier. By construction, the wild-type baseline cancels out: a negative delta indicates the mutation reduces condensation propensity (putatively disruptive, e.g., a ClinVar pathogenic variant), while a positive delta indicates increased LLPS propensity. Both sequences are always scored with the identical pipeline — the same model, the same windowing, the same inference configuration (`model.eval()` + `torch.no_grad()`) — so the delta isolates the sequence change itself rather than any processing asymmetry.

The concept relationship is symmetric and closed-loop: every mutation path produces a (mutant sequence, reference score, mutant score, delta) tuple, and saturation mutagenesis is simply this tuple generation applied exhaustively across position × substitution combinations.

```mermaid
flowchart TB
    subgraph IN["Mutation Input (dual representation)"]
        WT["WT: amino-acid sequence<br/>+ SaProt residue/3Di sequence"]
        MUT["Mutant: substituted AA sequence<br/>+ SaProt with masked 3Di token"]
    end
    subgraph ENGINE["Windowed Scoring Engine"]
        W1["21 overlapping 21-residue windows"] --> M["EnsembleClassifier<br/>ESM2-650M + SaProt-650M"]
        W2["21 overlapping 21-residue windows"] --> M
        M --> R["Reference score"]
        M --> A["Mutant score"]
    end
    WT --> W1
    MUT --> W2
    R --> D["Delta-LLPS = mutant score - reference score"]
    A --> D
    D --> OUT["Per-variant score column<br/>or L x 20 matrix"]
```

Sources: [predict_delta_llps.py](src/scripts/predict_delta_llps.py#L90-L96), [window.py](src/utils/window.py#L130-L183)

## Two Entry Points: Variant Pairs vs. Saturation Scans

The two scripts answer different biological questions over the same scoring engine. `predict_delta_llps.py` consumes a pre-defined variant catalogue (e.g., ClinVar rows) where reference and alternate sequences already exist, and scores one delta per row. `predict_mutagenesis.py` takes a single protein and *enumerates* every possible single-substitution mutant — all 20 canonical amino acids at every position — producing a complete positional sensitivity matrix.

| Aspect | `predict_delta_llps.py` | `predict_mutagenesis.py` |
|---|---|---|
| Unit of analysis | One pre-defined variant per CSV row | One protein; exhaustive scan |
| Mutant enumeration | None — ref/alt sequences supplied in CSV | 20 substitutions × L positions |
| Delta definition | `P(alt) − P(ref)` at protein or region level | Windowed `P(mutant, i) − P(ref, i)` |
| Granularity modes | `protein_level` or windowed (`region_level`) | Always windowed at the mutated position |
| Required input columns | ref/alt AA + SaProt sequences, position | AA + SaProt sequence columns |
| Row selection | Sequential (`df.loc[i, ...]`) | By `--uniprotid` / `--genesymbol` mask |
| Output schema | `MutationScore`, `RefScore`, `AltScore` columns | L×20 DataFrame, rows = positions, columns = `VOCABULARY` |
| Output written via | `df[['MutationScore','RefScore','AltScore']].to_csv()` | `pd.DataFrame(all_logits, columns=VOCABULARY).to_csv()` |

Sources: [predict_delta_llps.py](src/scripts/predict_delta_llps.py#L79-L108), [predict_mutagenesis.py](src/scripts/predict_mutagenesis.py#L68-L74)

## Variant-Pair Delta-LLPS Pipeline

`predict_delta_llps.py` follows a strict config-driven flow: YAML parsed first, then non-null CLI arguments (`--data_path`, `--score_path`, `--dropout`) override config values. Each CSV row supplies four sequence strings (`ref_column1/2`, `alt_column1/2`) plus a 1-based variant position. The **mode switch** determines scoring granularity:

- `protein_level` — each full sequence is scored in a single batch-1 forward pass via `compute_llps`, yielding a global condensation-propensity delta.
- Any other value (`region_level` in the shipped config) — each sequence is scored with `compute_llps_window` centered at `pos_aa − 1`, yielding a local delta at the variant site.

Note the explicit **indexing offset**: the CSV position is 1-based biological numbering, so the script passes `pos_aa-1` to the 0-based windowing helper. Per row, three values are recorded: `RefScore`, `AltScore`, and their difference `MutationScore`, exported to a three-column CSV.

```mermaid
flowchart TD
    A["Parse YAML config<br/>apply CLI overrides"] --> B["Read variant CSV"]
    B --> C{"MODE config"}
    C -- "protein_level" --> D["compute_llps<br/>full sequence, batch of 1"]
    C -- "region_level" --> E["compute_llps_window<br/>centered at Position - 1"]
    D --> F["RefScore and AltScore"]
    E --> F
    F --> G["MutationScore = AltScore - RefScore"]
    G --> H["Export 3-column CSV"]
```

Sources: [predict_delta_llps.py](src/scripts/predict_delta_llps.py#L79-L97), [ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml](src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml#L39-L41)

## Saturation Mutagenesis Pipeline

`predict_mutagenesis.py` begins by filtering the input CSV with a boolean mask on the UniProt ID or gene symbol column, extracting the matched row's amino-acid sequence and its paired SaProt sequence. After loading the ensemble checkpoint (`state_dict` under `checkpoint['model']`, loaded with `strict=False`), it calls `compute_mutagenesis`, which operates in two phases:

1. **Reference pass** — L windowed scores for the wild-type sequence (one per position), cached in `prob_ref_list`.
2. **Mutation pass** — for each position `i`, all 20 substitution sequences are constructed (`get_all_mutant_seq` / `get_all_saprot_mutant_seq`), each scored with `compute_llps_window` at exactly position `i`, and the cached reference score is subtracted.

The result is returned as an L×20 nested list, wrapped in a DataFrame indexed `0..L−1` with columns named after `VOCABULARY` and exported as CSV. The computational cost is a direct consequence of this design: **21L windowed evaluations** (L reference + 20L mutant), where each evaluation is one forward pass over a batch of 21 windows through both frozen backbone encoders (ESM2-650M + SaProt-650M). For a 300-residue protein this means ~6,300 model calls — plan runtime and GPU memory accordingly.

```mermaid
flowchart TD
    A["Load config + CLI overrides"] --> B["CSV row mask on UniProtID / GeneSymbol"]
    B --> C["Extract Sequence and SaProtSeq"]
    C --> D["Build EnsembleClassifier<br/>load ensemble_critical_region_h4_l1.pth"]
    D --> E["compute_mutagenesis"]
    E --> F["Reference pass: L windowed scores"]
    E --> G["Mutation pass: 20 substitutions per position"]
    F --> H["Delta per position i: mutant - reference"]
    G --> H
    H --> I["DataFrame: rows = positions, columns = 20 amino acids"]
    I --> J["CSV export to score_path"]
```

Sources: [predict_mutagenesis.py](src/scripts/predict_mutagenesis.py#L46-L74), [window.py](src/utils/window.py#L224-L242)

## Windowed Scoring Engine Mechanics

All delta scoring bottoms out in `compute_llps_window`, whose behavior is the key to interpreting every score this page produces. Given a position, it does **not** score a single window — it constructs **21 windows centered at each residue in the ±10 neighborhood**, runs them through the model as one batch, applies sigmoid, and **sums** the probabilities. A "windowed score" is therefore a regional integral over an overlapping-window field, which smooths single-window noise and means each residue's evidence is aggregated across 21 distinct contexts. This identical primitive backs both delta scoring here and residue-level profiling in [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling).

> [!TIP]
> The SaProt mutant construction replaces the residue letter at index `2i` and sets the following 3Di structure token to `#` (`sequence[:2*i] + v + '#' + sequence[2*(i+1):]`). This is semantically essential: an in-silico substitution invalidates the structure-derived token at that site, so the mutant sequence tells SaProt the local structure is *unknown* rather than falsely reusing the wild-type fold.

Supporting primitives in `src/utils/window.py`:

| Element | Definition | Role |
|---|---|---|
| `VOCABULARY` | 20 canonical AAs in fixed order: `L, A, G, V, S, E, R, T, I, D, P, K, Q, N, F, Y, M, H, W, C` | Substitution alphabet; defines mutant construction order and output matrix columns |
| `WINDOW_SIZE` / `HALF_WINDOW_SIZE` | 21 / 10 | Centered context length; end windows are truncated, never padded |
| `get_window` | `sequence[max(0, p−10) : min(p+11, len)]` | AA window extraction |
| `get_saprot_window` | Same bounds with **doubled indices** (`2*p`) | SaProt sequences encode 2 characters per residue (AA letter + 3Di letter) |
| `compute_llps` | Whole-sequence scoring, batch of 1 | Backs the `protein_level` mode |
| `compute_llps_mean` | Mean (not sum) of per-window probabilities over the full sequence | Available normalizer for cross-protein comparison; documented but not on the main delta path |
| `compute_critical_region` | Per-position windowed probability list | Produces the L×1 profile extended by mutagenesis into L×20 |

> [!TIP]
> Because `compute_llps_window` sums sigmoid probabilities over 21 overlapping windows, delta scores near protein termini are computed over truncated (shorter) window sets. Comparing deltas between central and terminal regions therefore carries a slight baseline asymmetry — a caveat when ranking mutations along the sequence axis.

Sources: [window.py](src/utils/window.py#L6-L10), [window.py](src/utils/window.py#L13-L58), [window.py](src/utils/window.py#L98-L109), [window.py](src/utils/window.py#L130-L183), [window.py](src/utils/window.py#L211-L221), [window.py](src/utils/window.py#L224-L242)

## Configuration and Experiment Assets

Both scripts share an identical model block: backbone pair `esm2_650m` + `saprot_650m` (`sqn_embed_dim: 1280`), a 1-layer/4-head downstream transformer with `feedforward_dim: 1280`, inference dropout `0.6`, local HuggingFace checkpoint loading, and the window-trained checkpoint `checkpoints/trained_models/ensemble_critical_region_h4_l1.pth`. Sharing this checkpoint is deliberate — the mutagenesis deltas are measured against the same model used for critical-region profiling, so the two analyses are directly comparable.

The mutagenesis experiment directory ships three config/shell pairs targeting curated gene sets — two ClinVar top-gene variants (`database` and `unique`) and one de novo DB SSC set — all driving `predict_mutagenesis.py`. Each shell wrapper resolves the repository root by walking four directories up from its own path, creates the output directory, and launches via `python -m src.scripts.predict_mutagenesis` with the YAML config plus explicit CLI overrides for `data_path` and `score_path`.

| Config parameter | Applies to | Purpose |
|---|---|---|
| `data_path`, `sqn_column1/2` | both | Input CSV and sequence column names |
| `ref_column1/2`, `alt_column1/2`, `position_column` | delta only | Variant-pair columns |
| `uniprotid_column`, `genesymbol_column` (+ CLI `--uniprotid`, `--genesymbol`) | mutagenesis only | Protein row selection |
| `sqn_embed_model1/2`, `sqn_embed_dim`, `n_layer`, `n_head`, `feedforward_dim` | both | Ensemble architecture (must match checkpoint) |
| `sqn_embed_load_local` | both | Local vs. online HuggingFace weights |
| `dropout` | both | Post-LM self/cross-attention dropout |
| `mode` | delta only | `protein_level` vs. windowed scoring |
| `checkpoint_path`, `score_path` | both | Weights and output CSV location |

One operational caveat: the YAML `score_path` values are written in template syntax (e.g., `{i}_Top_Genes_Database_{gene_symbol}_mutagenesis.csv`), but the Python scripts perform **no runtime substitution** — `to_csv` receives the path verbatim. When invoking the scripts directly, supply a fully resolved path via `--score_path`, as the shipped shell wrappers do.

Sources: [mutagenesis_clinvar_top_genes_database.yml](src/experiments/mutagenesis/mutagenesis_clinvar_top_genes_database.yml#L1-L49), [mutagenesis_denovo_db_ssc_top_genes.yml](src/experiments/mutagenesis/mutagenesis_denovo_db_ssc_top_genes.yml#L1-L49), [mutagenesis_clinvar_top_genes_database.sh](src/experiments/mutagenesis/mutagenesis_clinvar_top_genes_database.sh#L1-L30), [ClinVar_Likely_Pathogenic_Benign_delta_llps.sh](src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps.sh#L1-L36)

## Interpreting Results and Next Steps

For variant-pair output, read the three columns jointly: `RefScore` anchors the wild-type baseline, `AltScore` the mutant state, and `MutationScore` the signed shift — negative values flag LLPS-disrupting variants, the pattern expected to enrich in pathogenic ClinVar submissions. For the saturation matrix, row `i`, column `X` answers: *"how would substituting residue `i` with amino acid `X` shift local LLPS propensity?"* Scanning a row reveals position-level fragility (large-magnitude rows); scanning a column reveals substitution-type effects (e.g., charged-to-aromatic swaps); the wild-type residue's own column entry is not necessarily zero — it is the re-scoring of the same sequence, which serves as an implicit consistency check.

Two natural continuations: the delta-LLPS pipeline is applied at scale to ClinVar variant classes in [ClinVar Variant Impact Analysis](19-clinvar-variant-impact-analysis), and the saturation scan feeds top-gene analyses in [de novo Mutations and Proteome Scanning](20-de-novo-mutations-and-proteome-scanning). To understand how the per-position wild-type profile (the L×1 precursor to this page's L×20 matrix) is generated and thresholded into critical regions, see [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling).
