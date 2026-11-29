

This page explains how LLPS_Predict injects **structural information** into its sequence-based models. The pipeline does not consume 3D coordinates directly; instead, it converts each amino acid sequence into a **SaProt sequence** — a single text string where every residue is paired with a discrete 3Di structural token produced by Foldseek. These interleaved strings are stored as ordinary CSV columns (typically `SaProtSeq`), then tokenized and embedded by a frozen ESM2-style encoder before reaching the downstream LLPS classifier. This page covers the conversion utility, the embedding wiring, and the data flow, and sits between the generic embedding wrappers and the force-field encoders in the Deep Dive section.

Sources: [/src/utils/saprotseq.py](/src/utils/saprotseq.py#L1-L27), [/src/models/embed_seq.py](/src/models/embed_seq.py#L272-L331)

## The 3Di Structural Alphabet and SaProt's Interleaved Vocabulary

The 3Di alphabet is Foldseek's discrete encoding of local backbone geometry: each residue's structural environment is projected onto a small vocabulary of single-character tokens, much as BLOSUM-like substitution matrices describe pairwise amino acid compatibility. SaProt exploits this by pre-training an ESM2-architecture model on a **combined vocabulary** where each position carries two pieces of information at once: the amino acid identity (uppercase) and its 3Di token (lowercase). In this repository, that convention is visible directly in the sample input `'M#EvVpQpL#VyQdYaKv'`, annotated as "sequence tokens intertwined with structure tokens," where `#` serves as a placeholder for residues with low-confidence or missing structural predictions.

The practical consequence is that structure and sequence stay **position-aligned by construction** — there is no separate structure tensor, no coordinate file, and no alignment step. Because each amino acid/3Di pair occupies one vocabulary entry, the downstream transformer sees a single (B, L) token sequence exactly as it would for a plain protein language model, while the embedding space carries structural context.

Sources: [/src/models/embed_seq.py](/src/models/embed_seq.py#L365-L369), [/src/models/embed_seq.py](/src/models/embed_seq.py#L229-L243)

| String component | Case | Source | Example fragment |
|---|---|---|---|
| Amino acid residue | Uppercase | Original FASTA sequence | `M`, `E`, `V` |
| 3Di structure token | Lowercase | Foldseek 3Di prediction | `e`, `V`, `p`, `Q` |
| Low-confidence residue | `#` placeholder | SaProt convention for missing structure | `M#`, `L#` |

Sources: [/src/models/embed_seq.py](/src/models/embed_seq.py#L365-L369), [/src/utils/saprotseq.py](/src/utils/saprotseq.py#L16-L16)

## Generating SaProt Sequences: `get_saprotseq` and the Foldseek API

The entire conversion lives in one small utility module, `src/utils/saprotseq.py`. The public function `get_saprotseq(sequence: str)` queries Foldseek's hosted endpoint at `https://3di.foldseek.com/predict/{sequence}` and receives the 3Di string as a JSON response. It then zips the returned tokens with the original sequence and joins them pairwise with `''.join([a+b for a, b in zip(sequence, s2.lower())])` — producing the uppercase/lowercase interleaved SaProt string described above. Each API call is followed by `time.sleep(0.5)`, a rate-limit courtesy that matters when batch-converting a full proteome.

For **long proteins** the function applies a two-tier chunking strategy: sequences of length ≤ 1200 are predicted in a single call, while longer sequences are first decomposed by `_split_seq(seq, window=1000)` into 1000-residue windows, predicted chunk-by-chunk with the 0.5-second pause between requests, and the resulting 3Di strings concatenated before interleaving. This keeps requests within the API's practical length limits while guaranteeing that the final interleaved string has exactly twice the length of the input sequence, residue-for-residue.

Sources: [/src/utils/saprotseq.py](/src/utils/saprotseq.py#L10-L26), [/src/utils/saprotseq.py](/src/utils/saprotseq.py#L6-L7), [/src/utils/saprotseq.py](/src/utils/saprotseq.py#L13-L15)

> [!TIP]
> The interleaving trick is what makes residue-level analyses (sliding windows, mutagenesis scans) trivially compatible with SaProt: position *i* of the interleaved string still corresponds to residue *i*, so any code that slices by residue index works unchanged across sequence-only and structure-aware models.

## SaProt Embeddings via the ESM2 Wrapping Path

Once a SaProt sequence exists as text, the repository treats it identically to any other sequence input. The model factory `get_sqn_embed_model` registers two SaProt variants — `saprot_35m` mapped to `westlake-repl/SaProt_35M_AF2` and `saprot_650m` mapped to `westlake-repl/SaProt_650M_AF2` — and resolves both through the prefix-based class map `'saprot': ESM2_Embed` (lines 319–324). This is architecturally correct: SaProt checkpoints share ESM2's tokenizer/model interface, so the existing `ESM2_Embed` class (HuggingFace `AutoTokenizer` + `AutoModel`) handles tokenization, batching with `pad_sequence`, and attention-mask construction without modification.

The two public entry points are `tokenize(sequence_list)`, returning padded `(B, L)` token IDs plus `(B, L)` attention masks, and `forward(sequence_list)`, returning padded `(B, L, D)` embeddings plus masks. The documented example dimensions confirm the SaProt-specific embedding widths: 480 for the 35M variant and 1280 for the 650M variant, with the `+2` offset reflecting the special tokens added by the tokenizer.

Sources: [/src/models/embed_seq.py](/src/models/embed_seq.py#L272-L331), [/src/models/embed_seq.py](/src/models/embed_seq.py#L196-L269), [/src/models/embed_seq.py](/src/models/embed_seq.py#L340-L349)

| Model ID | HuggingFace checkpoint | Embedding class | Per-residue embedding dim |
|---|---|---|---|
| `saprot_35m` | `westlake-repl/SaProt_35M_AF2` | `ESM2_Embed` | 480 |
| `saprot_650m` | `westlake-repl/SaProt_650M_AF2` | `ESM2_Embed` | 1280 |

Sources: [/src/models/embed_seq.py](/src/models/embed_seq.py#L286-L309), [/src/models/embed_seq.py](/src/models/embed_seq.py#L319-L324), [/src/models/embed_seq.py](/src/models/embed_seq.py#L348-L349)

## End-to-End Data Flow: From API Call to Classifier Logit

The following diagram traces one protein from raw sequence to a trained SaProt baseline's logit. Note that SaProt sequence generation is an **offline preprocessing step** — training scripts consume pre-computed strings from CSV columns rather than calling the Foldseek API during training.

```mermaid
flowchart TD
    A["Raw amino acid sequence<br/>(uppercase, e.g. MQEV...)"] --> B{"Length > 1200?"}
    B -- "No" --> C["One Foldseek API call<br/>https://3di.foldseek.com/predict/"]
    B -- "Yes" --> D["_split_seq: 1000-residue windows<br/>(one API call per chunk + 0.5s pause)"]
    D --> C
    C --> E["3Di tokens, lowercased<br/>e.g. #EvVpQpL#..."]
    A --> F["Interleave pairs<br/>''.join(a+b for a, b in zip(...))"]
    E --> F
    F --> G["SaProt sequence string<br/>e.g. M#EvVpQpL#VyQdYaKv"]
    G --> H["CSV column: SaProtSeq"]
    H --> I["LLPSDataset / DataLoader"]
    I --> J["SaProt tokenizer<br/>(ESM2 vocab via ESM2_Embed)"]
    J --> K["Frozen SaProt encoder<br/>(B, L, 1280)"]
    K --> L["SequenceTransformer encoder"]
    L --> M["[CLS] token → Linear → logit"]
```

The dataset layer's contract is explicit in `LLPSDataset`: its `sqn_column` parameter is documented as taking either `'Sequence'` or `'SaProtSeq'`, and the SaProt experiment config pins `sqn_column: SaProtSeq` together with `sqn_embed_model: saprot_650m` and `sqn_embed_dim: 1280`. The training script passes these straight through to `TransformerClassifier`, which resolves the checkpoint, freezes the encoder under `torch.no_grad()` with an explicit `.detach()`, and trains only the downstream `SequenceTransformer` plus the `[CLS]`-based linear head.

Sources: [/src/loaders/dataset.py](/src/loaders/dataset.py#L11-L16), [/src/experiments/saprot/train_config.yml](/src/experiments/saprot/train_config.yml#L7-L29), [/src/scripts/train.py](/src/scripts/train.py#L47-L99), [/src/models/model.py](/src/models/model.py#L72-L79)

## Configuration and Usage Reference

To run the SaProt baseline, the only config deltas relative to an ESM2 run are the sequence column and the model ID — the same `src/scripts/train.py`, `LLPSDataset`, and `TransformerClassifier` machinery serve both. The experiment pipeline is invoked via `python -m src.scripts.train --config src/experiments/saprot/train_config.yml` (wrapped by `train.sh`), and checkpoints are saved to `checkpoints/trained_models/saprot_650m_baseline_h4_l1.pth`. Note that SaProt's foundation weights are **not** downloaded by `checkpoints/download_ckpts.sh`, which fetches only the trained ensemble checkpoints; SaProt weights come from the HuggingFace hub when `sqn_embed_load_local: False`, and can be cached to `checkpoints/foundation_models/` afterwards.

Sources: [/src/experiments/saprot/train_config.yml](/src/experiments/saprot/train_config.yml#L22-L51), [/src/experiments/saprot/train.sh](/src/experiments/saprot/train.sh#L18-L19), [/checkpoints/download_ckpts.sh](/checkpoints/download_ckpts.sh#L36-L48), [/src/models/embed_seq.py](/src/models/embed_seq.py#L14-L15)

| Config key | Role in the SaProt path | Value in `saprot/train_config.yml` |
|---|---|---|
| `sqn_column` | CSV column holding interleaved strings | `SaProtSeq` |
| `sqn_embed_model` | Resolved by `get_sqn_embed_model` | `saprot_650m` |
| `sqn_embed_load_local` | Local cache vs. HuggingFace hub download | `True` |
| `sqn_embed_dim` | Must match the checkpoint's width | `1280` |
| `checkpoint_path` | Trained classifier output location | `checkpoints/trained_models/saprot_650m_baseline_h4_l1.pth` |

Sources: [/src/experiments/saprot/train_config.yml](/src/experiments/saprot/train_config.yml#L7-L51)

## SaProt Sequences in Downstream Analyses

The applied-analyses pipelines consume SaProt sequences as **paired columns** alongside the plain sequences. In `src/scripts/predict_delta_llps.py`, each ClinVar variant is represented by a reference and an alternate sequence plus a reference/alternate SaProt sequence (`ref_column2`/`alt_column2`), and the script computes `compute_llps(classifier, ref_seq, ref_saprot_seq)` for protein-level scoring or `compute_llps_window(...)` for the windowed variant. This design means a point mutation that changes both the residue and its local structural context is scored with full structure-aware embeddings — the delta-LLPS score is simply `alt_prob - ref_prob`.

The same pairing pattern extends to the ensemble models (`EnsembleClassifier` takes two embedding backbones at construction), which is why the dual-column CSV schema persists across the ClinVar, mutagenesis, and de novo workflows. Any new data you prepare for these analyses must therefore carry a valid SaProt sequence per row, generated with `get_saprotseq` before training or scoring begins.

Sources: [/src/scripts/predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L42-L64), [/src/scripts/predict_delta_llps.py](/src/scripts/predict_delta_llps.py#L87-L104)

> [!TIP]
> When generating SaProt sequences for a full dataset, budget roughly 0.5 seconds per 1000-residue window for the Foldseek API calls — a 5000-protein proteome scan at this rate is a multi-hour preprocessing job, so cache the results in your CSV rather than regenerating them per run.

## Practical Considerations and Next Steps

Three engineering constraints are worth internalizing before working with this subsystem. First, `get_saprotseq` depends on an **external hosted service** (`3di.foldseek.com`), so offline environments must pre-generate and commit their `SaProtSeq` columns. Second, the interleaved strings double memory and CSV size relative to plain sequences, since each residue contributes two characters. Third, the `#` low-confidence placeholder is part of SaProt's vocabulary — sequences predicted from low-quality or missing structures degrade gracefully to this token rather than failing, which the sample input `'M#EvVpQpL#VyQdYaKv'` demonstrates.

For continued reading, the natural progression through this section is to compare SaProt's tokenizer reuse with the generic wrappers in [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers), then study the complementary physics-based encoder in [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps). To see how the frozen SaProt embeddings feed into the classifier head, continue to [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers), and for the rationale behind freezing the backbone during training, see [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy).
