

This page documents the training data shipped in `datasets/`: the two annotation tracks (structure-annotated and disorder-annotated proteins), the exact three-line record format every protein is stored in, what each annotation digit means for training and evaluation, and the on-disk layout the data loader expects. Everything here is about the *data contract* — how features are computed from these records is covered in the Deep Dive pages.

Sources: [readme.txt](datasets/readme.txt#L1-L12), [README.md](README.md#L27-L36)

## Repository Layout Of The Bundled Splits

The `datasets/` directory holds six files — three splits (train, validation, test) for each of the two annotation tracks. Note that the bundled files are RTF documents (`.txt.rtf`), a detail that matters for loading and is addressed in a dedicated section below.

```text
datasets/
├── readme.txt                                    # canonical annotation definitions
├── disorder_annoted_datasets/                    # DisProt track (repo's own spelling: "annoted")
│   ├── disorder_annotated_train.txt.rtf
│   ├── disorder_annotated_validation.txt.rtf
│   └── disorder_annotated_test.txt.rtf
└── structure_annotated_datasets/                 # UniProt / BioLiP track
    ├── structure_annotated_train.txt.rtf
    ├── structure_annotated_validation.txt.rtf
    └── structure_annotated_test.txt.rtf
```

The two tracks cover complementary protein populations and trace their annotation evidence through different databases:

| Dimension | Structure-annotated track | Disorder-annotated track |
| --- | --- | --- |
| Directory | `datasets/structure_annotated_datasets/` | `datasets/disorder_annoted_datasets/` |
| Protein identifiers | UniProt IDs | DisProt IDs |
| Evidence traceable via | BioLiP | DisProt database |
| Label alphabet | `0`, `1`, `2` | `0`, `1`, `2`, `3`, `4` |
| Biological focus | Folded proteins with ligand-binding evidence | Intrinsically disordered proteins (IDPs) |

Sources: [readme.txt](datasets/readme.txt#L1-L12), [README.md](README.md#L31-L34), [disorder_annotated_train.txt.rtf](datasets/disorder_annoted_datasets/disorder_annotated_train.txt.rtf#L10-L15), [structure_annotated_train.txt.rtf](datasets/structure_annotated_datasets/structure_annotated_train.txt.rtf#L10-L15)

## Anatomy Of A Three-Line Record

Every protein — in both tracks — is stored as exactly three lines: a header line beginning with `>` followed by the protein ID, the full amino-acid sequence on a single line, and a label string with **one digit per residue** on a single line. A truncated example from the disorder track's training split:

```text
>DP00503
MARLALSPVPSHWMVALLLLLSAEPVPAARSEDRYRNPKGS …
0000000000000000000000000000000000000000 …
```

(Truncated for display; in the real file the sequence and label lines run the full length of the protein and stay perfectly position-aligned.)

Sources: [disorder_annotated_train.txt.rtf](datasets/disorder_annoted_datasets/disorder_annotated_train.txt.rtf#L10-L12), [readme.txt](datasets/readme.txt#L1-L4)

The parser in `mv_dbrpred/data.py` enforces a strict contract on each record before accepting it. The header ID is taken as the first whitespace-delimited token after `>`; a record is accepted only if `len(seq) == len(labels)` **and** `len(seq) <= max_len`. Records failing either check are **silently skipped** — no warning is raised — so wrapped lines or truncated label strings shrink your dataset without an error. The `Dataset` class defaults to `max_len=1500`, while the training CLI raises the ceiling to `5500` via `--max_len`.

Sources: [data.py](mv_dbrpred/data.py#L266-L291), [data.py](mv_dbrpred/data.py#L205), [train.py](mv_dbrpred/train.py#L91)

The diagram below summarizes how a raw record flows into the tensors the model consumes. Prerequisite: each digit in the label line corresponds positionally to a residue in the sequence line, and the loader reads digits character-by-character.

```mermaid
flowchart TB
    subgraph TRACKS["Two annotation tracks — one file set each"]
        direction LR
        ST["Structure track<br/>UniProt ID · BioLiP evidence"]
        DI["Disorder track<br/>DisProt ID"]
    end

    subgraph RECORD["One three-line record per protein"]
        direction TB
        H[">protein_id"]
        SQ["sequence — one letter per residue, length L"]
        LB["label string — one digit per residue, length L"]
    end

    ST --> RECORD
    DI --> RECORD

    subgraph DECODE["_parse_labels() in mv_dbrpred/data.py"]
        direction TB
        YR["y_res = (digit == 1)<br/>residue-level DNA-binding target"]
        YP["y_prot = 1 if any residue is positive<br/>protein-level target"]
        DM["disorder mask = (digit != 0)<br/>disorder track only — privileged signal"]
    end

    LB --> DECODE
    SQ -.->|"feature views: ESM-2, PSSM, physchem"| DECODE
```

Sources: [data.py](mv_dbrpred/data.py#L164-L183), [data.py](mv_dbrpred/data.py#L324-L388)

## Annotation Codes And Their Training Semantics

The label digits are not a plain one-hot encoding of DNA binding — they distinguish *what* a residue binds so that the same corpus can train the model and probe its cross-reactivity. **Only digit `1` is treated as positive** for DNA binding in both tracks; every other digit becomes a negative example.

| Digit | Structure track meaning | Disorder track meaning | Training/eval role |
| --- | --- | --- | --- |
| `0` | Non-binding residue | Non-disordered residue | Negative |
| `1` | DNA-binding residue | Disordered **and** DNA-binding residue | **Positive** |
| `2` | Binds a non-DNA ligand | Disordered and binds a non-DNA ligand | Negative — retained to assess cross-predictions |
| `3` | *(not used)* | Disordered with a non-binding function | Negative |
| `4` | *(not used)* | Disordered with no function annotation | Negative |

Sources: [readme.txt](datasets/readme.txt#L2-L12), [README.md](README.md#L31-L34)

Two implementation nuances are worth internalizing. First, the loader's decoder collapses this alphabet deterministically: `y_res` is the boolean tensor `(digit == 1)`, `y_prot` is `1` when a protein contains at least one positive residue, and — only for the `disorder` subset — a companion mask `disorder = (digit != 0)` is emitted, meaning codes `2`, `3`, and `4` all mark a residue as "disordered" while remaining binding-negatives. Second, digit `2` is deliberately excluded from the positive class rather than discarded, so evaluation can measure whether the model confuses non-DNA ligand binding with DNA binding — the cross-prediction check described in the dataset notes.

> [!TIP]
> The disorder label string does double duty: it supplies both the binding supervision signal (`y_res`/`y_prot`) and the privileged disorder mask consumed by the knowledge-distillation objective. This is why codes `3`/`4` must not be "cleaned up" to `0` — they would erase genuine disorder evidence from the distillation signal while leaving the binding labels unchanged.

Sources: [data.py](mv_dbrpred/data.py#L164-L183), [readme.txt](datasets/readme.txt#L2-L12)

The `disorder` mask only exists for the disorder track; records from the structure subset return `disorder=None`, and their subset tag (`"structure"` vs `"disorder"`) travels through the batch so metrics can be stratified per track later.

Sources: [data.py](mv_dbrpred/data.py#L173-L183), [data.py](mv_dbrpred/data.py#L360-L388)

## Split Naming And The Expected On-Disk Layout

The loader resolves splits by mapping its internal name to the file suffix: `val` becomes `validation`, while `train` and `test` pass through unchanged. For each split it iterates the two subsets — `"structure"` and `"disorder"` — and searches for records in a defined order: first a `data_root/{subset}/{split}` directory layout, then the flat-file layout inherited from the original benchmark (referred to in code comments as the Kurgan *hybridDBRpred2024* layout), and finally a single combined `{split}.txt` file whose header carries the subset as a second token.

Sources: [data.py](mv_dbrpred/data.py#L219-L264), [data.py](mv_dbrpred/data.py#L293-L319)

The layout the repository README prescribes for training and batch feature extraction matches the Kurgan-style candidate paths in the loader — including its original misspellings, which you must preserve exactly:

```text
<data_root>/
├── Structure_annotated proteins/
│   └── sturcture_annotated_{train,validation,test}.txt
└── Disorder_annotatred proteins/
    └── disorder_annotated_{train,validation,test}.txt
```

Note `"sturcture_annotated"` (swapped letters) and `"Disorder_annotatred"` — these are not typos introduced here; they are the literal path spellings hardcoded in both the loader's candidate list and the README, kept for compatibility with the source benchmark's directory names.

Sources: [README.md](README.md#L40-L58), [data.py](mv_dbrpred/data.py#L228-L251)

## From RTF Bundles To Plain Text

The shipped split files are RTF documents: each begins with RTF control words (`{\rtf1\ansi...`), and each payload line is prefixed with formatting directives such as `\outl0\strokewidth0 \strokec2`. The dataset loader, however, is a plain-text parser — it opens the file with standard text mode and only recognizes lines starting with `>`. Before training or preprocessing, export each split as plain text while preserving the three-line records and keeping each sequence and label string on a single, unwrapped line (any RTF-to-text converter such as `pandoc` or macOS `textutil` works; the acceptance criteria below are what matter).

Sources: [README.md](README.md#L40-L46), [disorder_annotated_train.txt.rtf](datasets/disorder_annoted_datasets/disorder_annotated_train.txt.rtf#L1-L12)

A quick acceptance checklist for the exported files:

| Check | Expected |
| --- | --- |
| First character of a header line | `>` immediately followed by the ID |
| Sequence line | Single line, amino-acid letters only, no RTF control words |
| Label line | Single line, digits only, same length as the sequence line |
| Records per file | Every `>`-header is followed by exactly two payload lines |

Sources: [data.py](mv_dbrpred/data.py#L273-L291), [README.md](README.md#L40-L46)

If something goes wrong downstream, these are the failure modes documented in the parsing code:

| Symptom | Likely cause | Fix |
| --- | --- | --- |
| Dataset reports 0 examples | RTF file fed directly; no line starts with `>` | Export to plain text first |
| Fewer proteins than expected | `len(seq) != len(labels)` — silently dropped records | Re-export with unwrapped, single-line label strings |
| Long proteins missing | Exceeded `max_len` filter (1500 loader default, 5500 via CLI) | Raise `--max_len` |
| One track never loads | Directory/file spelling mismatch with the Kurgan layout | Match `"sturcture_annotated"` / `"Disorder_annotatred proteins"` exactly |

Sources: [data.py](mv_dbrpred/data.py#L273-L291), [data.py](mv_dbrpred/data.py#L219-L251), [train.py](mv_dbrpred/train.py#L91)

> [!TIP]
> Feeding the `.rtf` files to the loader fails **silently**: no line begins with `>`, so zero records parse, the combined-file fallback also misses, and you get an empty dataset instead of an exception. Always sanity-check `len(dataset) > 0` before launching a long training run.

## What One Record Becomes At Load Time

Each accepted record is materialized by `__getitem__` into a dictionary of tensors; the label-derived fields relevant to this page are the residue target `y_res` `(L,)`, the protein target `y_prot` (scalar), the optional disorder mask `(L, 1)` (disorder subset only), the subset tag, and the sequence length `L`. Feature views (ESM-2 embeddings, PSSM, physicochemical descriptors, SS/SASA) are located per-protein-ID alongside these and aligned to `L` — their formats and search paths are documented separately.

Sources: [data.py](mv_dbrpred/data.py#L324-L388)

| Field | Shape | Origin | Used by |
| --- | --- | --- | --- |
| `y_res` | `(L,)` | `(digit == 1)` per residue | Residue-level prediction head |
| `y_prot` | scalar | `1` if any `y_res` is positive | Protein-level prediction head |
| `disorder` | `(L, 1)` or `None` | `(digit != 0)`, disorder subset only | Privileged-information branch |
| `subset` | `"structure"` \| `"disorder"` | Source file/track | Stratified metrics |

Sources: [data.py](mv_dbrpred/data.py#L164-L183), [data.py](mv_dbrpred/data.py#L375-L388)

## Where To Go Next

Having grasped the data contract, a natural reading path through the catalog is: run the pipeline end-to-end with [Quick Start](2-quick-start) and [Environment Setup With Conda](3-environment-setup-with-conda), then understand what happens to these records inside the model via [Architecture Overview](5-architecture-overview). To generate the companion features referenced in `__getitem__`, follow [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction) and [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features). For the parser internals summarized here — path candidates, PSSM/SS/SASA search logic, and collation — see [Dataset Loader Internals](20-dataset-loader-internals); for how the disorder mask becomes a training signal, see [Privileged Information Distillation](14-privileged-information-distillation); and for how the `subset` tag drives per-track reporting, see [Stratified Cross-Track Evaluation](19-stratified-cross-track-evaluation).
