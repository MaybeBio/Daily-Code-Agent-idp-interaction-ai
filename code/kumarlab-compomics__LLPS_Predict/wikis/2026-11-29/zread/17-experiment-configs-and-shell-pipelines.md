

This page documents the experiment orchestration layer of LLPS_Predict: how the declarative YAML configs under `src/experiments/` pair with thin Bash wrappers to drive every training, validation, testing, and applied-analysis run in the repository. The design follows a strict **config-per-run convention** — each experiment directory owns its shell scripts and YAML files, and every Python entry point under `src/scripts/` consumes them through an identical YAML-then-CLI merge mechanism. After reading, you will be able to trace any committed experiment from shell invocation to output artifact, and to replicate the convention for your own experiment variants.

## The `src/experiments/` Directory: Two Pipeline Families

The experiments tree is organized into **12 subdirectories** belonging to two distinct families. The first family covers the model lifecycle — every model variant gets a triplet of `train.sh`/`train_config.yml`, `val.sh`/`val_config.yml`, and `test.sh`/`test_config.yml`. The second family covers applied analyses, where scripts are named after the concrete analysis rather than a lifecycle stage.

| Family | Experiment directories | Pipeline stages | Purpose |
|---|---|---|---|
| **Model lifecycle** (8 dirs) | `esm2`, `saprot`, `intermapcnn`, `esm2intermapcnn`, `esm2saprotintermapcnn`, `ensemble`, `ensemble_driver`, `ensemble_partner` | `train` → `val` → `test` | Fit and evaluate the predictor variants |
| **Applied analysis** (4 dirs) | `clinvar`, `denovo_db`, `mutagenesis`, `critical_region` | Task-specific scoring runs | ClinVar Δ-LLPS, de novo mutation screening, per-residue mutagenesis, critical-region profiling |

The lifecycle triplets are exhaustive: each of the 8 model directories contains exactly the six files (`test.sh`, `test_config.yml`, `train.sh`, `train_config.yml`, `val.sh`, `val_config.yml`), which makes the tree navigable by pattern rather than by reading each script. The applied-analysis directories instead pair one config per concrete analysis — for example `clinvar/` holds separate `score` and `delta_llps` pipelines, and `denovo_db/` holds four (SSC and non-SSC cohorts, each with a `score` and a `delta_llps` variant).

Sources: [experiments tree](/src/experiments), [clinvar configs](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml#L1-L52), [denovo_db configs](/src/experiments/denovo_db)

## Config File Anatomy: Four Canonical Sections

Every config file follows the same four-section layout, delimited by `##########` banner comments: **dataset**, **model**, **configuration**, and **output**. The header comment on each file states its role explicitly: *"use this configuration if no command line arguments are passed"* — the YAML is the default parameter set, not a build artifact.

The **dataset** section maps CSV columns to semantic roles. Its shape varies by task: single-sequence configs use one `sqn_column`, dual-encoder configs use `sqn_column1`/`sqn_column2` (e.g., `Sequence` and `SaProtSeq`), and mutation-scoring configs use `ref_column1/2`, `alt_column1/2`, and `position_column`. The **model** section parameterizes the frozen protein language model encoder and the downstream transformer. The **configuration** section holds lifecycle-stage-dependent run parameters, and the **output** section pins artifact paths.

| Section | Training configs | Evaluation configs (val/test) | Applied-analysis configs |
|---|---|---|---|
| **dataset** | `data_path`, `sqn_column1`, `sqn_column2`, `label_column` | same | task-specific: mutation pairs (`ref_*`, `alt_*`, `position_column`) or profiling inputs (no label) |
| **model** | encoder selection + `sqn_embed_dim`, `n_layer`, `n_head`, `feedforward_dim`, `img_size` (intermap variants) | same | same |
| **configuration** | `resume_training`, `seed`, `epochs`, `batch_size`, `lr`, `dropout`, `weight_decay` | `batch_size`, `dropout`, `threshold` | `dropout`, optional `mode` (`protein_level` \| `region_level`) |
| **output** | `checkpoint_path` | `checkpoint_path`, `score_path` | `checkpoint_path`, `score_path` |

The **model** section embeds a self-documenting encoder menu as comments, enumerating all nine supported backbone checkpoints with their embedding dimensions:

| Option | Backbone | Embedding shape `(seq_len, dim)` |
|---|---|---|
| `esmc_300m` | ESMC 300M | `(sqn_length, 360)` |
| `esmc_600m` | ESMC 600M | `(sqn_length, 1152)` |
| `esm3_sm` | ESM3 SM | `(sqn_length, 1536)` |
| `esm2_8m` | ESM2, 6 layers | `(sqn_length, 320)` |
| `esm2_35m` | ESM2, 12 layers | `(sqn_length, 480)` |
| `esm2_150m` | ESM2, 30 layers | `(sqn_length, 640)` |
| `esm2_650m` | ESM2, 33 layers | `(sqn_length, 1280)` |
| `saprot_35m` | SaProt 35M | `(sqn_length, 480)` |
| `saprot_650m` | SaProt 650M | `(sqn_length, 1280)` |

The boolean `sqn_embed_load_local` controls whether HuggingFace checkpoints load from disk (offline-safe) or are pulled online. Output filenames also encode architecture in their names — e.g., `esm2intermapcnn_baseline_h4_l1.pth` mirrors the config's `n_head: 4` and `n_layer: 1` — so checkpoints are self-describing without reopening the YAML.

Sources: [train_config.yml](/src/experiments/esm2intermapcnn/train_config.yml#L1-L53), [test_config.yml](/src/experiments/esm2intermapcnn/test_config.yml#L1-L51), [ensemble train_config.yml](/src/experiments/ensemble/train_config.yml#L1-L53)

## Config Precedence: YAML Defaults, CLI Overrides

All Python entry points implement one identical precedence rule: **the YAML file provides defaults; any explicitly-passed command-line argument overwrites the matching key**. The mechanism, byte-for-byte identical in `train.py`, `train_ensemble_intermap.py`, and `predict_mutagenesis.py`, is a dictionary merge that filters out `None` values:

```python
# command line parameters
parser = argparse.ArgumentParser()
parser.add_argument('--config', type=str, required=True)
parser.add_argument('--data_path', type=str)
parser.add_argument('--batch_size', type=int)
...
args = parser.parse_args()
# parse yaml config file
with open(args.config, 'r') as f:
    config = yaml.safe_load(f)
# override with command line arguments if provided
args_dict = {
    k: v for k, v in vars(args).items()
    if v is not None and k != "config"
}
config.update(args_dict)
```

This yields the following resolution order, which explains why the shell wrappers can redirect outputs without editing YAML files:

```mermaid
flowchart LR
    A["YAML config file<br/>(--config, required)"] --> C["flat config dict<br/>(yaml.safe_load)"]
    B["CLI arguments<br/>(optional)"] -->|"config.update()<br/>non-None args only"| C
    C --> D["Effective run configuration"]
    D --> E["DataLoader + Model + Trainer<br/>or Predictor"]
```

The override surface is deliberately small and staged: training scripts expose `--data_path`, `--batch_size`, `--dropout`, `--epochs`, `--lr`, `--weight_decay`; evaluation scripts additionally expose `--score_path` (and `--data_path`); prediction scripts expose `--score_path`, `--dropout`, and task-specific identifiers. Everything else must be changed in the YAML.

> [!TIP]
> Because the merge filters on `v is not None`, an argument omitted on the command line never clobbers the YAML — but a key that exists in **neither** the YAML nor the CLI will raise a `KeyError` at read time, since entry points access keys directly (e.g., `config['data_path']`). When introducing a new config key, you must extend both the YAML schema and the argparse definition in the target script.

Sources: [train.py](/src/scripts/train.py#L27-L45), [train_ensemble_intermap.py](/src/scripts/train_ensemble_intermap.py#L28-L46), [predict_mutagenesis.py](/src/scripts/predict_mutagenesis.py#L27-L44)

## Shell Wrappers: Relocation-Independent Launchers

Every `.sh` file shares a three-part boilerplate. First, it resolves the **project root relative to itself** using `realpath "${BASH_SOURCE[0]}"` followed by four `dirname` hops — exactly the depth needed to climb from `src/experiments/<name>/script.sh` back to the repository root — then `cd`s there. Second, evaluation and applied-analysis wrappers pre-create their `output/` and `logging/` directories. Third, it invokes the Python entry point as a module (`python -m src.scripts.<script> --config ...`), which is what makes the intra-`src` imports resolvable regardless of the caller's working directory.

```mermaid
flowchart TD
    A["bash src/experiments/&lt;name&gt;/train.sh<br/>(from any cwd)"] --> B["realpath BASH_SOURCE<br/>→ 4× dirname → cd project root"]
    B --> C{"Lifecycle stage?"}
    C -->|"train"| D["python -m ... --config train_config.yml<br/>(no dirs, no redirect)"]
    C -->|"val / test"| E["mkdir output/ + logging/<br/>if missing"]
    E --> F["python -m ... --config ... \<br/>--data_path ... --score_path ... \<br/>&gt; logging/&lt;run&gt;.log"]
    D --> G["checkpoint_path<br/>(checkpoints/trained_models/*.pth)"]
    F --> H["score CSV in output/<br/>+ stdout log in logging/"]
```

The three lifecycle stages differ in harness weight:

| Aspect | `train.sh` | `val.sh` / `test.sh` |
|---|---|---|
| Directory creation | none | creates `logging/` and `output/` under the experiment dir |
| CLI overrides | none — config-only invocation | `--data_path` and `--score_path` re-point inputs/outputs |
| Stdout handling | terminal | redirected (`>`) to a named `.log` in `logging/` |
| In-script runs | 1 | 1 (test) or 3 (val, see below) |

The `val.sh` wrappers are the heaviest: the `esm2intermapcnn` variant chains **three sequential `test_ensemble_intermap` invocations** against the three validation splits (`llps_vs_non_llps_val`, `driver_vs_non_llps_val`, `partner_vs_non_llps_val`), each writing its own score CSV and log file — all sharing one `val_config.yml`, differentiated purely by CLI overrides. This is the config-precedence design paying off at the pipeline level.

> [!TIP]
> The hardcoded `for i in $(seq 1 4)` depth assumes the script sits exactly three directories below the root (`src/experiments/<name>/`). If you add an experiment at a different nesting level — or copy a wrapper into a sibling repo — adjust the loop count, otherwise `cd` lands in the wrong directory and every relative path in the config silently breaks.

Sources: [train.sh](/src/experiments/esm2intermapcnn/train.sh#L1-L20), [test.sh](/src/experiments/esm2intermapcnn/test.sh#L1-L37), [val.sh](/src/experiments/esm2intermapcnn/val.sh#L1-L47), [clinvar wrapper](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps.sh#L1-L36)

## The Experiment-to-Script Mapping Matrix

The 12 experiment directories map onto 9 Python entry points under `src/scripts/`. The module name encodes the model family, while the YAML selects the concrete backbone and columns — so, for instance, `esm2/` and `saprot/` share the `train` module and differ only in their configs (`sqn_embed_model: esm2_650m` vs `saprot_650m`, and the `SaProtSeq` column).

| Experiment directory | Train entry point | Eval entry point | Model family |
|---|---|---|---|
| `esm2/` | `src.scripts.train` | `src.scripts.test` | Single-modality sequence (TransformerClassifier) |
| `saprot/` | `src.scripts.train` | `src.scripts.test` | Single-modality structure-aware sequence |
| `intermapcnn/` | `train_intermap` | `test_intermap` | Interaction-map CNN only |
| `esm2intermapcnn/` | `train_ensemble_intermap` | `test_ensemble_intermap` | ESM2 sequence + FINCHES intermap fusion |
| `esm2saprotintermapcnn/` | `train_ensemble_intermap2` | `test_ensemble_intermap2` | Triple fusion (sequence + 3Di + intermap) |
| `ensemble/` | `train_ensemble` | `test_ensemble` | Dual PLM ensemble (ESM2 + SaProt) |
| `ensemble_driver/` | `train_ensemble` | `test_ensemble` | Dual PLM ensemble, driver task |
| `ensemble_partner/` | `train_ensemble` | `test_ensemble` | Dual PLM ensemble, partner task |
| `clinvar/`, `denovo_db/` | — | `predict_delta_llps` | Mutation Δ-LLPS scoring |
| `mutagenesis/` | — | `predict_mutagenesis` | Per-residue saturation scan |
| `critical_region/` | — | `predict_critical_region` | Sliding-window region profiling |

Reading one entry point is therefore sufficient to understand an entire script family: `train_ensemble_intermap.py` documents in its usage header that it wires `LLPSDatasetPair` + `force_field_transform_factory` into `EnsembleIntermapClassifier`, and resolves every run parameter from the merged config dict before constructing the model and handing it to the shared `src.utils.trainer.train` loop.

Sources: [esm2/train.sh](/src/experiments/esm2/train.sh#L18), [intermapcnn/train.sh](/src/experiments/intermapcnn/train.sh#L19), [esm2saprotintermapcnn/train.sh](/src/experiments/esm2saprotintermapcnn/train.sh#L19-L20), [ensemble_driver/train.sh](/src/experiments/ensemble_driver/train.sh#L19), [train_ensemble_intermap.py](/src/scripts/train_ensemble_intermap.py#L1-L25)

## Applied Analysis Pipelines: Specialized Config Schemas

The four analysis directories reuse the same wrapper/precedence machinery but extend the config schema for mutation- and region-level tasks. The `clinvar/` delta-LLPS config demonstrates the **mutation-pair schema**: `ref_column1/2` and `alt_column1/2` point to reference and alternate sequences in both amino-acid and 3Di alphabets, `position_column` locates the variant, and a `mode` key selects between `protein_level` and `region_level` scoring. All analysis configs point `checkpoint_path` at the trained ensemble checkpoint `checkpoints/trained_models/ensemble_critical_region_h4_l1.pth` — analysis runs never retrain.

The `mutagenesis/` pipelines add a per-protein invocation model. `predict_mutagenesis.py` filters the input CSV by `uniprotid` and `genesymbol` (both read from the merged config, with matching `--uniprotid`/`--genesymbol` CLI overrides), extracts that protein's sequences, and calls `compute_mutagenesis` to score all 20 amino-acid substitutions at every position, writing a position-by-residue logits matrix to `score_path`:

| Pipeline | Config keys unique to task | Entry point behavior |
|---|---|---|
| `clinvar/*_delta_llps` | `ref_column1/2`, `alt_column1/2`, `position_column`, `mode` | Scores ref vs alt sequence pairs, Δ-LLPS per mutation |
| `clinvar/*_score`, `denovo_db/*` | mutation-pair schema | Single-pass scoring of the supplied CSV |
| `mutagenesis/*` | `uniprotid` + `uniprotid_column`, `genesymbol` + `genesymbol_column`, templated `score_path` | Row filter → saturation scan → logits CSV per gene |
| `critical_region/` | no `label_column` (profiling, not classification) | Sliding-window profiling over `PhaSePro_LLPS.csv` |

Two implementation details matter when operating these pipelines. First, `score_path` values in the mutagenesis configs are **templates** containing `{i}` and `{gene_symbol}` placeholders (e.g., `output/{i}_Top_Genes_Database_{gene_symbol}_mutagenesis.csv`), and the committed wrapper passes the template through verbatim — batch sweeps over many genes are expected to be driven externally, substituting the placeholders per gene. Second, the committed mutagenesis YAML files do **not** contain `uniprotid`/`genesymbol` keys, while the script reads `config['uniprotid']` unconditionally — so a bare invocation of the committed shell script will raise `KeyError` until those values are supplied via `--uniprotid`/`--genesymbol` or added to the YAML. Plan per-gene invocations accordingly.

Sources: [clinvar delta_llps config](/src/experiments/clinvar/ClinVar_Likely_Pathogenic_Benign_delta_llps_config.yml#L1-L52), [mutagenesis database config](/src/experiments/mutagenesis/mutagenesis_clinvar_top_genes_database.yml#L1-L49), [mutagenesis unique config](/src/experiments/mutagenesis/mutagenesis_clinvar_top_genes_unique.yml#L1-L49), [predict_mutagenesis.py](/src/scripts/predict_mutagenesis.py#L27-L44), [predict_mutagenesis.py main loop](/src/scripts/predict_mutagenesis.py#L95-L101), [critical_region config](/src/experiments/critical_region/phasepro_critical_region_config.yml#L1-L47)

## Running a Lifecycle End-to-End

A complete model-variant workflow is three shell calls from anywhere on disk — the wrappers handle relocation, directory creation, and logging themselves:

| Step | Command | Config role | Artifacts produced |
|---|---|---|---|
| 1. Train | `bash src/experiments/esm2intermapcnn/train.sh` | `train_config.yml` only | `checkpoints/trained_models/esm2intermapcnn_baseline_h4_l1.pth` |
| 2. Validate | `bash src/experiments/esm2intermapcnn/val.sh` | `val_config.yml` + per-split CLI overrides | 3 score CSVs in `output/`, 3 logs in `logging/` |
| 3. Test | `bash src/experiments/esm2intermapcnn/test.sh` | `test_config.yml` + `--data_path`/`--score_path` overrides | 1 score CSV + 1 log |

To create a **new experiment variant** without touching `src/scripts/`, replicate the convention: (1) create `src/experiments/<my_variant>/`; (2) copy the closest config triplet and edit only dataset columns, encoder selection, transformer hyperparameters, and output paths; (3) copy the matching `.sh` triplet and update the two hardcoded strings — `EXPERIMENT_DIR` and the `--config` path, plus output filenames; (4) run the three wrappers in order. The precedence model means you can iterate on hyperparameters (`--lr`, `--dropout`, `--epochs`) from the command line while keeping the committed YAML as the reproducible record of the canonical run.

| Symptom | Likely cause | Fix |
|---|---|---|
| `KeyError: 'uniprotid'` in mutagenesis | Keys absent from YAML and CLI | Pass `--uniprotid`/`--genesymbol` or add keys to the YAML |
| Score CSV written with literal `{i}` / `{gene_symbol}` in filename | Template `score_path` passed un-substituted | Substitute placeholders per gene when driving batches |
| Module not found / wrong relative paths | Shell run from copied location; 4× `dirname` depth no longer matches | Run the wrapper in place, or adjust the `seq 1 4` loop depth |
| Config edit has no effect | Overridden by a CLI flag in the `.sh` invocation | Check the `python -m` line in the wrapper — CLI wins over YAML |
| Checkpoint mismatch at eval time | `checkpoint_path` in `test_config.yml` doesn't match the trained variant | Align `output.checkpoint_path` across train/val/test configs |

Sources: [train.sh](/src/experiments/esm2intermapcnn/train.sh#L1-L20), [val.sh](/src/experiments/esm2intermapcnn/val.sh#L32-L46), [test.sh](/src/experiments/esm2intermapcnn/test.sh#L31-L37), [train_config.yml output section](/src/experiments/esm2intermapcnn/train_config.yml#L49-L53)

## Where to Go Next

This page covered orchestration; the following catalog pages explain what the orchestrated code actually does. For how the config's dataset section materializes into tensors, see [Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs). For why training only tunes the downstream transformer while the encoders stay frozen, see [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy). For what the evaluation wrappers measure once `test.sh` produces its score CSVs, see [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops). To understand the analysis configs' outputs in scientific terms, continue to [ClinVar Variant Impact Analysis](19-clinvar-variant-impact-analysis) and [de novo Mutations and Proteome Scanning](20-de-novo-mutations-and-proteome-scanning).