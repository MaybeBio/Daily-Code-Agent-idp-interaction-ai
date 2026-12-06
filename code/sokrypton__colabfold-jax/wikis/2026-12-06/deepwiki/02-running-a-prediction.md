# Running a Prediction

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [docs/input.md](docs/input.md)
- [docs/output.md](docs/output.md)
- [examples/barnase_barstar.json](examples/barnase_barstar.json)
- [examples/calmodulin_4calcium.json](examples/calmodulin_4calcium.json)
- [examples/erk2_phosphorylated.json](examples/erk2_phosphorylated.json)
- [examples/kras_g12c_sotorasib.json](examples/kras_g12c_sotorasib.json)
- [examples/methylated_dna.json](examples/methylated_dna.json)
- [examples/rnaseb_glycosylated.json](examples/rnaseb_glycosylated.json)
- [examples/streptavidin_biotin_smiles.json](examples/streptavidin_biotin_smiles.json)
- [examples/tetr_dimer_dna.json](examples/tetr_dimer_dna.json)
- [examples/tetr_dimer_tetracycline.json](examples/tetr_dimer_tetracycline.json)
- [run_alphafold.py](run_alphafold.py)
- [run_alphafold_test.py](run_alphafold_test.py)
- [src/alphafold3/common/folding_input.py](src/alphafold3/common/folding_input.py)
- [src/alphafold3/data/pipeline.py](src/alphafold3/data/pipeline.py)
- [src/alphafold3/data/tools/rdkit_utils.py](src/alphafold3/data/tools/rdkit_utils.py)
- [src/alphafold3/data/tools/shards.py](src/alphafold3/data/tools/shards.py)
- [src/alphafold3/model/model.py](src/alphafold3/model/model.py)
- [src/alphafold3/model/post_processing.py](src/alphafold3/model/post_processing.py)
- [src/alphafold3/model/scoring/chirality.py](src/alphafold3/model/scoring/chirality.py)
- [src/alphafold3/structure/mmcif.py](src/alphafold3/structure/mmcif.py)
- [src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_1024.pkl](src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_1024.pkl)
- [src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_default.pkl](src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_default.pkl)

</details>



## Purpose and Scope
This page documents the end-to-end execution of structure predictions using the `colabfold-jax` codebase via the primary command-line interface script, `run_alphafold.py`. It covers command-line flags, JSON input specifications and dialects, the output directory layout, confidence metrics (pLDDT, PAE, pTM, ipTM), and ranking file generation.

Sources: `run_alphafold.py:20-55`, `docs/input.md:1-20`, `docs/output.md:1-10`

---

## 1. `run_alphafold.py` CLI Flags
The entry point `run_alphafold.py` utilizes `absl.flags` to manage input/output specifications, control execution stages, locate third-party bioinformatics binaries, and configure database paths.

### Input and Output Flags
* `--json_path`: Path to a single input JSON file [run_alphafold.py:104-108]().
* `--input_dir`: Path to a directory containing multiple input JSON files [run_alphafold.py:109-113]().
* `--output_dir`: Target directory where results, embeddings, and CIF files are saved [run_alphafold.py:114-118]().
* `--model_dir`: Directory containing model weights. Defaults to `~/models` for AlphaFold 3 or per-model cache directories for ported models [run_alphafold.py:119-125]().
* `--download_weights`: Boolean flag determining whether missing ported model weights may be automatically fetched [run_alphafold.py:126-132]().

### Stage Control Flags
* `--run_data_pipeline`: Controls whether the MSA and template generation pipeline runs on inputs [run_alphafold.py:135-139]().
* `--run_inference`: Controls whether network inference runs [run_alphafold.py:140-144]().

### Binaries and Databases
The script accepts paths for sequence alignment binaries (`jackhmmer`, `nhmmer`, `hmmalign`, `hmmsearch`, `hmmbuild`) [run_alphafold.py:146-171]() and multi-string paths for search databases (`--db_dir`, `--small_bfd_database_path`, `--mgnify_database_path`, etc.) [run_alphafold.py:174-200]().

```mermaid
graph TD
    A["CLI Arguments"] --> B["run_alphafold.py"]
    B --> C["pipeline.py::_get_protein_msa_and_templates"]
    B --> D["ModelRunner::run_inference"]
    D --> E["post_processing.py::write_output"]
```
Sources: `run_alphafold.py:56-200`, `src/alphafold3/data/pipeline.py:80-161`

---

## 2. JSON Input Formats and Examples
Inputs are supplied via structured JSON files conforming to specific dialects. The codebase supports two primary dialects: `alphafold3` (custom native format) and `alphafoldserver` (compatible with the AlphaFold Server specification) [docs/input.md:28-65]().

### Top-Level JSON Structure
The `alphafold3` dialect expects a single dictionary per file containing:
* `name`: Job identifier used for output file prefixing [docs/input.md:126-127]().
* `modelSeeds`: A sequence of integer random seeds [docs/input.md:128]().
* `sequences`: A list containing entity mappings (`protein`, `rna`, `dna`, `ligand`) [docs/input.md:129-134]().
* `bondedAtomPairs`: Optional list of covalent crosslinks [docs/input.md:135]().
* `constraints`: Optional `PocketConstraint` or `ContactConstraint` objects [src/alphafold3/common/folding_input.py:59-119]().
* `userCCD` or `userCCDPath`: Custom Chemical Component Dictionary definitions [docs/input.md:137-138]().
* `dialect` and `version`: Must be set to `"alphafold3"` and an integer version (e.g., `4`), respectively [docs/input.md:139-140]().

```mermaid
graph TD
    CLI["run_alphafold.py"] -->|--json_path| FI["folding_input.py"]
    FI -->|Detect Dialect| DA{"Dialect?"}
    DA -->|alphafoldserver| CONV["Convert to alphafold3"]
    DA -->|alphafold3| PARSE["Parse Sequences & Constraints"]
    CONV --> PARSE
    PARSE --> FEAT["Featurisation Pipeline"]
```
Sources: `src/alphafold3/common/folding_input.py:33-142`, `docs/input.md:121-158`

---

## 3. Output Directory Layout
For each executed job, `run_alphafold.py` creates a sanitized output directory containing sample subdirectories, ranking summaries, and optional serialized tensors [docs/output.md:7-67]().

### Directory Tree Example
```text
hello_fold/
├── seed-1234_distogram                        # Only if --save_distogram=true
│   └── hello_fold_seed-1234_distogram.npz     # Shape: (num_tokens, num_tokens, 64)
├── seed-1234_embeddings                       # Only if --save_embeddings=true
│   └── hello_fold_seed-1234_embeddings.npz    # Single and pair embeddings
├── seed-1234_sample-0/
│   ├── hello_fold_seed-1234_sample-0_confidences.json
│   ├── hello_fold_seed-1234_sample-0_model.cif
│   └── hello_fold_seed-1234_sample-0_summary_confidences.json
├── TERMS_OF_USE.md
├── hello_fold_confidences.json
├── hello_fold_data.json
├── hello_fold_model.cif
├── hello_fold_ranking_scores.csv
└── hello_fold_summary_confidences.json
```
Large output files can be compressed using Zstandard (`.zst`) via `--compress_large_output_files=true` [docs/output.md:65-66]().

Sources: `src/alphafold3/model/post_processing.py:99-146`, `docs/output.md:1-103`

---

## 4. Ranking and Confidence Files
Model outputs are processed by `src/alphafold3/model/post_processing.py`, generating standardized confidence summaries and mmCIF coordinate structures [src/alphafold3/model/post_processing.py:57-96]().

### Core Confidence Metrics
* **pLDDT**: Per-atom confidence estimate mapped to a 0–100 scale, stored in the B-factor column of the output mmCIF file [docs/output.md:109-118]().
* **PAE (Predicted Aligned Error)**: Matrix estimating relative positional and orientational error between token pairs [docs/output.md:119-126]().
* **pTM and ipTM**: Global structure and interface accuracy metrics derived from TM-score [docs/output.md:127-130]().

The top-ranking prediction across all seeds and samples—determined by `<job_name>_ranking_scores.csv`—is copied to the root output directory as `<job_name>_model.cif` [docs/output.md:42-55]().

Sources: `src/alphafold3/model/post_processing.py:34-96`, `docs/output.md:105-130`

---