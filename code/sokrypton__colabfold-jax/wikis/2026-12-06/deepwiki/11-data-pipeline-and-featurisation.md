# Data Pipeline and Featurisation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [docs/input.md](docs/input.md)
- [src/alphafold3/common/folding_input.py](src/alphafold3/common/folding_input.py)
- [src/alphafold3/data/featurisation.py](src/alphafold3/data/featurisation.py)
- [src/alphafold3/data/pipeline.py](src/alphafold3/data/pipeline.py)
- [src/alphafold3/data/tools/shards.py](src/alphafold3/data/tools/shards.py)
- [src/alphafold3/model/atom_layout/atom_layout.py](src/alphafold3/model/atom_layout/atom_layout.py)
- [src/alphafold3/model/features.py](src/alphafold3/model/features.py)
- [src/alphafold3/model/network/featurization.py](src/alphafold3/model/network/featurization.py)
- [src/alphafold3/model/pipeline/pipeline.py](src/alphafold3/model/pipeline/pipeline.py)
- [src/alphafold3/model/pipeline/structure_cleaning.py](src/alphafold3/model/pipeline/structure_cleaning.py)
- [src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_1024.pkl](src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_1024.pkl)
- [src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_default.pkl](src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_default.pkl)

</details>



The data pipeline transforms raw inputs—such as JSON dialects, mmCIF files, sequences, and custom constraints—into numerical tensor batches ready for consumption by the AlphaFold 3 model graph and its vendor-ported variants [src/alphafold3/common/folding_input.py:20-69](), [src/alphafold3/data/featurisation.py:47-60](). It handles sequence parsing, multiple sequence alignment (MSA) searches, structural template retrieval, chemical component dictionary (CCD) lookups, atom layout normalisation, tokenisation, and bucketing [src/alphafold3/data/pipeline.py:39-161](), [src/alphafold3/model/pipeline/pipeline.py:100-148](), [src/alphafold3/model/features.py:181-206]().

```mermaid
title "Data Ingestion to Tensor Batch Pipeline"
graph TD
    A["RawInputJSON"] --> B["folding_input.Input"]
    B --> C["featurisation.featurise_input"]
    C --> D["pipeline.WholePdbPipeline"]
    D --> E["features.tokenizer"]
    E --> F["BatchDict"]
```
Sources: `src/alphafold3/common/folding_input.py`, `src/alphafold3/data/featurisation.py`, `src/alphafold3/model/pipeline/pipeline.py`, `src/alphafold3/model/features.py`

---

## 3.1 Input Formats and Folding Input

The ingestion layer defines structured dataclasses representing folding jobs, protein chains, RNA/DNA chains, ligands, and various chemical constraints [src/alphafold3/common/folding_input.py:44-126](), [docs/input.md:28-142](). It supports two primary JSON dialects (`alphafold3` and `alphafoldserver`), translating server-style inputs into native internal representations [docs/input.md:51-120](). It also parses covalent bonds via `bondedAtomPairs`, as well as spatial constraints like `PocketConstraint` and `ContactConstraint` used by conditioned models (such as Boltz-2 and Chai-1) [src/alphafold3/common/folding_input.py:59-118]().

For detailed information on dataclasses, JSON schemas, mmCIF ingestion, and constraint validation, see [Input Formats and Folding Input](#3.1).

Sources: `src/alphafold3/common/folding_input.py`, `docs/input.md`

---

## 3.2 MSA and Template Search Tools

To enrich sequence representations with evolutionary context and structural homologs, the pipeline executes search tools across sharded sequence and structure databases [src/alphafold3/data/pipeline.py:39-161](), [src/alphafold3/data/tools/shards.py:50-84](). Wrappers around Jackhmmer, Nhmmer, and Hmmsearch query databases formatted with `@NUM_SHARDS` specifications [src/alphafold3/data/tools/shards.py:50-84](). Protein, RNA, and DNA MSAs are parsed, deduplicated, paired across species, and combined with template hits retrieved via `templates.Templates` [src/alphafold3/data/pipeline.py:80-161]().

```mermaid
title "MSA and Template Tooling Architecture"
graph TD
    A["TargetSequence"] --> B["data/pipeline.py"]
    B --> C["msa.get_msa"]
    B --> D["templates_lib.Templates"]
    D --> E["structure_stores.StructureStore"]
    D --> F["tools/shards.parse_shard_spec"]
```
Sources: `src/alphafold3/data/pipeline.py`, `src/alphafold3/data/tools/shards.py`

For detailed information on tool wrappers, sharded database paths, MSA parsing, and feature generation, see [MSA and Template Search Tools](#3.2).

Sources: `src/alphafold3/data/pipeline.py`, `src/alphafold3/data/tools/shards.py`

---

## 3.3 Tokenisation, Atom Layout and Batch Features

Once sequences and templates are gathered, `WholePdbPipeline` processes the complete system structure [src/alphafold3/model/pipeline/pipeline.py:100-148](). The `tokenizer` maps flat atom representations (`AtomLayout`) into token-level structures, assigning one token per polymer residue or ligand atom [src/alphafold3/model/features.py:181-206](). Bucketing utilities (`calculate_bucket_size`) pad token dimensions to discrete intervals to prevent excessive JAX compilation cycles [src/alphafold3/model/pipeline/pipeline.py:57-86](). Model-side featurisation scripts (`featurization.py`) further adapt shapes and classes for specific backbones such as ESMFold2 [src/alphafold3/model/network/featurization.py:34-56]().

For detailed information on `WholePdbPipeline`, atom layouts, tokenisation rules, padding buckets, and structure cleaning, see [Tokenisation, Atom Layout and Batch Features](#3.3).

Sources: `src/alphafold3/model/pipeline/pipeline.py`, `src/alphafold3/model/features.py`, `src/alphafold3/model/network/featurization.py`

---

## 3.4 Structure and Chemical Component Libraries

The `structure/` package and its C++ bindings (`cif_dict`) handle structural file parsing, bond inference, and Chemical Component Dictionary (CCD) lookups [src/alphafold3/common/folding_input.py:33-42](). It manages standard and non-standard residues, leaving atoms, and RDKit-based conformer generation or CCD coordinate fallbacks [src/alphafold3/model/pipeline/structure_cleaning.py:78-152]().

For detailed information on chemical component registries, bond tables, coordinate fallbacks, and C++ CIF bindings, see [Structure and Chemical Component Libraries](#3.4).

Sources: `src/alphafold3/common/folding_input.py`, `src/alphafold3/model/pipeline/structure_cleaning.py`

---

## 3.5 Protein Language Models (ESM2 / ESM-C)

For models incorporating protein language models, JAX-native inference pipelines execute embedded representations with features such as int8 quantisation and rotary attention [src/alphafold3/model/network/featurization.py:34-56](). Language model shims bridge embedding outputs into pair and single representations compatible with the Evoformer or Pairformer trunks, alongside caching mechanisms to accelerate repeated evaluations.

For detailed information on JAX ESM inference, quantisation, shims, and embedding caches, see [Protein Language Models (ESM2 / ESM-C)](#3.5).

Sources: `src/alphafold3/model/network/featurization.py`

---