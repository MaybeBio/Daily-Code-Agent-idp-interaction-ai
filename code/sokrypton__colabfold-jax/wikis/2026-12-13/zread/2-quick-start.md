

This page takes you from a bare machine to your first predicted 3D structure. `colabfold-jax` is a fork of DeepMind's AlphaFold 3 — a JAX implementation of the full inference pipeline, published on PyPI as `alphafold3-colabfold` — that runs **19 models** behind a single `--model` flag: 17 on AlphaFold 3's shared graph plus two AlphaFold 2 models. The fastest beginner path needs no genetic databases, no manual weight downloads, and about four commands: install, pick an example input, choose a model, run. Everything else on this page fills in the details of those four steps.

![AlphaFold 3 project header](https://github.com/sokrypton/colabfold-jax/blob/main/docs/header.jpg?raw=true)

The annotated project layout below shows where each step of this guide lives in the repository — you will touch `run_alphafold.py`, `examples/`, and `docs/` today; the rest is for later reading.

```text
colabfold-jax/
├── run_alphafold.py            # ← the entry point you will call
├── run_alphafold_data_test.py  # CPU sanity check for a fresh install
├── fetch_databases.sh          # optional: local genetic databases (~630 GB)
├── examples/                   # 13 ready-to-fold input JSONs
├── docs/                       # installation, input, output guides
├── docker/Dockerfile           # container build
├── converters/                 # PyTorch → JAX weight conversion (dev-facing)
└── src/alphafold3/             # the JAX package published to PyPI
```

Sources: [README.md](README.md#L1-L27), [README.md](README.md#L29-L53), [docs/installation.md](docs/installation.md#L1-L24)

## The Journey at a Glance

The whole Quick Start fits in one diagram. Note the two decision points that beginners hit first: where the MSAs (multiple sequence alignments used to infer evolutionary constraints) come from, and whether this is the first run of a given model — because the first run triggers an automatic weight download and everything after it is offline.

```mermaid
flowchart LR
    A["Step 1<br/>Install<br/>(Colab, Docker or uv)"] --> B["Step 2<br/>Write input JSON"]
    B --> C{"Where do MSAs<br/>come from?"}
    C -->|"ColabFold server"| D["--use_msa_server<br/>--norun_data_pipeline"]
    C -->|"local databases"| E["fetch_databases.sh<br/>~630 GB on disk"]
    D --> F["Step 3<br/>run_alphafold.py<br/>--model=name"]
    E --> F
    F --> G{"First run of<br/>this model?"}
    G -->|"yes"| H["Weights fetched from<br/>Hugging Face, cached"]
    G -->|"no"| I["Weights loaded<br/>from local cache"]
    H --> J["Step 4<br/>GPU inference"]
    I --> J
    J --> K["Output directory<br/>model.cif + confidences"]
```

Sources: [README.md](README.md#L237-L257), [examples/README.md](examples/README.md#L40-L56), [docs/installation.md](docs/installation.md#L204-L249)

## Step 1: Install

There are three supported routes, and the right one depends on where you are starting from. All routes run the same entry point, so you can switch later without relearning anything.

| Route | Best for | The one command that matters |
|---|---|---|
| **Colab notebook** | Zero-setup first contact | `ColabFold2_preview.ipynb` installs the PyPI package for you |
| **Docker** | Reproducible GPU servers | `docker build -t alphafold3 -f docker/Dockerfile .` |
| **uv (local)** | Development and CPU-only runs | `uv sync --group runtime && uv run build_data` |

For Colab, use [ColabFold2_preview.ipynb](https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/ColabFold2_preview.ipynb) — it installs this package from PyPI, and you skip everything else in this step. For a self-managed GPU machine, the Docker path needs Linux, an NVIDIA driver, the NVIDIA container toolkit, and CUDA 12.6 on the host; the detailed driver and rootless-Docker setup is in the installation guide. For a local (non-Docker) install, clone the repository and run `uv venv --python 3.12`, `source .venv/bin/activate`, then `uv sync --group runtime` and `uv run build_data` — note that JAX, Haiku and RDKit live in the `runtime` dependency group, so a plain `uv sync` is not enough.

Sources: [README.md](README.md#L445-L450), [docs/installation.md](docs/installation.md#L7-L24), [docs/installation.md](docs/installation.md#L294-L309), [docs/installation.md](docs/installation.md#L507-L535)

Verify the install before spending GPU time. For a local install, run the data test (`uv run python run_alphafold_data_test.py`); for any route, listing the CLI flags confirms the entry point works: `python run_alphafold.py --help`.

Sources: [docs/installation.md](docs/installation.md#L537-L541), [docs/installation.md](docs/installation.md#L376-L383)

> [!TIP]
> You do **not** need the 630 GB of genetic databases to fold your first structure. Pass `--use_msa_server --norun_data_pipeline` and the MSAs come from ColabFold's public MMseqs2 server instead — that is the difference between a five-minute setup and a multi-hour database download.

## Step 2: Get an Input JSON

The input is a single JSON file in the `alphafold3` dialect describing what to fold — sequences, chain IDs, seeds, ligands. This minimal example (a homodimeric protein) is all you need for a first run:

```json
{
  "name": "2PV7",
  "sequences": [
    {
      "protein": {
        "id": ["A", "B"],
        "sequence": "GMRESYANENQFGFKTINSDIHKIVIVGGYGKLGGLFARYLRASGYPISILDREDWAVAESILANADVVIVSVPINLTLETIERLKPYLTENMLLADLTSVKREPLAKMLEVHTGAVLGLHPMFGADIASMAKQVVVRCDGRFPERYEWLLEQIQIWGAKIYQTNATEHDHNMTYIQALRHFSTFANGLHLSKQPINLANLLALSSPIYRLELAMIGRLFAQDAELYADIIMDKSENLAVIETLKQTYDEALTFFENNDRQGFIDAFHKVRDWFGDYSE"
      }
    }
  ],
  "modelSeeds": [1],
  "dialect": "alphafold3",
  "version": 1
}
```

Rather than writing your own, start from `examples/` — thirteen curated inputs that double as a smoke test, each exercising a different capability:

| Example | What it demonstrates |
|---|---|
| `ubiquitin_monomer.json` | The simplest input: one protein chain (76 aa) |
| `barnase_barstar.json` | A heterodimer: two different protein chains |
| `tetr_dimer_tetracycline.json` | A dimer with a CCD ligand |
| `streptavidin_biotin_smiles.json` | A ligand given as a SMILES string |
| `u1a_rna_hairpin.json` | Protein–RNA complex |
| `tetr_dimer_dna.json` | Protein–DNA complex |

None of the examples carry their own MSA or templates, so they need either the local data pipeline or the ColabFold MSA server. Before touching a GPU, you can validate any input in seconds with a CPU-only parse check:

```sh
JAX_PLATFORMS=cpu python -c '
import sys
from alphafold3.common import folding_input
for p in sys.argv[1:]:
  print(p, folding_input.Input.from_json(open(p).read(), json_path=p).name)
' examples/*.json examples/regression/*.json
```

Sources: [README.md](README.md#L452-L470), [examples/README.md](examples/README.md#L7-L21), [examples/README.md](examples/README.md#L29-L40)

## Step 3: Choose a Model and Run

This is the fork's defining convenience: you do **not** have to do anything to get weights for 18 of the 19 models. The first run of a model downloads its converted weights from `huggingface.co/sokrypton/af3-any-model` and caches them — every run after that is offline. Weights land in `~/.cache/alphafold3/weights/<model>/`, or under `$AF3_WEIGHTS_DIR` if set; pass `--model_dir` to point at a local directory instead and skip the download entirely.

```sh
python run_alphafold.py \
  --model=openfold3 \
  --json_path=fold_input.json \
  --output_dir=./output/
```

Downloads default to **int8 precision** — the same weights stored as 8-bit and expanded back when the model loads, a storage format rather than a compute change; inference is unchanged, and `--weights_precision` selects `fp32`/`fp16`/`int8`, each cached in its own directory so one never silently substitutes for another.

Good first models, with their licence situation:

| `--model` | Notes | Licence | Weights handling |
|---|---|---|---|
| `boltz2` | AF3 graph, trained for cyclic inputs | MIT | auto-download |
| `openfold3` | AF3 graph, open family | Apache 2.0 | auto-download |
| `protenix2` | AF3 graph, ByteDance | Apache 2.0 | auto-download |
| `esmfold2` | folds from ESM-C tower instead of an MSA | MIT | auto-download (tower too) |
| `chai1` | folds with an ESM2 3B tower | Apache 2.0 | auto-download (tower too) |
| `alphafold3` | Google DeepMind's own | DeepMind terms | **you must supply via `--model_dir`** |
| `af2_ptm` / `af2_multimer` | AlphaFold 2 sibling engine | CC BY 4.0 | auto-download from DeepMind release |

The single exception is `--model=alphafold3`: DeepMind's parameters are not this fork's to redistribute, so you download `af3.bin.zst` from Google yourself and point `--model_dir` at your copy. Note also that `chai1` and the `esmfold2` family fold with a protein language model in-process, fetched on first use (2.5 GB for ESM2, 5.5 GB for ESM-C 6B); `--nouse_esm_embeddings` folds without it but produces a genuinely different model rather than a slightly worse one.

Sources: [README.md](README.md#L237-L257), [README.md](README.md#L259-L265), [README.md](README.md#L303-L308), [README.md](README.md#L54-L199), [README.md](README.md#L363-L384)

> [!TIP]
> Docker users: the weight cache lives inside the container's filesystem and is lost with it. Mount a host directory (`--volume $HOME/af3_weights:/root/.cache/alphafold3/weights`) so the multi-GB download happens exactly once.

The two remaining flags decide *which parts* of the run execute. `--run_data_pipeline` (default true) is the CPU-only genetic and template search; `--run_inference` (default true) is the GPU stage. The beginner combination for a first fold — ColabFold server for MSAs, no local databases — looks like this:

```sh
python run_alphafold.py \
  --model=boltz2 \
  --json_path=examples/ubiquitin_monomer.json \
  --output_dir=./output \
  --use_msa_server \
  --norun_data_pipeline
```

Sources: [README.md](README.md#L488-L496), [examples/README.md](examples/README.md#L40-L56)

### What Happens Inside One Run

For architectural orientation before you read the deep-dive pages: the CLI resolves your `--model` through the model registry (which selects config shapes, forward branches and input conventions), the data pipeline turns your JSON into features (MSAs and templates), and the chosen engine — the shared AF3 pair+single trunk with a diffusion sampler, or the AlphaFold 2 sibling network — consumes features plus weights to produce coordinates, written by one shared output writer.

```mermaid
flowchart TB
    subgraph run["One run of run_alphafold.py"]
        direction LR
        J["fold_input.json"] --> DP["Data pipeline<br/>MSA + template search<br/>(CPU, skippable)"]
        DP --> FA["Featurisation"]
        MR["model_registry<br/>--model selects config<br/>and forward branch"] --> FP["Forward pass<br/>af3 graph or af2 sibling<br/>(GPU)"]
        W["Weights<br/>(cache or --model_dir)"] --> FP
        FA --> FP
        FP --> OW["Output writer<br/>mmCIF, confidences,<br/>ranking_scores.csv"]
    end
```

Sources: [README.md](README.md#L29-L53), [docs/output.md](docs/output.md#L1-L12)

## Step 4: Read Your Output

Every `--model` writes the same file layout through the same writer, into a directory named after the sanitized job name (a timestamp is appended if it already exists). For a job run with one seed and five samples you get:

```text
hello_fold/
├── seed-1234_sample-0/            # ...one such dir per seed × sample
│   ├── hello_fold_seed-1234_sample-0_confidences.json
│   ├── hello_fold_seed-1234_sample-0_model.cif
│   └── hello_fold_seed-1234_sample-0_summary_confidences.json
├── TERMS_OF_USE.md                # follows the weights that made the prediction
├── hello_fold_confidences.json
├── hello_fold_data.json           # your input + MSAs/templates added by the pipeline
├── hello_fold_model.cif           # ← top-ranked structure, opens in any mol viewer
├── hello_fold_ranking_scores.csv  # seed, sample, ranking_score for all predictions
└── hello_fold_summary_confidences.json
```

The two files most beginners care about: `<job>_model.cif` is the top-ranked predicted structure in mmCIF format (convertible to PDB with any standard tool), and `<job>_ranking_scores.csv` tells you which of your seed/sample combinations won. Inside the confidence JSONs, the main metrics are **pLDDT** — a per-atom 0–100 confidence estimate — and **PAE**, an estimate of relative-position error between token pairs. Optional extras like the distogram and embeddings are written only behind `--save_distogram` / `--save_embeddings` flags.

Sources: [docs/output.md](docs/output.md#L12-L100), [docs/output.md](docs/output.md#L102-L120), [README.md](README.md#L498-L510)

## Troubleshooting First Runs

| Symptom | Cause | Fix |
|---|---|---|
| Weights re-download on every run (Docker) | cache lives inside the container | mount `$HOME/af3_weights:/root/.cache/alphafold3/weights` |
| "Cannot find weights" with `--model=alphafold3` | DeepMind params are not redistributable | download `af3.bin.zst` yourself, pass `--model_dir` |
| Runs on macOS but absurdly slow | JAX has no native Mac GPU support | CPU-only mode: `--jax_backend=cpu --flash_attention_implementation=xla` (roughly 100× slower than GPU) |
| Input JSON rejected before any GPU work | JSON parse or dialect error | run the CPU parse check from Step 2 |
| OOM or failure on a long sequence | GPU memory limit | verified capacity is ~5,120 tokens on an 80 GB A100/H100; use shorter inputs or a bigger GPU |
| Unexpected result and you suspect the port | — | check the parity table: each model is graded against its own vendor's stock code |

Sources: [docs/installation.md](docs/installation.md#L288-L292), [docs/installation.md](docs/installation.md#L499-L511), [docs/installation.md](docs/installation.md#L7-L24), [README.md](README.md#L208-L235), [README.md](README.md#L512-L520)

## Where to Go Next

You have now completed one full cycle: install → input → model → run → output. The natural progression through this catalog:

1. **[Model Selection & Weights](3-model-selection-and-weights)** — you used one model today; this page explains all 19 and the int8/fp16/fp32 weight engineering behind them.
2. **[Input JSON Format](4-input-json-format)** — ligands, ions, modifications, bonds and everything else the JSON dialect supports.
3. **[Output & Confidence Scores](5-output-and-confidence-scores)** — a full treatment of pLDDT, PAE and ranking.
4. When you are ready for internals: **[Architecture Overview](6-architecture-overview)**, then **[MSA Search & ColabFold Server](20-msa-search-and-colabfold-server)** if you outgrow the public server, and **[Performance, Memory & GPU Portability](23-performance-memory-and-gpu-portability)** when throughput matters.
