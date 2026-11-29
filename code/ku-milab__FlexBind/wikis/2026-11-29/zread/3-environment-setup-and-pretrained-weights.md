

This page covers everything needed to get a working FlexBind runtime: creating the pinned Conda environment from `environment.yaml`, optionally installing the fused Mamba CUDA kernel, and downloading the two families of pretrained weights (the frozen ProtT5-XL-U50 encoder and the FlexBind task checkpoints). By the end you will understand not only *which commands to run*, but *why each artifact exists* and *where it plugs into the pipeline* — so the environment you build matches the one the paper's results were produced with. We deliberately stay within setup territory; data preprocessing, training mechanics, and checkpoint internals are covered by their dedicated pages linked at the end.

## Setup Artifacts at a Glance

Four files in the repository carry all the setup logic, and each one plays a distinct role. The annotated tree below highlights them in the context of the full project so you can see the boundary between "setup" and "everything else":

```
FlexBind/
├── README.md                        # canonical install commands + quick-start examples
├── environment.yaml                 # ★ pinned Conda environment definition ("flexbind")
├── configs/
│   └── default_config.yaml          # ★ hyperparameters; ties into the optional Mamba kernel
├── models/                          # (architecture — not needed for setup)
├── scripts/                         # (pipeline — extract_embeddings.py consumes the weights)
│   └── extract_embeddings.py        # ★ default consumer of prott5_weights.bin
└── weights/
    ├── README.md                    # ★ full download script (ProtT5 + Google Drive gdown)
    └── download_weights.sh          # ★ ProtT5-only download shortcut
```

Sources: [README.md](/README.md#L50-L56), [environment.yaml](/environment.yaml#L1-L5), [weights/README.md](/weights/README.md#L1-L16), [configs/default_config.yaml](/configs/default_config.yaml#L1-L19)

## Creating the Conda Environment

The entire dependency stack is defined in a single [environment.yaml](/environment.yaml#L1-L5) file that creates an environment named `flexbind`. Unlike a loose `requirements.txt`, this file pins exact build strings for every package (`package=version=build`), which guarantees that the binary-level compatibility between Python, CUDA libraries, and the BLAS backend matches the authors' setup. The channels are ordered `pytorch → nvidia → defaults`, which controls where Conda searches for the CUDA runtime packages that PyTorch's GPU support is built on.

Creating the environment is the first two commands of the documented installation procedure, followed by one optional step:

```bash
conda env create -f environment.yaml
conda activate flexbind
# optional, recommended for speed (fused CUDA selective scan; a pure-PyTorch fallback is built in)
pip install mamba-ssm
```

Sources: [README.md](/README.md#L59-L66), [environment.yaml](/environment.yaml#L1-L5)

The core of the stack is Python 3.10.18 paired with the PyTorch 2.6.0 series compiled for CUDA 12.4 (installed via pip inside the Conda env, alongside its NVIDIA runtime wheels), plus the scientific packages that training, evaluation, and plotting depend on. The table below summarizes the packages you will actually interact with, as opposed to the transitive libraries also pinned in the file:

| Package | Pinned Version | Role in FlexBind |
|---|---|---|
| python | 3.10.18 | Interpreter for all `scripts/` entry points |
| torch / torchvision / torchaudio | 2.6.0+cu124 series | Training, inference, CWT and Mamba layers |
| transformers | 4.56.1 | Loads ProtT5 `T5EncoderModel` + `T5Tokenizer` from Hugging Face |
| numpy / scipy / scikit-learn | 2.0.1 / 1.15.3 / 1.7.1 | Embedding arrays (`npz`), bootstrap statistics, metrics |
| matplotlib | 3.10.0 | Plotting utilities |
| triton | 3.2.0 | GPU kernel compilation backend used by PyTorch |
| pyyaml | 6.0.2 | Parses `configs/default_config.yaml` |
| huggingface-hub / tokenizers / sentencepiece / safetensors | 0.34.4 / 0.22.0 / 0.2.1 / 0.6.2 | Model/tokenizer download, T5 SentencePiece model, safe weight serialization |

Sources: [environment.yaml](/environment.yaml#L105-L112), [environment.yaml](/environment.yaml#L132-L163), [scripts/extract_embeddings.py](/scripts/extract_embeddings.py#L37-L51)

### The Optional Mamba Kernel: One Config Flag, Two Execution Paths

This is the only genuinely optional dependency, and it deserves careful attention because it interacts with `configs/default_config.yaml`. The config sets `use_fused_kernel: true`, meaning FlexBind prefers the fused selective-scan CUDA kernel from `mamba-ssm` when it is installed. However, the repository ships a **pure-PyTorch fallback** that computes the identical selective scan without any custom kernel, and — critically — the parameterization of the Mamba blocks is identical in both settings. That means any checkpoint saved in one configuration loads cleanly in the other; installing `mamba-ssm` is purely a throughput optimization, never a correctness requirement.

> [!TIP]
> Even though `use_fused_kernel: true` is the default in the config, you can run the full pipeline without ever installing `mamba-ssm`. The fallback path produces the same mathematics, so checkpoints trained with the fused kernel and evaluated without it (or vice versa) remain fully compatible — this is stated explicitly in the README and is what makes the 10-seed experiment protocol portable across machines with and without GPU kernel support.

Sources: [configs/default_config.yaml](/configs/default_config.yaml#L7-L19), [environment.yaml](/environment.yaml#L161-L163), [README.md](/README.md#L64-L69)

## The Two Families of Pretrained Weights

FlexBind's pretrained weights are not a single blob — they are two conceptually different asset families with different sources, different download methods, and different consumers. Confusing them is the most common beginner mistake, so the distinction is worth making explicit before running any download script.

| Asset Family | What It Is | Source | Lands At | Consumed By |
|---|---|---|---|---|
| **ProtT5-XL-U50 encoder** | Frozen protein language model producing `(L, 1024)` per-residue embeddings | Hugging Face: `Rostlab/prot_t5_xl_uniref50` | `weights/prott5_weights.bin` | `scripts/extract_embeddings.py` |
| **FlexBind task checkpoints** | Fully trained FlexBind models (one per benchmark set / seed) | Google Drive folder (via `gdown`) | `weights/*.pt` | `scripts/predict.py`, `scripts/evaluate.py` |

The first family is the *frozen* encoder: FlexBind never fine-tunes ProtT5; it only consumes its 1024-dimensional output, which is why `d_plm: 1024` is hard-coded in the model config. The second family is FlexBind's own learned parameters — the shared wavelet front-end, task branches, and Mamba blocks described in the Deep Dive pages. For a deeper look at what sits inside a `.pt` file, see [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).

Sources: [weights/README.md](/weights/README.md#L8-L15), [configs/default_config.yaml](/configs/default_config.yaml#L7-L19), [scripts/extract_embeddings.py](/scripts/extract_embeddings.py#L1-L9)

## Downloading the Weights

The README's canonical download procedure is short and only covers the ProtT5 encoder:

```bash
cd weights
bash download_weights.sh
cd ..
```

Internally, `weights/download_weights.sh` issues a single `wget -nc` command that fetches `pytorch_model.bin` from the official Hugging Face repository `Rostlab/prot_t5_xl_uniref50` and saves it as `weights/prott5_weights.bin`. The `-nc` (no-clobber) flag makes the script idempotent: re-running it never re-downloads a file that already exists. The script then prints a note that the FlexBind trained models are *already present* in the `weights/` directory of the repository — meaning that if you cloned the repo with its weights intact, no further action is needed for the task checkpoints.

Sources: [README.md](/README.md#L71-L78), [weights/download_weights.sh](/weights/download_weights.sh#L1-L9)

There is, however, a second, more complete script variant documented in `weights/README.md` that adds the Google Drive step for the FlexBind checkpoints. It installs the `gdown` utility and recursively downloads an entire Drive folder into `./`, expecting all resulting `.pt` files to end up in `weights/`:

```bash
# 2. Download FlexBind Pretrained Final Weights from Google Drive
pip install gdown
gdown --folder https://drive.google.com/drive/folders/1_bvX7NDH632E4ju6NmUOi1DO_ZDu2odq?usp=drive_link -O ./
```

> [!TIP]
> The two files are easy to mix up: `weights/download_weights.sh` fetches **only ProtT5** and assumes FlexBind checkpoints ship with the repo, while `weights/README.md` contains the same script **plus** the `gdown` Google Drive download for the trained `.pt` checkpoints. If your clone did not include the checkpoint files, the `gdown` command from `weights/README.md` is the way to recover them.

Sources: [weights/README.md](/weights/README.md#L1-L16), [weights/download_weights.sh](/weights/download_weights.sh#L4-L9)

## How the Weights Plug Into the Pipeline

Understanding the wiring makes troubleshooting trivial later. The `prott5_weights.bin` file is consumed by exactly one entry point: `scripts/extract_embeddings.py`. Its default behavior actually **does not need the downloaded file at all** — `load_prott5` calls `T5EncoderModel.from_pretrained("Rostlab/prot_t5_xl_uniref50")` (the default value of `--model_name`), which pulls architecture + weights straight from the Hugging Face hub cache. The downloaded `.bin` file becomes relevant when you pass it explicitly via `--state_dict`, in which case the pre-trained PyTorch state dict is loaded into the encoder with `strict=False`, deliberately ignoring decoder keys (the decoder is discarded — only the encoder half of T5 is used, frozen via `requires_grad_(False)`).

The trained FlexBind checkpoints follow the opposite path: they are loaded by `predict.py`, `evaluate.py`, and `train.py` from `checkpoints/<name>/seed<k>/best.pt` at runtime, with no download step at inference time — they just need to exist on disk once obtained. The full data flow across both weight families looks like this:

```mermaid
flowchart LR
    subgraph setup["Setup (this page)"]
        HF1["Hugging Face<br/>Rostlab/prot_t5_xl_uniref50"] -->|wget -nc| BIN["weights/prott5_weights.bin"]
        HF2["Hugging Face hub cache<br/>(automatic, default path)"]
        GD["Google Drive folder"] -->|gdown --folder| PT["FlexBind *.pt checkpoints<br/>(weights/ + checkpoints/)"]
    end

    subgraph pipeline["Runtime pipeline"]
        BIN -->|"--state_dict<br/>(optional, strict=False)"| EXT["extract_embeddings.py<br/>T5EncoderModel (frozen)"]
        HF2 -->|"from_pretrained<br/>(default)"| EXT
        EXT -->|".npz (L×1024 per residue)"| TRAIN["train.py / predict.py / evaluate.py"]
        PT -->|"torch.load"| TRAIN
    end

    TRAIN --> OUT["Residue-level probabilities<br/>IDR / protein / RNA / DNA"]
```

Two invariants in this diagram are enforced by code rather than convention: the embedding dimension saved to `.npz` is recorded as `dim=1024`, matching `d_plm: 1024` in the config; and the encoder output feeds FlexBind as *input features*, never as trainable parameters.

Sources: [scripts/extract_embeddings.py](/scripts/extract_embeddings.py#L37-L51), [scripts/extract_embeddings.py](/scripts/extract_embeddings.py#L80-L101), [configs/default_config.yaml](/configs/default_config.yaml#L7-L10)

## Verification and Troubleshooting

A quick smoke test confirms every layer of the setup. After activating the environment, verify GPU visibility with `python -c "import torch; print(torch.__version__, torch.cuda.is_available())"`, then run the embedding extractor on a tiny FASTA file — a successful run exercises PyTorch, transformers, Hugging Face hub access (or your local `--state_dict`), and NumPy in one shot. The table below maps the failure modes beginners hit most often to their root causes, all of which trace back to a specific setup file:

| Symptom | Likely Cause | Fix |
|---|---|---|
| `T5Tokenizer`/`T5EncoderModel` import or SentencePiece errors | `transformers` / `sentencepiece` missing or version mismatch | Recreate env from `environment.yaml` verbatim |
| CUDA unavailable / driver mismatch | pip `torch==2.6.0+cu124` mixed with a different local CUDA | Use the env as pinned; the conda CUDA runtime packages are included |
| ProtT5 download fails or is slow | Hugging Face connectivity | Retry `download_weights.sh` (`-nc` resumes safely) or let `extract_embeddings.py` fetch from the hub cache |
| FlexBind `.pt` checkpoints missing after clone | Repo weights not included in your clone | Run the `gdown --folder ...` command from `weights/README.md` |
| Warning about missing encoder keys when loading `--state_dict` | Expected: decoder-only keys are skipped by design (`strict=False`) | Harmless; only encoder keys matter |
| No speed gain from Mamba blocks | `mamba-ssm` not installed (optional kernel) | `pip install mamba-ssm`; correctness is unaffected either way |

Sources: [scripts/extract_embeddings.py](/scripts/extract_embeddings.py#L41-L47), [environment.yaml](/environment.yaml#L155-L163), [weights/README.md](/weights/README.md#L8-L15), [README.md](/README.md#L64-L69)

## Where to Go Next

With the environment active and weights in place, the natural progression through the catalog is: re-verify the entry commands in [Quick Start](2-quick-start), then turn the encoder you just set up into actual inputs via [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction) (which details the `.npz` format and the `extract_embeddings.py` workflow), and finally launch your first run with [Training Your First Model](5-training-your-first-model). When you want to understand *why* the optional `mamba-ssm` kernel matters or what every field in `default_config.yaml` controls, continue to [Mamba Selective State-Space Blocks](11-mamba-selective-state-space-blocks) and [Configuration Reference](15-configuration-reference).
