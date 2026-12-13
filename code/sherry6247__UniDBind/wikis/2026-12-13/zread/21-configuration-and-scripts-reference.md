

This page is the operational reference for every configuration surface in UniDBind: the conda environment spec, the two shell entry scripts, the CLI arguments of the training, evaluation, and single-sequence inference entry points, and the preprocessing tool flags. UniDBind deliberately avoids config files for model runs — all runtime configuration flows through command-line arguments defined by `argparse`, then gets persisted into checkpoints so evaluation can reconstruct the training setup. Understanding that **args → checkpoint → eval** contract is the key to operating this codebase correctly.

```mermaid
flowchart LR
    subgraph Scripts["scripts/"]
        A["run_train.sh<br/>(path + hyperparams)"]
        B["run_evalute_hybrid.sh<br/>(checkpoint + pssm_root)"]
    end
    subgraph CLI["argparse surfaces"]
        C["mv_dbrpred.train"]
        D["mv_dbrpred.evaluate_hybrid"]
        E["preprocess_folder/*.py"]
    end
    subgraph Artifacts["out_dir artifacts"]
        F["best.pt<br/>(embeds vars(args))"]
        G["train_summary.json"]
        H["metrics_{split}.json<br/>predictions/"]
    end
    A --> C
    E -->|esm2_root / pssm_root / ss_root / sasa_root| C
    C --> F & G
    F -->|"ckpt['args'] → hidden_dim, esm2_root"| D
    G -.->|"verify pssm_root match"| B
    B --> D
    D --> H
```

Sources: [README.md](README.md#L59-L77), [train.py](mv_dbrpred/train.py#L224-L255), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L238-L243)

## Conda Environment Configuration

The single source of dependency truth is `environment.yml`, which defines an environment named `dbrpred`. Install it with the documented command `conda env create -f environment.yml`. The spec pins an exact-resolved set of packages across conda-forge (plus Tsinghua mirror channels and `defaults`), so rebuilding reproduces the reference runtime bit-for-bit. The scientifically relevant pins are Python 3.12 (cpython build), NumPy 1.26.4, and scikit-learn/scipy for metrics; the deep-learning stack lives in the `pip:` section, where PyTorch 2.6.0 is locked to CUDA 12.4 wheels (`torch==2.6.0+cu124`, `nvidia-cudnn-cu12==9.1.0.70`, `triton==3.2.0`).

| Component | Pinned version | Source section | Role |
| --- | --- | --- | --- |
| Python | 3.12.13 (cpython) | conda dependencies | Interpreter |
| torch | 2.6.0+cu124 | pip | Training/inference backend |
| nvidia-cudnn-cu12 | 9.1.0.70 | pip | GPU kernels for cu124 stack |
| numpy | 1.26.4 | conda | Feature arrays, `.npy` I/O |
| scikit-learn / scipy | 1.8.0 / 1.17.1 | conda | Metrics and numerical routines |
| tqdm / pandas / matplotlib | 4.67.3 / 3.0.1 / 3.10.8 | pip | Progress, export, plotting |

Two environment variables act as configuration inputs to preprocessing: `HF_ESM2_MODEL` overrides the default local ESM-2 snapshot path, `MKDSSP` overrides the DSSP binary path (details in the preprocessing section below).

Sources: [environment.yml](environment.yml#L1-L6), [environment.yml](environment.yml#L107-L131), [README.md](README.md#L19-L25), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L14-L16)

## Training Script: `scripts/run_train.sh`

The training entry script sets `CUDA_VISIBLE_DEVICES=0` for single-GPU selection and invokes the module as `python -m mv_dbrpred.train` from the repository root (so the `mv_dbrpred` package imports resolve). All `/YOUR_PATH/` placeholders must be edited before running; the six path arguments — `--data_root`, `--esm2_root`, `--pssm_root`, `--ss_root`, `--sasa_root`, `--out_dir` — describe where the four feature views live and where checkpoints are written. The script then overrides a small set of defaults: 50 epochs (default is 100), batch size 4 (default 8), learning rate 2e-4 (default 1e-4), hidden dim 256, `--topk 0` (dense routing over all experts), patience 15, and seed 42.

| Flag in script | Value | `train.py` default | Meaning |
| --- | --- | --- | --- |
| `--epochs` | 50 | 100 | Also drives the cosine LR schedule `T_max` |
| `--batch_size` | 4 | 8 | Sequences are padded to `max_len=5500`, so batches are memory-heavy |
| `--lr` | 2e-4 | 1e-4 | AdamW initial LR, cosine-annealed to 1e-6 |
| `--hidden_dim` | 256 | 256 | Must not be changed without retraining (checkpoint contract) |
| `--topk` | 0 | 0 | 0 = route through all experts; >0 enables sparse top-k routing |
| `--patience` | 15 | 15 | Early stopping on the AUROC-based val score |
| `--seed` | 42 | 42 | Seeds `random`, `numpy`, `torch`, and CUDA |

Sources: [run_train.sh](scripts/run_train.sh#L1-L18), [train.py](mv_dbrpred/train.py#L73-L104), [train.py](mv_dbrpred/train.py#L164-L165)

## Full Training Parameter Reference (`train.py`)

Beyond what the shell script sets, `train.py` exposes the complete configuration surface, organized into five groups. The **feature-dimension group** (`--pssm_dim 20 --phys_dim 7 --ss_dim 3 --sasa_dim 1 --disorder_dim 1`) encodes hard invariants of the preprocessing pipeline — changing these requires regenerating features. The **loss group** includes global positive weights for the residue and protein BCEWithLogits heads (`--res_pos_weight`, `--prot_pos_weight`), distillation temperature, and the two MoE routing regularizers (`--route_loss_weight 0.1`, `--route_entropy_target 0.6`). Note that `--bilstm_refine` defaults to `True` and `--max_len` to 5500.

| Group | Flags (defaults) |
| --- | --- |
| Paths | `--data_root` (required), `--esm2_root`, `--pssm_root`, `--ss_root`, `--sasa_root` (all `None` → fall back to `data_root`), `--out_dir outputs` |
| Optimization | `--epochs 100`, `--batch_size 8`, `--lr 1e-4`, `--weight_decay 1e-4`, `--num_workers 4`, `--grad_clip 1.0`, `--seed 42` |
| Model | `--hidden_dim 256`, `--num_experts 3`, `--topk 0`, `--dropout 0.1`, `--bilstm_refine True` |
| Loss / training strategy | `--res_pos_weight 1.0`, `--prot_pos_weight 1.0`, `--struct_pos_boost 0.0`, `--distill_temperature 4.0`, `--route_loss_weight 0.1`, `--route_entropy_target 0.6`, `--patience 15` |
| Feature dims (invariants) | `--pssm_dim 20`, `--phys_dim 7`, `--ss_dim 3`, `--sasa_dim 1`, `--disorder_dim 1`, `--max_len 5500` |

Model selection and persistence are automatic: each epoch the validation score is computed as the mean of protein AUROC and residue AUROC, and whenever it improves, a checkpoint is saved to `out_dir/best.pt` containing `epoch`, both state dicts, `val_score`, `val_result`, and — critically — `args: vars(args)`. A rolling `last.pt` (without args) is refreshed every epoch, and a final `train_summary.json` records `best_val_score` plus the full args namespace. This embedded-args design is what makes the evaluation script mostly self-configuring.

Sources: [train.py](mv_dbrpred/train.py#L59-L106), [train.py](mv_dbrpred/train.py#L211-L215), [train.py](mv_dbrpred/train.py#L228-L248), [train.py](mv_dbrpred/train.py#L250-L257)

## Evaluation Script: `scripts/run_evalute_hybrid.sh`

The evaluation entry point loads a trained checkpoint and produces stratified metrics. Its header comment documents the single most dangerous configuration trap in the repo: **`--pssm_root` must match the training-time PSSM location** (verifiable via `train_summary.json` or checkpoint args), because if omitted, `evaluate_hybrid` silently falls back to `pssm_root=data_root`, PSSM files are not found, zero matrices are loaded, and metrics degrade to garbage without any error. The script passes the checkpoint path, data root, PSSM root, `--split test`, an output directory, `--batch_size 4`, and `--num_experts 14`.

| Flag | Script value | `evaluate_hybrid.py` default | Notes |
| --- | --- | --- | --- |
| `--checkpoint` | `.../model.pt` | required | Typically the `best.pt` produced by training |
| `--split` | `test` | `test` | Any dataset split name |
| `--thr_prot` / `--thr_res` | (not set) | 0.5 / 0.5 | Decision thresholds; use `--auto_thr_on_val` to tune both by MCC on the validation split |
| `--num_experts` | **14** | 4 | **Not** read from the checkpoint — must equal the training-time expert count |
| `--auto_thr_on_val` | (not set) | `store_true` | Adds a validation pass and prints auto thresholds |

During startup the script reconstructs the model in a hybrid manner: `hidden_dim` and the ESM-2 root are recovered from `ckpt["args"]` (with 256 as fallback), while `esm_dim` is auto-detected by loading any `.npy` in the ESM-2 root; `num_experts`, the fixed feature dims, and `distill_temperature` come from the CLI. Outputs land in `--out_dir` as `metrics_{split}.json` (overall + structure/disorder-stratified rows) and a `predictions/` tree organized as `predictions/{structure,disorder}/{split}/{pid}_residue_prob.npy` with CSV summaries, plus `predictions_{split}_export.json`.

> [!TIP]
> Three different "num_experts" values coexist in the repo: `train.py` defaults to 3, `evaluate_hybrid.py` defaults to 4, and the reference script passes 14. Since evaluation never reads this value from the checkpoint, always check `train_summary.json` and pass the training-time count explicitly — a mismatch will either crash on state-dict load or silently mis-load with `strict=False`.

Sources: [run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L9-L20), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L213-L233), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L238-L276), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L278-L296), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L313-L327)

## Single-Sequence Inference: `test.py`

For quick predictions on individual proteins, `mv_dbrpred.test` operates in sequence-only mode (ESM-2 + PSSM + physicochemical features; no structure or disorder annotations required). Its configuration is minimal: a required `--checkpoint`, one of `--sequence` (raw string) or `--fasta` (file), optional `--esm2_npy` and `--pssm_file` inputs (zeros are substituted when absent), an optional `--output` `.npz` destination, and `--threshold 0.5` for binarizing residue probabilities. Architecture recovery mirrors evaluation: `esm2_dim`, `hidden_dim`, and `topk` come from checkpoint args with defaults 1280/256/0, and the BiLSTM refinement flag is inferred by scanning state-dict keys for `"bilstm"`.

| Flag | Default | Behavior when omitted |
| --- | --- | --- |
| `--sequence` / `--fasta` | `None` | Supply exactly one input source |
| `--esm2_npy` | `None` | Zero embedding `(L, 1280)`; also re-derives `esm2_dim` from the file shape |
| `--pssm_file` | `None` | Zero PSSM `(L, 20)` |
| `--output` | `None` | Results returned to stdout instead of written as `.npz` |
| `--threshold` | 0.5 | Residue positive-probability cutoff |

Sources: [test.py](mv_dbrpred/test.py#L1-L6), [test.py](mv_dbrpred/test.py#L80-L90), [test.py](mv_dbrpred/test.py#L93-L108), [utils.py](mv_dbrpred/utils.py#L91-L94)

## Preprocessing Script Reference

The three tools in `preprocess_folder/` produce exactly the feature caches that the training path arguments point to. Their CLIs are independent of the model code, but their output layouts are contractually bound to what `HybridDBRpred2024` expects.

**`precompute_esm2_embeddings.py`** runs in one of two mutually exclusive modes — `--data_root` (batch over all six track/split files) or `--fasta` (single file) — enforced with a hard `SystemExit` if you pass both or neither. The default backend is `transformers` loading a local Hugging Face snapshot via `--hf_model` (overridable by the `HF_ESM2_MODEL` environment variable); the alternative `fair_esm` backend adds `--model_name`, `--checkpoint` (local `.pt`), and `--layer` (default 33). `--skip_existing` enables resumable extraction. Batch output follows `out_dir/{track}/{split}/{pid}.npy`, and the script ends by printing the exact value to supply as `--esm2_root`.

**`gen_pssm.py`** generates per-residue evolutionary scores in either `--mode psiblast` (default; requires `--psiblast` executable and `--db` indexed database, with `--num_iter 3` and `--evalue 1e-3` defaults) or `--mode blosum` (BLOSUM62 fallback read from `mv_dbrpred/blosum62.txt`). If the executable or database cannot be located, the script prints a warning and silently degrades to BLOSUM mode for all proteins. Parallelism is configured via `--num_workers 8` (processes) and `--num_threads 4` (per PSI-BLAST run). Output preserves the dataset hierarchy: `out_root/{track}/{file_stem}/{fasta,xml,pssm}/<pid>.*` plus an `id_list.txt` per split.

**`precompute_ss_sasa_from_pdb.py`** wraps `mkdssp` to produce the privileged structure views. `--pdb_dir`, `--out_ss_dir`, and `--out_sasa_dir` are required; `--chain` defaults to `A` (correct for AlphaFold single-chain structures). The binary resolves in priority order: `--mkdssp` flag → `MKDSSP` environment variable → a hardcoded author path → `mkdssp` on `PATH`. When `--data_root` is given, protein IDs are collected from the structure-annotated split files (filterable with `--splits`); otherwise every structure file in `--pdb_dir` is processed. Outputs are `{pid}.npy` int64 secondary-structure classes (H/G/I→0, E/B→1, else 2) and `{pid}.npy` float32 SASA of shape `(L, 1)`.

| Script | Required flags | Mode selectors | Environment variables |
| --- | --- | --- | --- |
| `precompute_esm2_embeddings.py` | `--out_dir` + (`--data_root` xor `--fasta`) | `--backend transformers\|fair_esm`, `--skip_existing`, `--three_line` | `HF_ESM2_MODEL` |
| `gen_pssm.py` | `--dataset_root`, `--out_root` | `--mode psiblast\|blosum`, `--num_iter`, `--evalue`, `--num_workers`, `--num_threads` | `PSIBLAST`, `PSIBLAST_DB` |
| `precompute_ss_sasa_from_pdb.py` | `--pdb_dir`, `--out_ss_dir`, `--out_sasa_dir` | `--data_root` + `--splits`, `--chain`, `--mkdssp` | `MKDSSP` |

Sources: [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L182-L218), [precompute_esm2_embeddings.py](preprocess_folder/precompute_esm2_embeddings.py#L259-L277), [gen_pssm.py](preprocess_folder/gen_pssm.py#L126-L158), [gen_pssm.py](preprocess_folder/gen_pssm.py#L160-L199), [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L90-L134)

## Implicit Path Resolution Rules

Several configuration behaviors are invisible in the scripts but govern whether features are actually found. When `--esm2_root` is omitted, `resolve_esm2_root` probes three candidates under the fallback base in order — `<base>/esm2_embeddings`, `<base>/esm2`, then `<base>` itself — and the ESM-2 dimension is then auto-detected by loading the first loadable `.npy` found via recursive glob (falling back to 1280, the esm2_t33_650M output width). The PSSM, SS, and SASA roots have no such probing: they fall back directly to `data_root` and must point at real directories. Separately, `infer_use_bilstm_refine` lets evaluation adapt to older checkpoints by checking whether any state-dict key contains `"bilstm"`, so the `--bilstm_refine` training flag never needs to be re-specified at inference time.

> [!TIP]
> After preprocessing, run the tools' own confirmation output against your training script: `precompute_esm2_embeddings.py` prints "Point --esm2_root to: <path>", and `gen_pssm.py` ends with "[DONE] PSSM generation finished." — copy those printed paths verbatim into `run_train.sh`, and later into `run_evalute_hybrid.sh`'s `--pssm_root`, to avoid the zero-PSSM metrics trap.

Sources: [utils.py](mv_dbrpred/utils.py#L72-L89), [train.py](mv_dbrpred/train.py#L115-L116), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L242-L243)

## Configuration Consistency Checklist

The following table consolidates the cross-script contracts that must hold for a correct train→evaluate cycle. Anything derived from the checkpoint is automatic; everything else is your responsibility when editing the shell scripts.

| Configuration item | Set at training | Recovered at evaluation | Action required |
| --- | --- | --- | --- |
| `hidden_dim` | CLI (256 in reference script) | ✅ from `ckpt["args"]` | None |
| `esm2_root` | CLI | ✅ from `ckpt["args"]`, else `data_root` | Optionally re-specify |
| `esm2_dim` | Auto-detected from `.npy` | ✅ re-detected the same way | None |
| BiLSTM refinement | `--bilstm_refine True` | ✅ inferred from state-dict keys | None |
| `num_experts` | CLI (**3 default, set explicitly**) | ❌ **not in checkpoint readback** | Must pass training-time value (reference: 14) |
| `pssm_root` | CLI | ❌ falls back to `data_root` silently | Must match training path exactly |
| Fixed feature dims (20/7/3/1/1) | CLI defaults | CLI defaults (identical) | Only change if features are regenerated |
| Decision thresholds | N/A | `--thr_prot/--thr_res` or `--auto_thr_on_val` | Tune on validation for best MCC |

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L238-L243), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L262-L273), [utils.py](mv_dbrpred/utils.py#L91-L94), [run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L9-L11)

## Suggested Next Steps

With the configuration surface mapped, you can proceed to the pages that explain what each knob controls: [Training Loop And Optimization](17-training-loop-and-optimization) covers how `--lr`, `--grad_clip`, and the AUROC-based selection score interact; [Gated Multi-View Fusion](10-gated-multi-view-fusion) and [Mixture-of-Experts Routing](11-mixture-of-experts-routing) explain `--hidden_dim`, `--num_experts`, and the routing entropy target; [Imbalanced Loss Design](15-imbalanced-loss-design) details the positive-weight flags; and [Stratified Cross-Track Evaluation](19-stratified-cross-track-evaluation) interprets the `metrics_{split}.json` output produced by `run_evalute_hybrid.sh`. For feature-generation specifics behind the preprocessing flags, see [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction), [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features), and [Structure Features From DSSP](9-structure-features-from-dssp).