# Protein language models and disordered-protein ensembles

Code, split definitions, per-sequence predictions and every result file behind the paper
*Not a Fitness Bottleneck: Why Protein Language Models Fall Short on Disordered-Protein
Ensembles* (anonymous submission).

The paper compares frozen evolutionary protein language models (IDP-ESM2-8M, IDP-ESM2-150M,
ProtT5-XL), encoders pretrained on simulated ensembles (SeqDance-35M, GeoGraph) and
supervised models trained from sequence (KESTREL, ESM2-8M from scratch) under one matched
protocol. The protocol uses the same sequences (BENDER, ≤256 residues), the same cluster
split, three seeds (42, 67, 93) and a held-out viral test set of 1,015 sequences. Evolutionary
sufficiency (ES) is the viral-set R² of a configuration divided by that of KESTREL.

Every number, table and figure in the paper can be regenerated from `results/` without a
GPU (see [Reproducing the tables and figures](#reproducing-the-tables-and-figures)).
Retraining the models needs the BENDER table and the pretrained checkpoints listed below.

## Repository layout

```
code/          training, probing and baseline scripts (+ SLURM submission scripts)
data/          place BENDER_BIO.csv here (not redistributed, see data/README.md)
splits/        splits.csv: train / val / test / ood assignment of all 9,931 sequences per seed
results/       all result files: R² per arm and seed, per-sequence predictions, paired
               bootstrap intervals, learning-rate selection, probe analyses, network targets
figures/       scripts that draw every figure and build the appendix tables, the figure
               PDFs, and source data for the appendix figures
```

`results/README.md` describes every result file, and `data/README.md` lists the columns the
code reads from the BENDER table.

## Configurations (arms)

| Arm | Encoder | Training | Probe |
|---|---|---|---|
| A | ESM2-8M architecture, random init | end-to-end | shallow head |
| B | IDP-ESM2-8M | end-to-end fine-tuning | shallow head |
| C / E | IDP-ESM2-8M | frozen | deep / shallow |
| D / F | ESM2-8M, random weights | frozen | deep / shallow |
| G / H | SeqDance-35M | frozen | deep / shallow |
| I / J | ProtT5-XL encoder | frozen | deep / shallow |
| K | KESTREL (one-hot transformer + kingdom embedding) | supervised, all 10 targets | — |
| L / M | GeoGraph | frozen | deep / shallow |
| N / O | IDP-ESM2-150M | frozen | deep / shallow |

The shallow probe mean-pools the per-residue embeddings and applies a small MLP head
(`GeoHead`, `idp_esm2_virus.py`). The deep probe uses position-aware attention pooling
followed by a 4 × 512 residual MLP (`DeepGeoHead`, `run_deep_geohead.py`).

## Setup

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

The runs used two platforms, which `results/README.md` lists per arm.

| Platform | Hardware | Software |
|---|---|---|
| SLURM cluster (`code/submit_finetune_arms.sh`) | one NVIDIA GeForce GTX 1080 Ti (11 GB) per run | PyTorch 2.5.1 (CUDA 12.1), transformers 4.57.6 |
| Apple silicon | MPS backend | Python 3.11, PyTorch 2.14, transformers 5.17 |

With PyTorch < 2.6, transformers refuses to load ProtT5's `.bin` checkpoint, so on the
cluster `code/convert_prott5_safetensors.py` (or `code/submit_convert_prott5.sh`) converts its
encoder to safetensors once. The fp32 ProtT5-XL encoder fits in 11 GB of GPU memory.

### Pretrained checkpoints

| Arms | Checkpoint | How it is obtained |
|---|---|---|
| B, C, E (A, D, F use its configuration with random weights) | `InstaDeepAI/IDP-ESM2-8M` | downloaded automatically from the Hugging Face Hub |
| N, O | `InstaDeepAI/IDP-ESM2-150M` | downloaded automatically |
| all ESM2-based arms | tokenizer of `facebook/esm2_t6_8M_UR50D` (and the configuration of `facebook/esm2_t12_35M_UR50D` for SeqDance) | downloaded automatically |
| G, H | SeqDance-35M, `model.safetensors` from `huggingface.co/ChaoHou/SeqDance` | save as `code/seqdance.safetensors` or pass `--seqdance PATH` (sha256 `0888dd646136bf4d6e21066a0b32b10afb097e2cf7c0876bb3915f19a1f57a9e`) |
| I, J | `Rostlab/prot_t5_xl_uniref50` (encoder, fp32) | downloaded automatically; a local safetensors copy at `code/prott5_xl_encoder/` is used if present |
| L, M | GeoGraph, `model.ckpt` from `huggingface.co/InstaDeepAI/GeoGraph` plus the source of `github.com/instadeepai/GeoGraph` | place both in `third_party/GeoGraph/` (`model.ckpt`, `geograph_repo/`) or set `GEOGRAPH_DIR`; also needs `loguru` and `omegaconf` |

## Running the experiments

All commands are run from `code/`.

```bash
# every arm and seed in one process (local)
python finetune_arms.py --bender ../data/BENDER_BIO.csv --out ft_results/ \
    --arms A_scratch B_evo_ft C_frozen_deep E_frozen_shallow --seeds 42 67 93

# the same on a SLURM cluster, one GPU job per run (learning-rate candidates on seed 42,
# then the remaining seeds at the selected rate, then an aggregation job)
bash submit_finetune_arms.sh --arms "A_scratch B_evo_ft K_kestrel C_frozen_deep"

# contact-network targets instead of the geometric ones (Appendix H)
bash submit_finetune_arms.sh --target-set network --fixed-lr 5e-4 \
    --arms "K_kestrel N_idp150_deep O_idp150_shallow G_seqdance_deep H_seqdance_shallow"

# aggregate: selected learning rates, mean ± s.e. over seeds, paired bootstrap intervals
python finetune_arms.py --out ft_results/ --summarize

# log-likelihood baseline and charge-descriptor decoding (Appendices D and E)
python local_probes.py --bender ../data/BENDER_BIO.csv --out local_probe_results/

# hand-crafted descriptor baseline (Table 1, Appendix D)
python descriptor_baseline.py --bender ../data/BENDER_BIO.csv --out local_probe_results/

# KSG and MINE estimates of I(T; Y | log p) on the viral set (Appendix L)
python mi_estimates.py --bender ../data/BENDER_BIO.csv \
    --logp ../results/probe_analyses/logp_per_sequence.csv --out mi_results/

# split definitions (writes ../splits/splits.csv)
python export_splits.py --bender ../data/BENDER_BIO.csv
```

Arm names are `A_scratch`, `B_evo_ft`, `C_frozen_deep`, `D_frozen_random`,
`E_frozen_shallow`, `F_random_shallow`, `G_seqdance_deep`, `H_seqdance_shallow`,
`I_prott5_deep`, `J_prott5_shallow`, `K_kestrel`, `L_geograph_deep`, `M_geograph_shallow`,
`N_idp150_deep` and `O_idp150_shallow`. The seed sets both the data split and the model
initialisation. A, B and K select their learning rate on validation loss with seed 42 and keep
it for the other seeds, whereas the frozen arms use fixed probe settings. On macOS, set
`KESTREL_WORKERS=0` to avoid slow DataLoader worker start-up.

`finetune_arms.py` writes flat output (`results_*`, `preds_*`, `bootstrap_*`, `lr_sweep_*`);
`results/` holds the same files sorted into subfolders.

## Reproducing the tables and figures

These scripts read only from `results/` and need no GPU.

```bash
cd figures
python generate_figures.py      # Figures 1–3 and the appendix figures -> pdf/, source_data/
python make_paired_table.py     # Table J.1 (all paired comparisons) -> source_data/table_paired.tex
python make_network_table.py    # Table H.1 (contact-network targets) -> source_data/table_network.tex
```

`figA3_errors` also needs the FCR and NCPR columns of the BENDER table (`BENDER_CSV`,
default `data/BENDER_BIO.csv`) and is skipped without it.

| Paper | Files | Script |
|---|---|---|
| Figure 1 (overview) | none | `generate_figures.py` (`fig0_overview`) |
| Figure 2 (ES by target) | `results/summary/all_results.csv`, `results/paired_bootstrap/` | `generate_figures.py` (`fig1_es`) |
| Table 1 | `results/summary/all_results.csv`, `results/summary/es_ratios_vs_kestrel.csv`, `results/probe_analyses/descriptor_baseline.csv` | |
| Figure 3 (mechanism) | `results/probe_analyses/`, `results/paired_bootstrap/` | `generate_figures.py` (`fig2_mechanism`) |
| Appendix B (splits) | `splits/splits.csv` | `code/export_splits.py` |
| Appendix C (learning rates) | `results/lr_selection/` | |
| Appendix D (log p and descriptor baselines) | `results/probe_analyses/logp_baseline.csv`, `descriptor_baseline.csv` | |
| Appendix E (charge decoding, integrated gradients) | `results/probe_analyses/charge_decoding.csv`, `charge_from_logp.csv`, `integrated_gradients_per_sequence.csv` | |
| Appendix F (per kingdom) | `results/arms/*/preds_*_ood_viruses.csv` | `generate_figures.py` (`figA1`, `figA2`) |
| Appendix G (errors, parity) | `results/arms/*/preds_*_ood_viruses.csv` | `generate_figures.py` (`figA3`, `figA4`) |
| Appendix H (contact networks) | `results/network/` | `make_network_table.py` |
| Appendix I (in-distribution) | `results/summary/all_results.csv` (`split == bender_test`) | |
| Appendix J (paired comparisons) | `results/paired_bootstrap/` | `make_paired_table.py` |
| Appendix L (KSG and MINE) | `results/probe_analyses/mi_summary.csv`, `mi_estimates.csv` | `code/mi_estimates.py` |

## Extended analyses (journal version)

The journal version of the paper adds analyses beyond the conference submission. These are a benchmark against
SAXS data for disordered constructs, a composition-exact shuffle test, a folded-protein control on ATLAS, label-budget
and pooling controls, decoding of charge and charge patterning, a log-likelihood check against deep mutational
scans, and a comparison with BioEmu. The scripts are in `code/` and `figures_journal/`. The updated training scripts
in `code/` keep the commands above working and add the arms, evaluation sets and outputs these analyses need.

| Step | Script | What it does |
|---|---|---|
| Evaluation sets | `code/make_saxs_eval.py` | SAXS benchmark sequences and Rg for `--extra_eval` |
| | `code/make_shuffle_eval.py` | composition-preserving shuffles of BENDER proteins for `--extra_eval` |
| | `code/make_recharged_bender.py` | BENDER-format table with Mpipi-Recharged labels |
| | `code/make_atlas_bender.py` | BENDER-format table for the ATLAS folded proteins |
| Runs | `code/run_local_*.sh` | local queues on Apple silicon (shuffles, ATLAS, label budget, learning curve, pooling, probe analyses) |
| Scores | `code/score_saxs.py`, `code/score_shuffles.py`, `code/score_dms_fitness.py` | error against SAXS, change in the scaling exponent under shuffling, log-likelihood against fitness |
| Probe analyses | `code/kappa_decoding_preds.py`, `code/charge_from_logp.py` | per-sequence decoding of patterning, charge descriptors from log-likelihood |
| Figures and tables | `figures_journal/make_figures.py`, `make_si_figures.py` | main figures 1 to 6 and supporting figures S1 to S5 |
| | `figures_journal/make_si_tables.py`, `make_tableS_reference.py` | supporting tables S1 to S11 |

Scripts in `code/` that read the authors' storage carry path constants such as `/path/to/ES_results`,
`/path/to/BENDER_BIO` and `/path/to/saxs_benchmark` near the top, and these need editing before a run. The scripts in
`figures_journal/` read `results_journal/` by default, and the environment variable `ES_RESULTS` points them to another copy.

`results_journal/` holds the result files of the journal version in the layout the figure scripts expect. It has the R²
of every arm, seed and split (`all_results.csv`, `results_*.csv`), the per-sequence predictions on the held-out viral
sequences, the BENDER test splits, the SAXS benchmark and the shuffle set (`preds_*_ood_viruses.csv`,
`preds_*_bender_test.csv`, `preds_*_saxs_eval_63.csv`, `preds_*_shuffle_eval.csv`), the SAXS benchmark table (`saxs_eval_63.csv`), the shuffle set with its scores
(`shuffle_test/`), the probe analyses, the ProteinGym scores, the ATLAS table, the BioEmu radii of gyration and the source
data of the figures. The BENDER table and the Mpipi-Recharged label table are not included, and the main figures read them from `data/`.
The supporting tables S1 to S11 and supporting figures S1 to S5 regenerate from this repository alone.

## Licence

MIT (see `LICENSE`). SeqDance, GeoGraph, ProtT5 and IDP-ESM2 are distributed under their own
licences by their authors and are not included here.
