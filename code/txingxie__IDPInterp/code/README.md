<h1 align="center">IDPInterp</h1>

<p align="center">
  <strong>Towards Interpretable Intrinsic Disorder in Protein Language Models</strong>
</p>

<p align="center">
  <strong>NeurIPS 2026 Workshop: Interpretability for Discovery</strong>
</p>

<p align="center">
  Trevor Xing-Xie &middot; Daniel Moyer<br>
  <em>Vanderbilt University</em>
</p>

<p align="center">
  <img alt="arXiv" src="https://img.shields.io/badge/arXiv-Coming%20Soon-b31b1b?logo=arxiv">
  <a href="https://github.com/txingxie/IDPInterp/blob/HEAD/LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/License-MIT-1d4e5f"></a>
  <a href="#citation"><img alt="BibTeX" src="https://img.shields.io/badge/BibTeX-Citation-555555"></a>
</p>

<p align="center">
  <img src="https://github.com/txingxie/IDPInterp/raw/HEAD/assets/idpinterp_hero.png" alt="IDPInterp overview: sparse autoencoders reveal objective-specific intrinsic disorder representations in ESM-2 and SeqDance" width="96%">
</p>

<p align="center">
  <a href="#overview">Overview</a> &middot;
  <a href="#installation">Installation</a> &middot;
  <a href="#feature-atlas">Feature Atlas</a> &middot;
  <a href="#pipeline">Pipeline</a> &middot;
  <a href="#probes-and-controls">Probes &amp; Controls</a> &middot;
  <a href="#citation">Citation</a>
</p>

---

## Overview

Protein language models (PLMs) accurately predict intrinsic disorder despite training without structural supervision, yet what their internal representations encode about disorder (and how training objective shapes it) is not well understood. **IDPInterp** trains sparse autoencoders (SAEs) on PLMs with contrasting training objectives (masked-residue prediction **ESM-2** and biophysical dynamics **SeqDance**) and evaluates features against twelve residue- and region-level disorder axes from MobiDB and DisProt, alongside layer-wise linear probes and perturbation controls.

### TL;DR
- **ESM-2 represents disorder as composition:** Layer 4 decomposes disorder into ~45 monosemantic feature families organized by amino acid composition and charge pattern (acidic poly-D/E tracts, basic/NLS-like segments, proline- and glycine-rich motifs, phase-separation scaffolds).
- **SeqDance encodes conformational compaction:** Dynamics-trained features associate more strongly with molten- and pre-molten-globule annotations, exhibit low activation correlation to any ESM-2 counterpart, and show sensitivity to residue-order shuffling.
- **Objective-specific dissociation across layers:** Raw-embedding linear probes detect molten globules more strongly in the weakest SeqDance layer than the strongest evaluated ESM-2 layer (+0.225 F1 at matched architecture, scale, and depth, *p* = 0.0016), while ESM-2 remains stronger on generic and compositional axes.

---

## Repository layout

```text
idpinterp/   SAE architectures (TopK + AuxK, L1), trainer, region-aware evaluator, embedders, data utils
scripts/     Numbered pipeline stages (01–22) plus figure generation scripts
conf/        Hydra configs (model/, sae/, dataset/, paths/)
tests/       Unit tests for split-aware evaluation and camera-ready paired statistics
outputs/     Curated result snapshot: feature atlases, probe results, shuffle controls, camera-ready evidence
```

---

## Installation

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e .          # or: pip install -r requirements.txt
```

Requires Python ≥ 3.9. SAE training uses a CUDA GPU; analysis, statistics, and figure scripts run on CPU.

---

## Feature atlas

The interpreted atlases live under `outputs/atlas/`, one directory per model (`esm2_8m_topk_32x_k64_layer4/`, `seqdance_topk_32x_k64_layer10/`). Each `atlas_table.csv` has one row per evaluated feature:

| Column | Description |
| :--- | :--- |
| `feature_idx` | SAE feature index |
| `triplet` | Best-matching disorder axis (MobiDB / DisProt annotation) |
| `f1`, `precision`, `region_recall` | Region-aware scores on the held-out test split |
| `best_threshold` | Activation threshold selected on validation |
| `average_precision` | Threshold-free average precision |
| `description` | Automated language-model description of the driving sequence property |
| `pearson_r` | Held-out correlation validating the description on unseen proteins |
| `family` | Decoder-clustering family assignment |

`feature_descriptions.csv` provides a human-readable description table and `atlas_summary.json` holds per-model aggregate statistics.

---

## Pipeline

```bash
python scripts/01_fetch_mobidb.py                                # disorder corpus
python scripts/02_generate_embeddings.py model=esm2_8m           # per-residue embeddings
python scripts/03_train_sae.py      model=esm2_8m sae=topk_32x   # TopK + AuxK SAE training
python scripts/04_evaluate_atlas.py model=esm2_8m sae=topk_32x   # split-aware region F1
python scripts/05_describe_features.py                           # automated descriptions + validation
python scripts/11_compare_models.py                              # cross-model activation correlation & CKA
python scripts/12b_bootstrap_cv.py                               # 5-fold cross-validated paired gap
```

SAE hyperparameters, layers, and datasets are configured via Hydra under `conf/`. Swap to SeqDance with `model=seqdance` (or the scale-matched control with `model=esm2_35m`).

---

## Probes and controls

```bash
# Layer-wise linear probes + shuffled-region nulls
python scripts/16_layerwise_probe.py model=esm2_8m '+probe.layers=[1,2,3,4,5,6]' \
    '+probe.axes=[disprot-molten_globule]' +probe.dump_regions=true +probe.null_control=true

# Paired region bootstraps & camera-ready evidence snapshot
python scripts/18_rebuild_paired.py                              # main paired tests
python scripts/19_paired_by_layer.py                             # paired test at every matched layer
python scripts/22_camera_ready_evidence.py                       # two-sided bootstrap snapshot (outputs/camera_ready/)

# Interpretation & sequence-order controls
python scripts/20_prompt_label_ablation.py --help                # label-free description ablation
python scripts/21_shuffle_control.py --help                      # composition-preserving block shuffles

# Figures & unit tests
python scripts/make_figures.py
python scripts/make_probe_figure.py
pytest -v
```

---

## Data sources

Residue- and region-level disorder annotations come from **DisProt** and **MobiDB**; sequences come from **UniProt / Swiss-Prot**. All SAEs are trained without disorder labels.

SeqDance weights and code come from the public SeqDance repository (`export SEQDANCE_REPO=/path/to/SeqDance`). Automated interpretation uses `GEMINI_API_KEY` or `ANTHROPIC_API_KEY`.

---

## Citation

```bibtex
@inproceedings{xingxie2026idpinterp,
  title     = {IDPInterp: Towards Interpretable Intrinsic Disorder in Protein Language Models},
  author    = {Xing-Xie, Trevor and Moyer, Daniel},
  booktitle = {NeurIPS 2026 Workshop: Interpretability for Discovery},
  year      = {2026}
}
```
