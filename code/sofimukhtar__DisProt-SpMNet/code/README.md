# DisProt-SpMNet

**Multi-task prediction of secondary structure, solvent accessibility and backbone torsion angles in intrinsically disordered regions**

DisProt-SpMNet predicts, for every residue of an intrinsically disordered region (IDR):

- **8-state secondary structure** (DSSP: H, G, I, E, B, T, S, C), with 3-state labels taken from the 8-state prediction;
- **relative solvent accessibility** (RSA);
- **backbone dihedral angles** φ and ψ.

The input is a frozen **ProtT5-XL-U50** embedding of the region, computed in the context of the full UniProt sequence. The model is a CNN–BiLSTM backbone (ProteinLM) with two mask-aware **Splenic Processing Mechanism (SpM)** blocks. Each SpM block screens the features channel by channel and position by position, builds a reliability map, sends the less reliable features through an inspection branch, and fuses the result back into the representation through a learnable residual step.

![DisProt-SpMNet framework](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/figures/architecture/DisProt-SpMNet_framework.png)

---

## Contents

- [Repository layout](#repository-layout)
- [Installation](#installation)
- [Dataset (IDR2505)](#dataset-idr2505)
- [Quick start](#quick-start)
- [Rebuilding the dataset from DisProt](#rebuilding-the-dataset-from-disprot)
- [Model](#model)
- [Training and evaluation](#training-and-evaluation)
- [Ablations](#ablations)
- [Prediction for a new region](#prediction-for-a-new-region)
- [Supplementary files](#supplementary-files)
- [Tests](#tests)
- [Citation](#citation)

---

## Repository layout

```
DisProt-SpMNet/
├── configs/default.yaml            all hyperparameters and paths
├── disprot_spmnet/                 Python package
│   ├── constants.py                label sets, amino-acid tables, column layout
│   ├── config.py
│   ├── data/dataset.py             dataset loading, masks, input features, loaders
│   ├── data/splits.py              accession-grouped and homology-cluster splits
│   ├── models/layers.py            channel LayerNorm, masked mean/std
│   ├── models/spm.py               SpM1D block (with ablation switches) and SE1D
│   ├── models/network.py           ProteinLM backbone / DisProt-SpMNet
│   ├── embeddings.py               ProtT5-XL-U50 embeddings in full-protein context
│   ├── losses.py                   masked multi-task loss
│   ├── metrics.py                  Q8, Q3, SOV'99, macro F1, RSA PCC/MAE, angle MAE, ECE
│   ├── stats.py                    block bootstrap, paired tests, Benjamini–Hochberg
│   ├── experiments.py              baselines, controls and ablation definitions
│   ├── pipeline.py
│   └── train.py                    training loop and prediction
├── preprocessing/                  dataset construction (DisProt -> PDB -> DSSP -> arrays)
│   ├── run_pipeline.sh             all steps in order
│   ├── disprot_to_pdb.py
│   ├── build_unique_regions.py
│   ├── match_regions_to_pdb.py
│   ├── match_regions_75_95.py
│   ├── extract_75_95_from_summary.py
│   ├── run_dssp_all.py
│   ├── fix_dssp.py
│   ├── region_ss_final.py
│   ├── build_numpy_dataset.py
│   ├── compute_embeddings.py
│   ├── make_splits.py
│   ├── identity_audit.py
│   └── make_manifests.py
├── scripts/
│   ├── train.py                    train and test models / ablation groups
│   ├── compare.py                  result tables and paired statistics
│   ├── predict.py                  predictions for any protein region
│   └── verify_dataset.py           recounts the dataset and splits offline
├── data/
│   ├── raw/                        DisProt FASTA, UniProt sequences (downloaded)
│   ├── intermediate/               PDB matches, DSSP files (regenerated)
│   ├── processed/                  IDR2505 arrays, index, DSSP alignments, example table (included)
│   ├── embeddings/                 ProtT5 embeddings (generated)
│   └── splits/                     accession split, 25%/30% homology splits, split counts, identity audits
├── supplementary/
│   ├── manifests/                  S1–S5
│   ├── case_study/                 p27Kip1 outputs of GOR, PSIPRED, JPred4, NetSurfP-3.0
│   └── spm_example.json            numbers of the worked SpM example (p53 17–26)
├── figures/
│   ├── architecture/               framework, SpM block, SpM worked example
│   ├── case_study/
│   └── scripts/                    code for every figure
├── notebooks/                      run_all_colab.ipynb (full run), IDR2505_clustering_and_supplementary.ipynb,
│                                   original notebooks (reference)
└── tests/
```

## Installation

```bash
git clone https://github.com/sofimukhtar/DisProt-SpMNet.git
cd DisProt-SpMNet

# conda (includes mkdssp, only needed to rebuild the dataset)
conda env create -f environment.yml
conda activate disprot-spmnet

# or pip only
pip install -r requirements.txt
```

You need a CUDA GPU to compute the ProtT5 embeddings and to train in a reasonable time (the reference runs used a single NVIDIA T4). Everything else also runs on a CPU.

## Dataset (IDR2505)

`data/processed/` contains the final dataset:

| File | Content |
|---|---|
| `idp_dataset_L200.npz` | `features` (2,534 × 200 × 41), `mask`, `struct_mask`, `angle_mask`, `ids` |
| `idp_dataset_L200_index.tsv` | one row per window: region, DisProt and UniProt IDs, boundaries, PDB chain, match tier |
| `region_ss_final.txt` | all 2,505 regions: region sequence, aligned PDB chain residues and DSSP string |
| `examples/IDP_10.txt` | per-residue DSSP columns of one region (P0DMM9 216–261, PDB 2A3R chain A) |

| Statistic | Value |
|---|---|
| DisProt release | 2025_12 (13,396 regions, 3,199 proteins) |
| Unique regions (exact boundaries) | 7,150 |
| Regions mapped to PDB through SIFTS | 6,504 (2,798 proteins) |
| Labelled regions (coverage ≥ 0.75, identity ≥ 75%) | **2,505** from 1,236 proteins, 1,522 PDB entries |
| Match tiers | 2,141 perfect, 81 near (≥ 95%), 283 at 75–95% |
| Windows (≤ 200 residues; 25 regions split) | 2,534 |
| Aligned residues | 70,920 |
| Residues with DSSP/RSA labels (`struct_mask`) | 68,882 |
| Residues with defined φ/ψ (`angle_mask`) | 64,549 |

![Dataset construction](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/figures/architecture/dataset_pipeline.png)

Accession-grouped split (`preprocessing/make_splits.py accession`: accessions shuffled with seed 42 and assigned until 70% / 15% of the windows; stored in `data/splits/accession_split_assignment.tsv`):

| Set | Proteins | Regions | Windows | Residues | With DSSP/RSA | With φ/ψ |
|---|---|---|---|---|---|---|
| Train | 863 | 1,749 | 1,774 | 51,175 | 49,769 | 47,319 |
| Validation | 183 | 378 | 381 | 10,581 | 10,201 | 9,292 |
| Test | 190 | 378 | 379 | 9,164 | 8,912 | 7,938 |

Homology-separated split at 25% identity (primary; 30% in `data/splits/split_counts_30pct.tsv`):

| Set | Clusters | Proteins | Regions | Windows | Residues | DSSP/RSA | φ/ψ |
|---|---|---|---|---|---|---|---|
| Train | 718 | 889 | 1,748 | 1,774 | 50,162 | 48,864 | 46,296 |
| Val | 150 | 186 | 380 | 381 | 10,000 | 9,743 | 8,534 |
| Test | 129 | 161 | 377 | 379 | 10,758 | 10,275 | 9,719 |

Maximum cross-split protein identity (≥ 80% coverage): 24.84% train–val, 24.88% train–test, 24.44% val–test (`identity_audit_protein_25pct.tsv`).

Column layout of `features` (per residue):

| Columns | Content |
|---|---|
| 0–20 | one-hot amino acid (20 standard + X) |
| 21–27 | 7 Meiler properties, z-scored over the 20 amino acids |
| 28 | unused (always 0; PSSMs are not used) |
| 29–37 | DSSP one-hot H G I E B T S C, and `-` for residues without coordinates |
| 38 | RSA = min(1, ASA / ASA<sub>max</sub>), with the theoretical ASA<sub>max</sub> of Tien et al. (2013) |
| 39–40 | φ/180, ψ/180 |

Columns 29–40 are **targets**. The model inputs are the ProtT5 embeddings, or, in the feature ablations, columns 0–27.

## Quick start

The simplest way to run everything is `notebooks/run_all_colab.ipynb` on a free Colab T4: open it, choose a GPU runtime and run all cells. Results are saved to Google Drive, and a rerun continues where the last one stopped.

Step by step:

```bash
# 1. ProtT5 embeddings for the 2,534 windows (GPU, ~10–30 min; UniProt sequences are downloaded)
python preprocessing/compute_embeddings.py

# 2. accession-grouped split (seed 42, all windows of a protein in the same set)
python preprocessing/make_splits.py accession
python scripts/verify_dataset.py

# 3. train DisProt-SpMNet with seeds 0, 1, 2 and score the test set
python scripts/train.py --model DisProt-SpMNet

# 4. train the baselines and controls, then build the tables and paired statistics
python scripts/train.py --group main
python scripts/compare.py --reference ProteinLM
```

Homology-separated split (25% identity; 30% as sensitivity). The split files are included in `data/splits/` (`cluster_split.json` = 25%, `cluster_split_30pct.json` = 30%). To regenerate them:

- **Alignment:** all-against-all Needleman–Wunsch alignment of the full UniProt sequences.
- **Linking:** identity ≥ 25% (or 30%) over ≥ 80% of the shorter sequence.
- **Clusters:** connected components of the linked pairs.
- **Split:** clusters divided 70:15:15 with seed 42.

This is homology partitioning in the sense of GraphPart (Teufel et al., *NAR Genomics and Bioinformatics* 5:lqad088, 2023). CD-HIT is not used: it rejects identity thresholds below 40%, and its greedy low-identity variant PSI-CD-HIT left identical proteins (e.g. P62799/P62805) in training and test.

```bash
python preprocessing/make_splits.py fasta                 # data/splits/idr_seqs.fasta
python preprocessing/all_pairs_alignment.py 3600          # rerun until all 38 chunks exist (~1 h on 2 cores)
python preprocessing/homology_split.py                    # clusters, split counts, cross-split audit

python scripts/train.py --group main --protocol cluster
python scripts/compare.py --protocol cluster --reference ProteinLM
```

## Rebuilding the dataset from DisProt

Put `DisProt_2025_12_IDPO-GO.fasta` in `data/raw/` and run:

```bash
bash preprocessing/run_pipeline.sh data/raw/DisProt_2025_12_IDPO-GO.fasta
```

| Step | Script | What it does |
|---|---|---|
| 1 | `disprot_to_pdb.py` | Gets the UniProt accession of every DisProt entry (DisProt API) and the PDB chains of every accession (SIFTS `pdb_chain_uniprot.tsv.gz`). |
| 2 | `build_unique_regions.py` | Merges FASTA entries with identical protein and boundaries (13,396 → 7,150 regions) and attaches the PDB entries of the protein. |
| 3 | `match_regions_to_pdb.py` | Parses each candidate mmCIF with GEMMI and picks, for each region, the chain with the highest coverage of residues that have coordinates. Ties are broken by resolution, then by sequence identity. A wwPDB SEQRES pre-screen skips entries that cannot reach the threshold. |
| 4 | `match_regions_75_95.py` | Second pass for regions whose best match covers 75–95%. |
| 5 | `run_dssp_all.py`, `fix_dssp.py` | Runs `mkdssp` on all matched entries. Entries that fail (multi-character chain IDs, very large assemblies, NMR files) are retried on a reduced copy. |
| 6 | `region_ss_final.py` | Pairs every region residue with its DSSP record: SS8, accessibility, φ, ψ. Residues without coordinates get `-`. |
| 7 | `build_numpy_dataset.py` | Writes the 41-column arrays, masks and index; cuts regions longer than 200 residues into consecutive windows. |
| 8 | `compute_embeddings.py` | Runs ProtT5-XL-U50 (`Rostlab/prot_t5_xl_half_uniref50-enc`, fp16, frozen) on the full UniProt sequence, or on a 1,500-residue window centred on the region for longer proteins, and slices out the region residues. |
| 9 | `make_splits.py` | Builds the accession-grouped split (seed 42; saved to `accession_split_assignment.tsv` and reused afterwards) and the 30% cluster split (clusters divided 70:15:15). |
| 10 | `identity_audit.py` | Aligns all cross-set pairs with Needleman–Wunsch (BLOSUM62, gap open −10, gap extend −0.5), keeps pairs that cover ≥ 80% of the shorter sequence, and reports the highest identity per set pair, at protein and at region level. |
| 11 | `make_manifests.py` | Writes supplementary manifests S1–S5. |

`match_regions_to_pdb.py --first-perfect` keeps the faster, earlier behaviour: entries are scanned in the order of the `pdb_ids` column and the first perfect match is taken, without the resolution tie-break.

## Model

![SpM block](https://github.com/sofimukhtar/DisProt-SpMNet/raw/HEAD/figures/architecture/SpM_block.png)

**Backbone (ProteinLM)**

```
ProtT5 (L × 1024)
 → Linear 1024→256, ReLU, Dropout 0.3                       H1
 → Conv1d 256→256 (k = 9) + residual, LayerNorm, ReLU       H2
 → [SpM block A, C = 256]
 → 2-layer BiLSTM, 256 units per direction (packed sequences)
 → concat [BiLSTM output ; H2]  (L × 768)
 → [SpM block B, C = 768] → Dropout 0.3
 → four MLP heads 768→512→256→d  (ReLU, Dropout 0.3)
       SS8: softmax (8) · RSA: sigmoid (1) · φ, ψ: tanh (sin, cos) → atan2
```

**SpM block** (`disprot_spmnet/models/spm.py`), for features X ∈ R<sup>C×L</sup> and a residue mask m:

| Stage | Operation |
|---|---|
| Channel screening | masked mean μ and standard deviation s (ε = 1e-5) → Linear(2C→h), GELU, Linear(h→C), sigmoid → r<sub>ch</sub>; h = max(C/8, 16) |
| Local screening | depthwise Conv1d (k = 3, no bias) → channel LayerNorm → GELU → 1×1 conv C→1 → sigmoid → r<sub>loc</sub> |
| Reliability map | R = σ(LN(W[X ; r<sub>loc</sub>])) ⊙ r<sub>ch</sub> |
| Uncertainty | u = 1 − mean<sub>C</sub>(R) |
| Inspection | Z = depthwise conv → LN → GELU → pointwise conv → LN → GELU, applied to X ⊙ u |
| Fusion | F = GELU(LN(1×1 conv [X ⊙ R ; Z])) |
| Output | Y = (X + α(F − X)) ⊙ m, with a learnable α initialised at 0.1 |

The block uses LayerNorm over channels instead of BatchNorm, and all statistics are masked, so padded positions never affect real residues (`tests/test_models.py::test_padding_does_not_change_predictions`).

Trainable parameters (checked by the tests):

| Module | Parameters |
|---|---|
| SpM block, C = 256 | 291,618 |
| SpM block, C = 768 | 2,595,170 |
| ProteinLM backbone | 5,586,189 |
| DisProt-SpMNet | 8,472,977 |
| ProteinLM-wide (hidden 336) | 8,483,149 |

In general, an SpM block has P(C) = 4C² + 3Ch + 19C + h + 2 parameters.

## Training and evaluation

All settings are in `configs/default.yaml`:

| Setting | Value |
|---|---|
| Input | ProtT5-XL-U50 embedding (1,024-d), frozen |
| Maximum sample length | 200 residues |
| FC / CNN channels | 256 / 256 (kernel 9) |
| BiLSTM | 2 layers, 256 units per direction |
| Task MLPs | 768 → 512 → 256 → output |
| SpM reduction / kernel / initial α | 8 / 3 / 0.1 |
| Dropout | 0.3 |
| Loss weights (SS8 CE, RSA MSE, φ MSE, ψ MSE) | 1, 20, 10, 5 |
| Optimizer | Adam, learning rate 1e-3, no weight decay |
| Learning-rate schedule | halved after 5 epochs without a better validation Q8 |
| Batch size | 64 |
| Max epochs / early stopping | 80 / 15 (validation Q8) |
| Gradient clipping | 1.0 (global norm) |
| Mixed precision | yes (CUDA) |
| Seeds | 0, 1, 2 |

Each loss term uses only residues with a valid label: SS8 and RSA use `struct_mask`, and φ/ψ use `angle_mask`. Angles are learned as (sin, cos) pairs. The checkpoint with the best validation Q8 is the one evaluated on the test set.

**Metrics** (`disprot_spmnet/metrics.py`): Q8, Q3, SOV8/SOV3 (SOV'99), macro F1 over the 8 states, RSA Pearson correlation and MAE, circular MAE of φ and ψ, and expected calibration error with 15 bins.

**Statistics** (`disprot_spmnet/stats.py`, run by `scripts/compare.py`):

- **Block bootstrap.** 1,000 resamples of whole test units, i.e. proteins for the accession split and homology clusters for the cluster split. Every region, window and residue of a unit stays together. The output is a 95% CI for the paired differences ΔQ8, ΔQ3, ΔRSA PCC, Δφ MAE and Δψ MAE.
- **Paired tests.** Wilcoxon signed-rank and paired t-test across units, using per-unit metrics averaged over the three seeds.
- **Multiple testing.** Benjamini–Hochberg FDR correction over all metrics and comparisons.
- **Weighting.** `summary.tsv` holds residue-weighted metrics; `summary_protein.tsv` holds protein-weighted (macro) metrics.

Outputs go to `results/<protocol>/<model>/`: checkpoints, training histories, per-residue test predictions and `metrics.json`. Summary tables go to `results/<protocol>/`.

## Ablations

Defined in `disprot_spmnet/experiments.py` and run by group:

```bash
python scripts/train.py --group main            # CNN-BiLSTM (one-hot+phys), ProteinLM*, ProteinLM,
                                                # ProteinLM-wide, ProteinLM+SE, SpM without gating, DisProt-SpMNet
python scripts/train.py --group spm             # w/o channel / local / inspection / std / uncertainty weighting,
                                                # fixed α = 1, fixed α = 0.1, block A only, block B only
python scripts/train.py --group architecture    # FC only, FC + CNN, FC + BiLSTM
python scripts/train.py --group features        # one-hot, phys, one-hot+phys, ProtT5 + one-hot/phys
python scripts/train.py --group tasks           # SS8 only, SS8+RSA, SS8+φ/ψ, equal loss weights
```

A single model: `python scripts/train.py --model "SpM w/o inspection"`. Use `--max-epochs 2 --max-samples 100 --seeds 0` for a quick check that everything runs.

## Prediction for a new region

```bash
python scripts/predict.py --uniprot P46527 --start 38 --end 90 \
       --checkpoints "results/accession/DisProt_SpMNet/seed_*.pt" --out p27_38_90.tsv
```

The output is a TSV with SS8, SS3, RSA, φ, ψ and the eight class probabilities for each residue, averaged over the given checkpoints. To compare the prediction with the existing methods in the p27 case study:

```bash
python figures/scripts/case_study_figure.py --prediction p27_38_90.tsv
```

## Supplementary files

| File | Content |
|---|---|
| `S1_uniprot_accession_manifest.tsv` | 1,236 accessions, region/window counts, protein length, accession split, 25% and 30% cluster and split |
| `S2_region_window_manifest.tsv` | 2,534 windows of the 2,505 regions: DisProt IDs, boundaries, mask counts, split |
| `S3_homology_clusters_25pct.tsv`, `_30pct.tsv` | homology clusters (connected components at 25% / 30% identity, ≥ 80% coverage), representatives and members |
| `S4_pdb_chain_mapping.tsv` | region → PDB entry, chain and match tier |
| `S5_region_coverage_masks.tsv` | per-region coordinate coverage, `struct_mask` and `angle_mask` counts |

All five manifests are included. `supplementary/case_study/` holds the raw outputs of GOR I, PSIPRED 4.1 (single sequence), JPred4 and NetSurfP-3.0 for p27Kip1 residues 38–90 (PDB 1JSU chain C).

## Tests

```bash
pytest -q
```

The tests check:

- parameter counts;
- that padding cannot change a prediction;
- the output ranges of every head;
- that every experiment definition builds;
- the SOV, ECE, circular-error and BH implementations;
- that the split functions keep groups together;
- that the included dataset has the counts listed above.

## Citation

```bibtex
@article{sofi_disprot_spmnet,
  author  = {Sofi, Mukhtar Ahmad},
  title   = {{DisProt-SpMNet}: Multi-Task Prediction of Structural Features in Intrinsically Disordered Regions},
  note    = {Code: https://github.com/sofimukhtar/DisProt-SpMNet}
}
```

Data sources: [DisProt](https://disprot.org), [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/), [RCSB PDB](https://www.rcsb.org), [UniProt](https://www.uniprot.org). ProtT5 is from [ProtTrans](https://github.com/agemagician/ProtTrans).

## License

MIT. See [LICENSE](https://github.com/sofimukhtar/DisProt-SpMNet/blob/HEAD/LICENSE).
