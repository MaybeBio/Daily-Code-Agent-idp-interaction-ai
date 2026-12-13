# ESM-MPPNet

ESM-MPPNet is a protein-level, multi-task learning pipeline built on residue
representations from ESM-2. It jointly predicts secondary structure (SS),
relative solvent accessibility (RSA), intrinsic disorder, and protein-domain
labels, and compares multi-task learning (MTL) with matched single-task (STL)
baselines using fixed protein-level cross-validation.

## Pipeline

```text
annotated FASTA
      │
      ▼
ESM-2 3B per-residue representations
      │
      ├── fixed protein-level 5-fold split
      │        ├── STL training
      │        └── MTL training
      │
      ├── paired OOF evaluation on disjoint protein subsets
      └── final full-development training → independent test prediction
```

Both model families are residue-level MLPs on frozen ESM-2 embeddings. The MTL
model shares one MLP encoder, followed by a ReLU, across task-specific heads.
The STL baseline trains one MLP per task. Disorder labels `-`, `F`, and `0` mean
ordered; `S`, `T`, `D`, and `1` mean disordered.

The MTL objective currently uses `SS=1`, `RSA=1`, `disorder=0.5`, and
`domain=10`. Formal experiments must use the committed split manifest and keep
the hardware, precision, feature files, seeds, and batching policy fixed.

## Installation

```bash
conda env create -f environment.yml
conda activate esm-mppnet
```

For development:

```bash
python -m pip install -e '.[dev]'
pytest
```

## Quick prediction example

After installation, run the bundled example:

```bash
bash examples/run_prediction.sh
```

This predicts all four tasks for one nine-residue sequence, writes CSV and JSON
under `outputs/example`, and validates both files. The first run downloads the
large ESM-2 3B model and therefore requires network access, sufficient disk
space, and substantial memory. See [the example guide](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/examples/README.md) for
details and illustrative output.

## Quick validation

The repository includes a synthetic annotated record that is safe to distribute:

```bash
esm-mppnet validate-data data/examples
```

## Predict from FASTA

Once an inference checkpoint has been downloaded, predict all four residue-level
properties directly from an ordinary multi-record FASTA:

```bash
esm-mppnet predict \
  --fasta proteins.fasta \
  --checkpoint checkpoints/esm-mppnet-v1.0.pt \
  --output predictions/
```

This writes `predictions.csv` (one row per residue) and `predictions.json`
(arrays grouped by protein plus provenance). The columns, class meanings,
thresholds, sequence-length behavior, and accepted residue symbols are defined
in [the output format reference](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/docs/output-format.md). Select tasks and hardware
explicitly when needed:

```bash
esm-mppnet predict \
  --fasta proteins.fasta \
  --checkpoint checkpoints/esm-mppnet-v1.0.pt \
  --tasks ss rsa disorder domain \
  --device cuda --batch-size 4 \
  --output predictions/
```

If `--checkpoint` is omitted, the command uses `ESM_MPPNET_CHECKPOINT_URL` and
caches the downloaded file. The project does not silently truncate sequences
longer than the ESM limit.

## Reproduce the workflow

Validate the included annotated data:

```bash
esm-mppnet validate-data data/annotated
```

Extract per-residue ESM-2 representations:

```bash
esm-mppnet extract-features \
  esm2_t36_3B_UR50D data/splits/train_set.fasta outputs/features/esm2_3b/train \
  --toks_per_batch 500 --include per_tok --truncation_seq_length 10000
```

Use the committed formal five-fold split:

```bash
sha256sum data/splits/dataset_manifest.csv
```

Do not regenerate folds when reproducing the reported experiments. The fixed
manifest records the historical `cv_5` assignment with seed 34.

Run one MTL fold:

```bash
esm-mppnet train-cv \
  --models-type multi --tasks ss rsa disorder domain \
  --selection-task total \
  --loss-weights '{"ss":1,"rsa":1,"disorder":0.5,"domain":10}' \
  --data-dir outputs/features/esm2_3b/train \
  --fasta-dir data/annotated \
  --manifest data/splits/dataset_manifest.csv \
  --fold 1 --output-dir outputs/cv \
  --hidden-layers 1280 160 40 --epochs 50 --patience 7 \
  --batch-size 200000 --num-workers 8 --dropout 0.3
```

Compare STL and MTL on the four global metrics (SS micro-AUC, RSA Pearson r,
disorder AUC, and domain AUC). The OOF proteins are split into 10
non-overlapping subsets, and each subset is scored as an independent test set:

```bash
esm-mppnet analyze-global-disjoint \
  --runs-dir outputs/cv --output-dir outputs/analysis_disjoint \
  --tasks ss rsa disorder domain \
  --scheme disjoint --n-subsets 10 --seed 42
```

Plot the disorder score densities for ordered and disordered residues:

```bash
esm-mppnet plot-disorder-density --predictions-dir outputs/cv/multi --output-dir figures
```

See [the CV workflow](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/src/cv_experiment/README.md) for the remaining STL,
analysis, final-training, and resource-summary commands. Portable Slurm entry
points are in `slurm/`; they require paths to be supplied as environment
variables and contain no personal cluster paths.

## Repository layout

```text
src/esm_mppnet/          Public CLI, feature extraction, and data validation
src/cv_experiment/       Fixed-fold CV, evaluation, and final training
src/encoder_*            Model and residue-dataset implementations
configs/                 Versioned experiment recipes
slurm/                   Portable HPC submission templates
analysis/                Disorder benchmark analysis scripts
checkpoints/             Bundled ESM-MPPNet inference weights
docs/                    Dataset, model card, output format, HPC notes
examples/                End-to-end prediction example
tests/                   Unit tests
data/annotated/          Included residue-level annotated protein records
data/splits/             Included train and independent-test FASTA files
data/examples/           Small synthetic validation record
```

## Data and models

The 2,862 residue-annotated records are included under `data/annotated/`, and
the aggregate training and independent-test FASTA inputs are included under
`data/splits/`. See [the dataset card](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/docs/dataset.md) for the record schema
and label semantics. ESM-derived `.pt` files are reproducible caches and should not be committed.

The trained ESM-MPPNet inference weights are included under
`checkpoints/external/ESM-MPPNet/`. See [the model card](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/docs/model_card.md)
and [checkpoint contract](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/checkpoints/README.md).

## Results

The disorder benchmark tables and figures can be regenerated with the scripts in
`analysis/disorder_benchmark/` (see its `RUN_STATISTICAL_ANALYSIS.md`). Raw
baseline predictions and model prediction tensors are not distributed.

## Citation and license

If you use ESM-MPPNet, please cite it using the metadata in `CITATION.cff`.

- **Code:** [MIT License](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/LICENSE).
- **Data and model weights** (`data/`, `checkpoints/`, `examples/expected_output/`):
  [CC BY 4.0](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/LICENSE-DATA).

ESM-MPPNet builds on [ESM-2](https://github.com/facebookresearch/esm), which is
released under the MIT License.
