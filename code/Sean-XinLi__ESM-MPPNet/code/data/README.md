# ESM-MPPNet annotated dataset

`annotated/` contains 2,862 protein records covering 1,596,056 residues.
`splits/train_set.fasta` and `splits/test_set.fasta` provide the aggregate
sequence lists used for feature extraction and independent testing. These files
are intentionally part of the repository so a clone contains the dataset used
by the training pipeline.

## Format

Each `<protein_id>.fasta` file uses fixed line positions:

1. `>protein_id`
2. amino-acid sequence
3. secondary-structure labels
4. comma-separated RSA values
5. disorder labels
6. domain labels
7. binding labels

Blank annotation lines represent a task with no available labels; they must not
be removed because their position defines the field. Every non-empty annotation
has one value per residue. Validate the complete dataset with:

```bash
esm-mppnet validate-data data/annotated
```

## Included splits

- `splits/train_set.fasta`: development/training proteins
- `splits/test_set.fasta`: independent-test proteins
- `splits/dataset_manifest.csv`: immutable development/test membership and CV folds
- `splits/fold_1.json` through `fold_5.json`: exact train/validation protein IDs
- `splits/split_metadata.json`: split method, counts, provenance, and checksums

The five-fold assignment is the historical formal split preserved from
`cv_5`. Do not regenerate it when reproducing reported experiments. The
published manifest removes contributor-specific feature paths but preserves
every original fold assignment; its metadata records the source checksum.

These records are released under [CC BY 4.0](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/LICENSE-DATA). See
[the dataset card](https://github.com/Sean-XinLi/ESM-MPPNet/blob/HEAD/docs/dataset.md) for the schema and label semantics.
