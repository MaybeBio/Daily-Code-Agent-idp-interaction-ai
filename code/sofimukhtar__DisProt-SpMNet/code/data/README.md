# Data

| Folder | Content | In git |
|---|---|---|
| `raw/` | DisProt FASTA (`DisProt_2025_12_IDPO-GO.fasta`), downloaded UniProt sequences | no |
| `intermediate/` | SIFTS tables, unique-region workbook, PDB matches, DSSP files, per-region label columns | no |
| `processed/` | `idp_dataset_L200.npz`, `idp_dataset_L200_index.tsv`, `region_ss_final.txt`, `examples/IDP_10.txt` | yes |
| `embeddings/` | `prott5_L200.npy` (2,534 × 200 × 1,024, float16, about 1 GB) | no |
| `splits/` | `accession_split_assignment.tsv` (fixed), `accession_split.json`, and after CD-HIT `cluster_split.json`, `cluster_assignment.json`, identity audit | split files yes |

Rebuild everything with `bash preprocessing/run_pipeline.sh data/raw/DisProt_2025_12_IDPO-GO.fasta`, or only the embeddings and splits as shown in the main README.
