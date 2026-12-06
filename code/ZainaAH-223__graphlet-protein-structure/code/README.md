# Graphlet protein structure

Can graphlets of residue-contact networks recognise protein structural
similarity without explicit structural alignment? Using 1,710 CATH domains
(3 classes, 57 topologies), we compare simple network statistics, graphlets
and sequence-order-aware graphlets, test sensitivity to the contact cutoff
and protein length, and compare with TM-align on a subset. An extension asks
how intrinsic disorder shows up in the contact networks of AlphaFold models
(150 DisProt proteins).

The core follows GRAFENE (Faisal et al. 2017) and Newaz et al. (2020); the
disorder extension is new.

Author: Zaina Alhemeiri (ORCID [0009-0004-8008-1935](https://orcid.org/0009-0004-8008-1935))

## Publication

None yet. CBIO7205 course project (MBZUAI, 2026).

## Reproduce the results

Requirements: [Pixi](https://pixi.prefix.dev/latest/) and an internet
connection. Linux or macOS on Apple silicon (the platforms in `pixi.toml`).

```bash
git clone https://github.com/ZainaAH-223/graphlet-protein-structure.git
cd graphlet-protein-structure
pixi install --locked
pixi run reproduce
```

`pixi run reproduce` installs the exact software versions in `pixi.lock`,
downloads the raw data and checks its checksums, builds ORCA at a pinned
commit, runs the Snakemake workflow and renders the report. A GitHub Action
runs the same command on every push.

Disorder extension (not part of `reproduce` yet):
`pixi run snakemake --cores all extension`. All tasks: `pixi task list`.

## Hardware

Measured on a GitHub Actions runner (ubuntu-latest, 4 cores): the full
workflow takes about 2 hours. Also runs on an Apple M5 Pro (15 cores,
24 GB RAM). Disk: about
2 GB for the software environment, 1.2 GB for the raw data, under 100 MB
for processed data and results.

## Outputs

| Path | Content |
|------|---------|
| `reports/report.html`, `reports/report.pdf` | The report |
| `results/evaluation/` | AUPR/AUROC for every feature set, K, cutoff and CATH level; length sensitivity |
| `results/tmalign/` | TM-align subset comparison, bootstrap CIs, runtime |
| `results/figures/` | Report figures |
| `results/dataset/`, `results/networks/` | Dataset and network summaries |
| `results/extension/` | Disorder extension tables and figures |

Expected main result (normalised ordered graphlets, K = 6, 7.5 Å):
AUPR 0.563 for same CATH class (random 0.333) and 0.192 for same
topology (random 0.017).

## Data

All data are public and downloaded by scripts; none are stored in this
repository. Sources, versions and checksums are in `metadata/`.

| Data | Version | License |
|------|---------|---------|
| CATH S40 non-redundant domains + classification | v4.4.0 | CC BY 4.0 |
| RCSB PDB (pipeline test structures, method lookup) | — | CC0 |
| DisProt consensus annotations | 2026_06 | CC BY 4.0 |
| AlphaFold DB models (150 proteins, `metadata/alphafold_models.tsv`) | v6 | CC BY 4.0 |

**Data availability.** All data analysed here are publicly available and no
new data were generated. CATH v4.4.0 (<https://www.cathdb.info>), DisProt
release 2026_06 (<https://disprot.org>), AlphaFold DB v6 models
(<https://alphafold.ebi.ac.uk>) and RCSB PDB entries (<https://www.rcsb.org>)
are downloaded by `scripts/` with the URLs, versions and SHA-256 checksums
recorded in `metadata/`.

## Repository contents

See `docs/structure.md` (each folder also has its own README).

## Use of AI tools

See `docs/ai-use.md`.

## Cite

See `CITATION.cff` (GitHub: "Cite this repository").

## License

Code: MIT (`LICENSE`). Report text and figures: CC BY 4.0. Data: see Data.

## Contact

Questions and problems: open an issue on GitHub.

---
Project layout generated from the Reproducible and Open Science project template
(<https://github.com/khan-lab/cbio7501-f26/tree/main/templates/cookiecutter-repro-project>).
