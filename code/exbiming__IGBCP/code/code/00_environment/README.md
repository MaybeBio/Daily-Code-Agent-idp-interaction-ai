# 00. Software requirements

[Analysis guide](https://github.com/exbiming/IGBCP/blob/HEAD/code/README.md) | [Proteome sources](https://github.com/exbiming/IGBCP/blob/HEAD/code/01_proteome_sources)

The [software table](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/software_versions.tsv) lists
recorded versions, not a single installation environment. The clustering
runs used Python 3.11.6 for [batch 1](https://github.com/exbiming/IGBCP/blob/HEAD/results/species/batch1_final_k.tsv)
and Python 3.12.3 for [batch 2](https://github.com/exbiming/IGBCP/blob/HEAD/results/species/batch2_final_k.tsv).
Entries marked `pIFCmap` refer to the predictor installation.

| Analysis | Software |
| --- | --- |
| File verification, input inspection | Python 3.10 or later, standard library |
| IDR identification | MobiDB-lite 4.0, Bash, Conda |
| Feature calculation and clustering | NumPy, pandas, SciPy, localCIDER, Numba, scikit-learn, kneed, matplotlib, joblib |
| Annotation and enrichment | requests, goatools; R with clusterProfiler, dplyr, readr, stringr, tidyr and tibble |
| Community detection and branch support | python-igraph, leidenalg; R with pvclust |
| Prediction | [pIFCmap v1.2.2](https://github.com/exbiming/pifcmap/releases/tag/v1.2.2) and the Plant17 v2026.04.23 reference |
| Rebuilding labels and evaluating predictions | Python 3.10 or later with NumPy, pandas, SciPy and joblib (1.3 or later) |
| Figures | R with ggplot2, grid, svglite and systemfonts |

The [IDR launcher](https://github.com/exbiming/IGBCP/blob/HEAD/code/02_idr_prediction/run_stage2_group_mobidblite4.sh)
expects `tools/MobiDB-lite`, `tools/conda` and a Conda environment named
`IDR`. The modified MobiDB-lite installation is not included. The
[IDR tables](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#idr-assignments) allow analysis to
start directly at Stage 03.

To check files, links and table counts without installing the predictor,
run `python3 .github/check_release.py` from the repository root.
