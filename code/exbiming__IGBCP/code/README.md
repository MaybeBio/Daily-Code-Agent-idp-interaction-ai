# Sequence grammar defines cross-species functional classes of plant intrinsically disordered regions

**[pIFCmap: prediction software](https://github.com/exbiming/pifcmap)** · **[Study datasets on Zenodo](https://doi.org/10.5281/zenodo.24987745)**

IGBCP (IDR Grammar-Based Classification and Prediction) contains the analysis
scripts, source data and supplementary tables for this study.

## Repository contents

| Directory | Contents |
| --- | --- |
| [code](https://github.com/exbiming/IGBCP/blob/HEAD/code/README.md) | Methods, software requirements and commands to reproduce the analyses |
| [data](https://github.com/exbiming/IGBCP/blob/HEAD/data/README.md) | Proteomes, annotations, reference models and evaluation inputs |
| [results](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md) | IDR assignments, enrichment tables, functional classes and predictions |

## Analysis workflow

| Stage | Analysis | Related files |
| --- | --- | --- |
| [00](https://github.com/exbiming/IGBCP/blob/HEAD/code/00_environment) | Software requirements | [Versions](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/software_versions.tsv) |
| [01](https://github.com/exbiming/IGBCP/blob/HEAD/code/01_proteome_sources) | Reference proteomes and quality control | [Sources and checks](https://github.com/exbiming/IGBCP/blob/HEAD/data/species/pep_reference_sources.xlsx) |
| [02](https://github.com/exbiming/IGBCP/blob/HEAD/code/02_idr_prediction) | Identification of intrinsically disordered regions (IDRs) | [IDR sequences](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#idr-assignments) |
| [03](https://github.com/exbiming/IGBCP/blob/HEAD/code/03_nardini_features) | Sequence composition and patterning with NARDINI+ | [Feature definitions](https://github.com/exbiming/IGBCP/blob/HEAD/data/reference/feature_manifest.tsv) |
| [04](https://github.com/exbiming/IGBCP/blob/HEAD/code/04_clustering) | Clustering within each proteome | [Cluster profiles](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#reference-proteomes) |
| [05](https://github.com/exbiming/IGBCP/blob/HEAD/code/05_k_selection) | Selection of the number of clusters | [Candidate models and final K](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#model-selection) |
| [06](https://github.com/exbiming/IGBCP/blob/HEAD/code/06_idrome_mapping) | Assignment of IDRs to clusters | [Assignments](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#idr-assignments) |
| [07](https://github.com/exbiming/IGBCP/blob/HEAD/code/07_functional_enrichment) | GO and KEGG enrichment | [Annotations](https://github.com/exbiming/IGBCP/blob/HEAD/data/README.md#functional-annotations) and [enrichment tables](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#functional-enrichment) |
| [08](https://github.com/exbiming/IGBCP/blob/HEAD/code/08_pifc_discovery) | Identification of plant IDR functional classes (pIFCs) | [Communities and class membership](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#plant-idr-functional-classes) |
| [09](https://github.com/exbiming/IGBCP/blob/HEAD/code/09_prediction) | Prediction with pIFCmap | [Query sequences and labels](https://github.com/exbiming/IGBCP/blob/HEAD/data/README.md#evaluation-inputs) |
| [10](https://github.com/exbiming/IGBCP/blob/HEAD/code/10_validation) | Evaluation of functional transfer and pIFC assignments | [Predictions and scores](https://github.com/exbiming/IGBCP/blob/HEAD/results/README.md#prediction-tables) |

## Data and code availability

The [file index](https://github.com/exbiming/IGBCP/blob/HEAD/data/provenance.tsv) records sources and checksums for the
code and tables in this repository. The study datasets are deposited at
[Zenodo, doi:10.5281/zenodo.24987745](https://doi.org/10.5281/zenodo.24987745).
[pIFCmap](https://github.com/exbiming/pifcmap) is maintained separately.

## Citation and license

Please cite the [study and dataset](https://github.com/exbiming/IGBCP/blob/HEAD/CITATION.cff). The analysis code is
licensed under [MIT](https://github.com/exbiming/IGBCP/blob/HEAD/LICENSE) and the study data under [CC BY 4.0](https://github.com/exbiming/IGBCP/blob/HEAD/LICENSE-DATA).
[Third-party resources](https://github.com/exbiming/IGBCP/blob/HEAD/data/README.md#attribution) retain their original terms.
