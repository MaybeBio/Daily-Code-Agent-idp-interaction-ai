
<!-- README.md is generated from README.Rmd. Please edit that file -->

# CytoFlex

<!-- badges: start -->

<!-- badges: end -->

Integrates Directional Statistics With Cytoscape Network Topology To
Analyze Protein Conformations

## Description

A package designed to determine if highly connected “hub” proteins in a
biological network require greater 3D structural flexibility to bind to
their diverse targets. CytoFlex links a protein’s macro-level systems
role (network topology imported from Cytoscape) directly to its
micro-level conformational dynamics (dihedral angle circular variance).
This adds a novel structural-topology correlation workflow to
computational biology, identifying which master regulators rely on
intrinsically disordered regions to execute complex signaling logic.
Developed using R version 4.6.1 on macOS.

## Installation

You can install the development version of CytoFlex from
[GitHub](https://github.com/) with:

``` r
install.packages("devtools")
library("devtools")
devtools::install_github("re-mint/CytoFlex", build_vignettes = TRUE)
library("CytoFlex")
```

To run the shiny App:

``` r
CytoFlex::runCytoFlexApp()
```

## Overview

<img src="https://raw.githubusercontent.com/re-mint/CytoFlex/main/inst/extdata/yeast_perturbation.png" alt="Yeast perturbation" width="100%" />

``` r
ls("package:CytoFlex")
data(package = "CytoFlex") 
browseVignettes("CytoFlex")
```

### Functions

| Function | Description |
|:---|:---|
| `importCytoNetwork()` | Interfaces with an active Cytoscape session to pull node/edge lists and calculate degree centrality. |
| `mapToUniProt()` | Queries the UniProt REST API to map gene symbols/locus codes to accession IDs. |
| `getDihedralAngles()` | Downloads PDB or AlphaFold structures and extracts phi/psi backbone angles. |
| `calcDihedralVariance()` | Computes circular variance (flexibility score) from a vector of phi/psi angles. (0 to 1 scale). |
| `correlateFlexDegree()` | Calculates Johnson-Wehrly circular-linear correlation between angular flexibility and linear network degree. |
| `plotFlexibilityNetwork()` | Generates a ggplot2 polar coordinate visualization with node labels. |
| `runCytoFlexPipeline()` | Master orchestration wrapper automating the full workflow. |

## Contributions

- **Babak Eric Jadidzadeh Comillas**: Package author and lead developer.
  Designed the core logic mapping structural dihedral angles to network
  hub status, implemented all functions, and wrote the documentation and
  unit tests.

- circular package: Used in calcDihedralVariance() and
  correlateFlexDegree() to perform directional statistics.

- Generative AI Tools: Utilized to format the roxygen2 documentation
  tags and generate boilerplate unit tests (via testthat) to ensure
  strict CRAN compliance. AI outputs were manually reviewed and
  integrated into the final codebase.

## References

- Shannon, P., Markiel, A., Ozier, O., Baliga, N. S., Wang, J. T.,
  Ramage, D., Amin, N., Schwikowski, B., & Ideker, T. (2003). Cytoscape:
  A Software Environment for Integrated Models of Biomolecular
  Interaction Networks. *Genome Research*, 13(11), 2498-2504.

- Agostinelli, C., & Lund, U. (2022). *R package ‘circular’: Circular
  Statistics (version 0.4-95)*. CA: Department of Environmental
  Sciences, Informatics and Statistics, Ca’ Foscari University, Venice,
  Italy.

- Grant, B. J., Rodrigues, A. P. C., ElSawy, K. M., McCammon, J. A., &
  Caves, L. S. D. (2006). Bio3d: an R package for the comparative
  analysis of protein structures. *Bioinformatics*, 22(21), 2695-2696.

## Acknowledgements

This package was developed as part of an assessment for 2026 BCB410H:
Applied Bioinformatics course at the University of Toronto, Toronto,
CANADA. CytoFlex welcomes issues, enhancement requests, and other
contributions. To submit an issue, use the GitHub issues.

## Other Topics

### Equity, Diversity, and Inclusion (EDI)

Efforts were made to ensure all package vignettes and error messages
utilize plain, accessible language to lower the barrier for researchers
transitioning from wet-lab biology to computational structural analysis.
