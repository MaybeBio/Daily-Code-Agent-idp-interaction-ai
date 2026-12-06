# Purpose: Documentation for the built-in CytoFlex datasets
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 2, 2026
# Version: 0.1.0
# Bugs and Issues: None known

# ---- SECTION: DATA DOCUMENTATION ----

#' Sample Cytoscape Node Topology and Flexibility Data
#'
#' A dataset containing the pre-calculated network degree centrality and 
#' structural dihedral circular variance (flexibility score) for 50 simulated 
#' Arabidopsis thaliana proteins, mirroring a photomorphogenesis signaling network.
#'
#' @source Simulated based on BioGRID interaction density for core circadian regulators.
#'
#' @format A data frame with 50 rows and 3 variables:
#' \describe{
#'   \item{nodeName}{The locus code or gene symbol of the protein.}
#'   \item{degreeCentrality}{The number of interactions (edges) the node has in the network.}
#'   \item{circularVariance}{The structural flexibility score calculated from phi/psi dihedral angles, ranging from 0 (rigid) to 1 (highly flexible).}
#' }
#'
#' @examples
#' \dontrun{
#' cytoNodeData
#' head(cytoNodeData)
#' }
"cytoNodeData"

# [END]