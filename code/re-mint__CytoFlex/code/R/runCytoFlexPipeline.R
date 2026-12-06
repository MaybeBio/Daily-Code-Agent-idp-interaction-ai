# Purpose: End-to-end orchestration of the CytoFlex pipeline
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 3, 2026
# Version: 0.2.0 (Integrated Plot Rendering)
# Bugs and Issues: None known

# ---- SECTION: FUNCTION DEFINITION ----

#' Execute Full CytoFlex Pipeline and Render Plot
#'
#' Orchestrates the complete workflow: extracts network topology from Cytoscape, 
#' maps node names to UniProt IDs, safely fetches 3D structures from AlphaFold, 
#' calculates structural flexibility, and automatically renders the final polar plot.
#'
#' @param cytoNameColumn The Cytoscape node attribute containing the labels (e.g., "name", "COMMON").
#' @param taxId The NCBI taxonomy ID for ID mapping (default: 4932 for Yeast).
#' @param angleType The dihedral angle to analyze (\code{"phi"} or \code{"psi"}).
#' @param naRm Logical; whether to drop nodes that fail to map or download.
#'
#' @return Invisibly returns the fully merged data frame while printing the plot.
#' @export
#'
#' @examples
#' \dontrun{
#' # Run the complete pipeline and instantly see the plot
#' finalData <- runCytoFlexPipeline(cytoNameColumn = "COMMON", taxId = 4932)
#' }
#' 
runCytoFlexPipeline <- function(cytoNameColumn = "name", taxId = 4932, angleType = "phi", naRm = TRUE) {
  
  # 1. Network Extraction
  message("Step 1: Extracting network topology from Cytoscape...")
  netData <- importCytoNetwork(nameColumn = cytoNameColumn)
  
  if (nrow(netData) == 0) stop("Cytoscape network is empty.")
  
  # 2. ID Mapping
  message("Step 2: Mapping Cytoscape names to UniProt IDs...")
  idMap <- mapToUniProt(nodeNames = netData$nodeName, taxId = taxId)
  
  mergedData <- merge(netData, idMap, by = "nodeName", all.x = TRUE)
  
  # 3. Structural Fetching and Math
  message("Step 3: Fetching AlphaFold structures and calculating circular variance...")
  
  mergedData$circularVariance <- NA_real_
  
  for (i in seq_len(nrow(mergedData))) {
    uid <- mergedData$uniprotID[i]
    
    if (!is.na(uid)) {
      angles <- tryCatch({
        getDihedralAngles(proteinId = uid, source = "AlphaFold", angleType = angleType)
      }, error = function(e) {
        warning(paste("Failed to fetch structure for", uid, ":", e$message), call. = FALSE)
        return(NULL)
      })
      
      if (!is.null(angles)) {
        mergedData$circularVariance[i] <- calcDihedralVariance(angleVector = angles, naRm = TRUE)
      }
    }
  }
  
  # 4. Data Cleaning
  if (naRm) {
    message("Step 4: Cleaning output (removing nodes with missing structural data)...")
    mergedData <- mergedData[!is.na(mergedData$circularVariance), ]
  }
  
  finalOutput <- mergedData[, c("nodeName", "uniprotID", "degreeCentrality", "circularVariance")]
  
  message(paste("Pipeline complete. Successfully processed", nrow(finalOutput), "nodes."))
  
  # 5. Automatic Plot Rendering
  message("Step 5: Rendering plot to the presentation tab...")
  # Passes the exact schema required to the ggplot2 engine[cite: 6]
  flexPlot <- plotFlexibilityNetwork(inputData = finalOutput)
  print(flexPlot)
  
  # Return the data invisibly so it doesn't flood the console, but can still be assigned to a variable
  return(invisible(finalOutput))
}

# [END]