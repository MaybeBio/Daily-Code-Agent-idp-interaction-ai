# Purpose: Generate polar coordinate visualization of results
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 3, 2026
# Version: 0.2.0 (Point Labeling)
# Bugs and Issues: None known

# ---- SECTION: FUNCTION DEFINITION ----

#' Plot Flexibility Network
#'
#' Generates a circular-linear scatter plot mapping Cytoscape network degree 
#' to the radius (magnitude) and structural flexibility to the perimeter (angle) 
#' using polar coordinates in ggplot2. Points are labeled with their node names.
#'
#' @param inputData A data frame containing 'nodeName', 'degreeCentrality', and 'circularVariance' columns.
#'
#' @return A ggplot2 object representing the angular flexibility plot. 
#' @export
#'
#' @examples
#' data(cytoNodeData)
#' flexPlot <- plotFlexibilityNetwork(inputData = cytoNodeData)
#' print(flexPlot)
#' 
plotFlexibilityNetwork <- function(inputData) {
  
  # Validate that all three required columns exist[cite: 4]
  req_cols <- c("nodeName", "circularVariance", "degreeCentrality")
  if (!all(req_cols %in% colnames(inputData))) {
    stop("inputData must contain 'nodeName', 'circularVariance', and 'degreeCentrality' columns.")
  }
  
  # Convert flexibility variance (0-1) to an angular representation (0-360)[cite: 4]
  inputData$angleMap <- inputData$circularVariance * 360
  
  # Generate plot explicitly using ggplot2:: paradigm[cite: 4]
  flexPlot <- ggplot2::ggplot(data = inputData, 
                              mapping = ggplot2::aes(x = angleMap, y = degreeCentrality)) +
    # Render the data points[cite: 4]
    ggplot2::geom_point(color = "darkblue", alpha = 0.7, size = 3) +
    # Add labels just above each point (vjust = -1) to prevent overlapping the dot
    ggplot2::geom_text(ggplot2::aes(label = nodeName), vjust = -1, size = 3.5, color = "black") +
    # Transform to circular layout[cite: 4]
    ggplot2::coord_polar(theta = "x", start = 0) +
    ggplot2::scale_x_continuous(limits = c(0, 360), 
                                breaks = seq(from = 0, to = 315, by = 45)) +
    ggplot2::labs(title = "Network Topology vs. Structural Flexibility",
                  x = "Dihedral Circular Variance (Mapped to Angle)",
                  y = "Network Degree Centrality") +
    ggplot2::theme_minimal()
  
  return(flexPlot)
}

# [END]