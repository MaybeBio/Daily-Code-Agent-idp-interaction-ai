# Purpose: Perform circular-linear correlation on network metrics
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 2, 2026
# Version: 0.1.2 (Warning-Suppressed Circular Conversion)
# Bugs and Issues: None known

# ---- SECTION: FUNCTION DEFINITION ----

#' Correlate Structural Flexibility with Network Degree
#'
#' Evaluates the statistical association between protein structural flexibility 
#' and interactome connectivity (degree centrality).
#'
#' @details
#' **Statistical Test:** Because dihedral variance maps to a periodic angular 
#' space (0 to 360 degrees) and network degree is a linear discrete integer, 
#' standard Pearson/Spearman tests are mathematically invalid. This function 
#' utilizes the Johnson-Wehrly circular-linear correlation coefficient 
#' (`circular::cor.circular`) to properly calculate the statistical relationship 
#' between the two distinct coordinate systems.
#'
#' @param flexScores A numeric vector of circular variance scores (0 to 1).
#' @param degreeScores A numeric vector of integers representing network degree.
#' @return A numeric value representing the circular-linear correlation coefficient.
#' @export
#'
#' @examples
#' data(cytoNodeData)
#' flexScores <- cytoNodeData$circularVariance
#' degreeScores <- cytoNodeData$degreeCentrality
#' correlationResult <- correlateFlexDegree(flexScores, degreeScores)
#' 
correlateFlexDegree <- function(flexScores, degreeScores) {
  
  if (length(flexScores) != length(degreeScores)) {
    stop("Input vectors must be of the same length.")
  }
  
  numElements <- length(flexScores)
  scaledFlex <- numeric(numElements)
  
  for (i in seq_along(flexScores)) {
    scaledFlex[i] <- flexScores[i] * 360
  }
  
  circularFlex <- circular::circular(x = scaledFlex, units = "degrees", template = "none")
  
  # Suppress internal third-party package coercion warnings during correlation
  corResult <- suppressWarnings({
    circular::cor.circular(x = circularFlex, y = degreeScores, test = FALSE)
  })
  
  return(corResult)
}

# [END]