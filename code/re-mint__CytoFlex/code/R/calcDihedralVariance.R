# Purpose: Calculate circular variance from dihedral angles
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 2, 2026
# Version: 0.1.0
# Bugs and Issues: None known

# ---- SECTION: FUNCTION DEFINITION ----

#' Calculate Dihedral Circular Variance (Structural Flexibility)
#'
#' Computes the circular variance of a vector of dihedral angles (phi or psi) 
#' measured in degrees. This metric quantifies backbone structural heterogeneity.
#'
#' @details 
#' **Measuring Flexibility:** Flexibility is quantified by the scatter of 
#' dihedral angles. Highly structured, rigid proteins (dominated by alpha-helices 
#' and beta-sheets) exhibit tightly clustered angles (low circular variance). 
#' Highly flexible proteins with intrinsically disordered regions exhibit widely 
#' distributed angles (high circular variance).
#' 
#' **Handling Multiple Conformations:** While AlphaFold provides a single static 
#' prediction serving as a baseline proxy for disorder, true conformational 
#' dynamics can be assessed by passing NMR ensembles from the PDB into this 
#' pipeline, allowing for the comparison of variance across multiple structural states.
#'
#' @param angleVector A numeric vector containing dihedral angles in degrees.
#' @param naRm A logical value indicating whether NA values should be stripped before computation. Default is TRUE.
#'
#' @return A single numeric value representing the circular variance (between 0 and 1).
#' @export
#'
#' @examples
#' sampleAngles <- c(45, 50, 42, 355, 10)
#' varianceScore <- calcDihedralVariance(angleVector = sampleAngles)
#' print(varianceScore)
#' 
calcDihedralVariance <- function(angleVector, naRm = TRUE) {
  
  if (length(angleVector) == 0) {
    stop("Input angleVector cannot be empty.")
  }
  
  if (naRm == TRUE) {
    cleanAngles <- angleVector[!is.na(angleVector)]
  } else {
    cleanAngles <- angleVector
  }
  
  # Convert standard numeric vector to a circular object
  circularAngles <- circular::circular(x = cleanAngles, 
                                       type = "angles", 
                                       units = "degrees", 
                                       template = "none", 
                                       modulo = "asis", 
                                       zero = 0, 
                                       rotation = "counter")
  
  # Calculate variance using package::function() paradigm
  flexScore <- circular::var.circular(x = circularAngles, na.rm = naRm)
  
  # Ensure explicit numeric return type
  resultValue <- as.numeric(flexScore)
  
  return(resultValue)
}

# [END]