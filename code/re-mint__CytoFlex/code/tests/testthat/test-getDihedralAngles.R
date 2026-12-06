# Purpose: Unit tests for structural data fetching and pipeline integration
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 3, 2026
# Version: 0.1.0

# ---- SECTION: HELPER FUNCTIONS ----

# Check if external APIs are reachable to prevent false test failures offline
apis_reachable <- function() {
  pdb_up <- tryCatch({
    httr::status_code(httr::GET("https://data.rcsb.org/rest/v1/core/entry/1HEL")) == 200
  }, error = function(e) FALSE)
  
  af_up <- tryCatch({
    httr::status_code(httr::GET("https://alphafold.ebi.ac.uk/api/prediction/P04637")) == 200
  }, error = function(e) FALSE)
  
  return(pdb_up && af_up)
}

# ---- SECTION: UNIT TESTS ----

test_that("getDihedralAngles errors cleanly on non-existent PDB or AlphaFold IDs", {
  skip_if_not(apis_reachable(), "External structural APIs are unreachable; skipping.")
  
  expect_error(
    getDihedralAngles(proteinId = "9999", source = "PDB", angleType = "phi"),
    "Failed to parse structure for ID: 9999"
  )
  
  expect_error(
    getDihedralAngles("INVALID_UNIPROT_ID", source = "AlphaFold"), 
    "was not found or API rate-limit exceeded")
})

test_that("getDihedralAngles handles invalid arguments", {
  expect_error(getDihedralAngles("1HEL", source = "UNIPROT", angleType = "phi"), 
               "source must be either 'PDB' or 'AlphaFold'")
  
  expect_error(getDihedralAngles("1HEL", source = "PDB", angleType = "omega"), 
               "angleType must be 'phi' or 'psi'")
})

test_that("getDihedralAngles successfully fetches and parses PDB data", {
  skip_if_not(apis_reachable(), "External structural APIs are unreachable; skipping.")
  
  phi_angles <- getDihedralAngles(proteinId = "1HEL", source = "PDB", angleType = "phi")
  
  expect_type(phi_angles, "double")
  expect_true(length(phi_angles) > 100) # 1HEL has 129 residues
  expect_true(any(is.na(phi_angles)))   # N-terminus naturally lacks a phi angle
})

test_that("getDihedralAngles successfully fetches and parses AlphaFold data", {
  skip_if_not(apis_reachable(), "External structural APIs are unreachable; skipping.")
  
  psi_angles <- getDihedralAngles(proteinId = "P04637", source = "AlphaFold", angleType = "psi")
  
  expect_type(psi_angles, "double")
  expect_true(length(psi_angles) > 300) # p53 has 393 residues
})

test_that("Full structural flexibility pipeline successfully integrates", {
  skip_if_not(apis_reachable(), "External structural APIs are unreachable; skipping.")
  
  # 1. Fetch
  lysozyme_phi <- getDihedralAngles(proteinId = "1HEL", source = "PDB", angleType = "phi")
  
  # 2. Calculate Variance
  lysozyme_variance <- calcDihedralVariance(angleVector = lysozyme_phi, naRm = TRUE)
  
  expect_type(lysozyme_variance, "double")
  expect_true(lysozyme_variance >= 0 && lysozyme_variance <= 1)
  
  # 3. Plot Generation
  testData <- data.frame(
    nodeName = "1HEL",
    circularVariance = lysozyme_variance,
    degreeCentrality = 12L,
    stringsAsFactors = FALSE
  )
  
  flexPlot <- plotFlexibilityNetwork(inputData = testData)
  
  # Verify it returns a valid ggplot2 object
  expect_s3_class(flexPlot, "ggplot")
})

# [END]