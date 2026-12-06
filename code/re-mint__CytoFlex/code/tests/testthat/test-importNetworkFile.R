# Purpose: Unit tests for importNetworkFile function
# Author: Babak Eric Jadidzadeh Comillas
# Date: December 2, 2026
# Version: 0.1.1
# Bugs and Issues: None known

# ---- SECTION: UNIT TESTS ----

test_that("importNetworkFile parses any .sif file placed in tests/testthat", {
  sifFiles <- list.files(
    path = testthat::test_path(),
    pattern = "\\.sif$",
    ignore.case = TRUE,
    full.names = TRUE
  )
  
  skip_if(
    length(sifFiles) == 0,
    "There needs to be a .sif file in the tests/testthat directory to run this test."
  )
  
  netDf <- importNetworkFile(filePath = sifFiles[1])
  
  expect_s3_class(netDf, "data.frame")
  expect_equal(colnames(netDf), c("nodeName", "degreeCentrality"))
  expect_type(netDf$nodeName, "character")
  expect_type(netDf$degreeCentrality, "integer")
  expect_true(nrow(netDf) > 0)
  expect_false(any(is.na(netDf$nodeName) | !nzchar(netDf$nodeName)))
  expect_true(all(netDf$degreeCentrality >= 1L))
})