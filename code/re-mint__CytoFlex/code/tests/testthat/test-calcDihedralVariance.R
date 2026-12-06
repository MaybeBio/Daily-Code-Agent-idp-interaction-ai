# Purpose: Unit tests for calcDihedralVariance function
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 2, 2026
# Version: 0.1.0
# Bugs and Issues: None known

# ---- SECTION: UNIT TESTS ----

test_that("calcDihedralVariance handles standard angular vectors correctly", {
  
  # Create a tightly grouped angular vector (low variance)
  tightAngles <- c(45, 46, 44, 45, 47)
  tightVariance <- calcDihedralVariance(angleVector = tightAngles, naRm = TRUE)
  
  # Create a highly dispersed angular vector (high variance)
  looseAngles <- c(0, 90, 180, 270)
  looseVariance <- calcDihedralVariance(angleVector = looseAngles, naRm = TRUE)
  
  # Expect the tight group to have a variance very close to 0
  expect_true(tightVariance < 0.05)
  
  # Expect the loose group to have a much higher variance than the tight group
  expect_true(looseVariance > tightVariance)
  
})

test_that("calcDihedralVariance rejects empty inputs defensively", {
  
  emptyVector <- numeric(0)
  
  expect_error(calcDihedralVariance(angleVector = emptyVector), 
               "Input angleVector cannot be empty.")
  
})

test_that("calcDihedralVariance handles NA values according to naRm parameter", {
  
  anglesWithNA <- c(45, 46, NA, 44, 45)
  
  # Should strip NA and return valid numeric when naRm = TRUE
  cleanVar <- calcDihedralVariance(angleVector = anglesWithNA, naRm = TRUE)
  expect_false(is.na(cleanVar))
  
  # Should propagate NA when naRm = FALSE
  naVar <- calcDihedralVariance(angleVector = anglesWithNA, naRm = FALSE)
  expect_true(is.na(naVar))
})

# [END]