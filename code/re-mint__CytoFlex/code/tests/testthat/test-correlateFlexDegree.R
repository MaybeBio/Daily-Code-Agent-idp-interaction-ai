# Purpose: Unit tests for correlateFlexDegree function
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 3, 2026
# Version: 0.1.0
# Bugs and Issues: None known

# ---- SECTION: UNIT TESTS ----

test_that("correlateFlexDegree calculates valid circular-linear correlation", {
  
  flexScores <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  degreeScores <- c(2L, 5L, 10L, 15L, 20L)
  
  corResult <- correlateFlexDegree(flexScores = flexScores, degreeScores = degreeScores)
  
  expect_type(corResult, "double")
  expect_true(!is.na(corResult))
  expect_true(corResult >= 0 && corResult <= 1)
})

test_that("correlateFlexDegree rejects vectors of unequal length", {
  
  flexScores <- c(0.1, 0.2, 0.3)
  degreeScores <- c(1L, 2L)
  
  expect_error(
    correlateFlexDegree(flexScores = flexScores, degreeScores = degreeScores),
    "Input vectors must be of the same length."
  )
})

# [END]