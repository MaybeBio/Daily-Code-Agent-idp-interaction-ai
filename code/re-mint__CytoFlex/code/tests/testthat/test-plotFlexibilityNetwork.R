# Purpose: Unit tests for plotFlexibilityNetwork function
# Author: Babak Eric Jadidzadeh Comillas
# Date: December 2, 2026
# Version: 0.1.1 (layerClasses getting an additional character(1) parameter)
# Bugs and Issues: None known

# ---- SECTION: UNIT TESTS ----

test_that("plotFlexibilityNetwork rejects data frames missing required columns", {
  badData <- data.frame(
    wrongName = c("ACT1", "GAL4"),
    circularVariance = c(0.2, 0.4),
    degreeCentrality = c(3L, 10L)
  )
  
  expect_error(
    plotFlexibilityNetwork(inputData = badData),
    "inputData must contain 'nodeName', 'circularVariance', and 'degreeCentrality' columns."
  )
})

test_that("plotFlexibilityNetwork constructs polar plot with point and text layers", {
  validData <- data.frame(
    nodeName = c("ACT1", "GAL4", "MCM1"),
    circularVariance = c(0.22, 0.40, 0.05),
    degreeCentrality = c(3L, 10L, 18L),
    stringsAsFactors = FALSE
  )
  
  flexPlot <- plotFlexibilityNetwork(inputData = validData)
  
  expect_s3_class(flexPlot, "ggplot")
  expect_s3_class(flexPlot$coordinates, "CoordPolar")
  
  layerClasses <- vapply(flexPlot$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomPoint" %in% layerClasses)
  expect_true("GeomText" %in% layerClasses)
})

# [END]