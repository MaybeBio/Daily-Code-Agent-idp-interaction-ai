# Purpose: Unit and integration tests for runCytoFlexApp and Shiny app initialization
# Author: Babak Eric Jadidzadeh Comillas
# Date: December 2, 2026
# Version: 0.1.1
# Bugs and Issues: None known

# ---- SECTION: UNIT TESTS ----

test_that("runCytoFlexApp errors cleanly if shiny-scripts directory is missing", {
  local_mocked_bindings(
    .getShinyAppDir = function() ""
  )
  
  expect_error(
    runCytoFlexApp(),
    "Could not find 'shiny-scripts' directory. Try re-installing 'CytoFlex'."
  )
})

test_that("runCytoFlexApp locates shiny-scripts and invokes shiny::runApp", {
  launchedDir <- NULL
  launchedMode <- NULL
  
  local_mocked_bindings(
    runApp = function(appDir, display.mode = "normal", ...) {
      launchedDir <<- appDir
      launchedMode <<- display.mode
      invisible(TRUE)
    },
    .package = "shiny"
  )
  
  res <- runCytoFlexApp()
  
  expect_true(res)
  expect_true(nzchar(launchedDir))
  expect_true(file.exists(file.path(launchedDir, "app.R")))
  expect_equal(launchedMode, "normal")
})

test_that("inst/shiny-scripts/app.R builds a valid Shiny app object", {
  appDir <- system.file("shiny-scripts", package = "CytoFlex")
  skip_if_not(nzchar(appDir) && file.exists(file.path(appDir, "app.R")), "Shiny app.R not installed; skipping.")
  
  appObj <- shiny::shinyAppDir(appDir)
  expect_s3_class(appObj, "shiny.appobj")
})

# [END]