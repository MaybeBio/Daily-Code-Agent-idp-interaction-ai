# Purpose: Launch the interactive Shiny application for CytoFlex
# Author: Babak Eric Jadidzadeh Comillas
# Date: December 2, 2026
# Version: 0.1.1
# Bugs and Issues: None known

# ---- SECTION: HELPER FUNCTIONS ----

# Internal helper to resolve the installed shiny-scripts directory
.getShinyAppDir <- function() {
  system.file("shiny-scripts", package = "CytoFlex")
}

# ---- SECTION: FUNCTION DEFINITION ----

#' Launch the CytoFlex Shiny Application
#'
#' Opens the interactive Shiny web application located in
#' \code{inst/shiny-scripts/app.R} for exploring protein network degree
#' centrality and structural flexibility.
#'
#' @return Invokes \code{shiny::runApp()} to launch the interactive application.
#' @importFrom shiny runApp
#' @export
#'
#' @examples
#' \dontrun{
#' runCytoFlexApp()
#' }
#'
#' @references
#' Posit Software, PBC. (2024). Shiny Basics.
#' \url{https://shiny.posit.co/r/getstarted/shiny-basics/lesson1/}
#'
runCytoFlexApp <- function() {
  appDir <- .getShinyAppDir()
  if (appDir == "") {
    stop("Could not find 'shiny-scripts' directory. Try re-installing 'CytoFlex'.")
  }
  shiny::runApp(appDir, display.mode = "normal")
}

# [END]