# Purpose: Unit tests for importCytoNetwork function
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 2, 2026
# Version: 2.0.1
# Bugs and Issues: None known

# ---- SECTION: UNIT TESTS ----

test_that("importCytoNetwork fails gracefully when Cytoscape is unavailable", {
  
  cytoIsRunning <- tryCatch({
    httr::status_code(httr::GET("http://localhost:1234/v1/version")) == 200
  }, error = function(e) FALSE)
  
  if (cytoIsRunning == FALSE) {
    expect_error(
      importCytoNetwork(), 
      "Unable to connect to Cytoscape. Please ensure Cytoscape is open and the REST API is active."
    )
  } else {
    skip("Cytoscape is running; skipping offline connection test.")
  }
})

test_that("importCytoNetwork successfully builds degree table when network is active", {
  
  cytoIsRunning <- tryCatch({
    httr::status_code(httr::GET("http://localhost:1234/v1/version")) == 200
  }, error = function(e) FALSE)
  
  if (cytoIsRunning == TRUE) {
    
    # Check if a network is actually loaded using strict JSON headers
    netRes <- httr::GET("http://localhost:1234/v1/networks", httr::accept_json())
    suids <- unlist(jsonlite::fromJSON(httr::content(netRes, "text", encoding = "UTF-8")))
    
    suidNums <- as.numeric(suids)
    suidNums <- suidNums[!is.na(suidNums)]
    
    if (length(suidNums) > 0) {
      resultTable <- importCytoNetwork()
      
      expect_true(is.data.frame(resultTable))
      expect_equal(colnames(resultTable), c("nodeName", "degreeCentrality"))
      expect_true(is.integer(resultTable$degreeCentrality))
      expect_true(nrow(resultTable) > 0)
    } else {
      skip("Cytoscape is open but no network is loaded; skipping data retrieval test.")
    }
    
  } else {
    skip("Cytoscape is not running; skipping active network test.")
  }
  
})

# [END]