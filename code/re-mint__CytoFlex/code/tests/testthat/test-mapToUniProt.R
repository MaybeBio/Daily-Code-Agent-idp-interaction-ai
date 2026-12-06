# Purpose: Unit tests for mapToUniProt function
# Author: Babak Eric Jadidzadeh Comillas
# Date: December 2, 2026
# Version: 0.2.0
# Bugs and Issues: None known

# ---- SECTION: HELPER FUNCTIONS ----

uniprot_reachable <- function() {
  chromeAgent <- "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
  
  apiQuery <- list(
    query = "(ACT1) AND (taxonomy_id:4932) AND (reviewed:true)",
    format = "json",
    fields = "accession,gene_primary",
    size = 1
  )
  
  tryCatch({
    res <- httr::GET(
      "https://rest.uniprot.org/uniprotkb/search",
      query = apiQuery,
      httr::user_agent(chromeAgent),
      httr::accept_json()
    )
    httr::status_code(res) == 200
  }, error = function(e) FALSE)
}

# ---- SECTION: UNIT TESTS ----

test_that("mapToUniProt maps real gene symbols and safely returns NA for fake symbols", {
  skip_if_not(uniprot_reachable(), "UniProt API is unreachable; skipping.")
  
  testNodes <- c("ACT1", "FAKE_GENE_XYZ_999")
  mappedDf <- mapToUniProt(nodeNames = testNodes, taxId = 4932)
  
  expect_s3_class(mappedDf, "data.frame")
  expect_equal(colnames(mappedDf), c("nodeName", "uniprotID"))
  expect_equal(nrow(mappedDf), 2)
  
  expect_false(is.na(mappedDf$uniprotID[mappedDf$nodeName == "ACT1"]))
  expect_true(is.na(mappedDf$uniprotID[mappedDf$nodeName == "FAKE_GENE_XYZ_999"]))
})

test_that("mapToUniProt resolves canonical gene symbols when includeGeneSymbol = TRUE", {
  skip_if_not(uniprot_reachable(), "UniProt API is unreachable; skipping.")
  
  orfNodes <- c("YGL035C", "YPL248C", "FAKE_ORF_999")
  mappedDf <- mapToUniProt(nodeNames = orfNodes, taxId = 4932, includeGeneSymbol = TRUE)
  
  expect_equal(colnames(mappedDf), c("nodeName", "uniprotID", "geneSymbol"))
  expect_equal(mappedDf$geneSymbol[mappedDf$nodeName == "YGL035C"], "MIG1")
  expect_equal(mappedDf$geneSymbol[mappedDf$nodeName == "YPL248C"], "GAL4")
  
  # Unmapped entries fall back to their original nodeName with NA accession
  expect_true(is.na(mappedDf$uniprotID[mappedDf$nodeName == "FAKE_ORF_999"]))
  expect_equal(mappedDf$geneSymbol[mappedDf$nodeName == "FAKE_ORF_999"], "FAKE_ORF_999")
})

test_that("mapToUniProt deduplicates repeated input node names", {
  skip_if_not(uniprot_reachable(), "UniProt API is unreachable; skipping.")
  
  dupNodes <- c("ACT1", "ACT1", "ACT1")
  resDf <- mapToUniProt(nodeNames = dupNodes, taxId = 4932)
  
  expect_equal(nrow(resDf), 1)
  expect_equal(resDf$nodeName[1], "ACT1")
})

# [END]