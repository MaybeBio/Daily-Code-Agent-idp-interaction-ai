# Purpose: Map gene symbols or locus codes to UniProt Accession IDs
# Author: Babak Eric Jadidzadeh Comillas
# Date: December 2, 2026
# Version: 0.2.1 (Reviewed Swiss-Prot Priority for Gene Symbol Resolution)
# Bugs and Issues: None known

# ---- SECTION: FUNCTION DEFINITION ----

#' Map Gene Symbols to UniProt IDs
#'
#' Queries the UniProt REST API to translate a vector of gene symbols or locus
#' codes into primary UniProt Accession IDs (and optionally primary gene symbols).
#'
#' @param nodeNames A character vector of gene names or locus codes.
#' @param taxId An integer representing the NCBI taxonomy ID. Defaults to 4932 (Yeast).
#' @param includeGeneSymbol Logical; if \code{TRUE}, also returns a \code{geneSymbol}
#'   column with the primary gene name (falling back to \code{nodeName}). Defaults to \code{FALSE}.
#'
#' @return A data frame containing \code{nodeName} and \code{uniprotID} (plus
#'   \code{geneSymbol} when \code{includeGeneSymbol = TRUE}).
#' @export
#'
#' @examples
#' \dontrun{
#' mapped <- mapToUniProt(c("YGL035C", "YPL248C"), taxId = 4932, includeGeneSymbol = TRUE)
#' print(mapped)
#' }
#'
#' @references
#' The UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase
#' in 2023. \emph{Nucleic Acids Research}, 51(D1), D523--D531.
#'
mapToUniProt <- function(nodeNames, taxId = 4932, includeGeneSymbol = FALSE) {
  
  if (!requireNamespace("httr", quietly = TRUE)) stop("The 'httr' package must be installed.")
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("The 'jsonlite' package must be installed.")
  
  uniqueNodes <- unique(nodeNames)
  uniprotIDs <- rep(NA_character_, length(uniqueNodes))
  geneSymbols <- uniqueNodes
  
  chromeAgent <- "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
  
  queryUniProt <- function(qString) {
    res <- tryCatch({
      httr::GET(
        "https://rest.uniprot.org/uniprotkb/search",
        query = list(
          query = qString,
          format = "json",
          fields = "accession,gene_primary",
          size = 1
        ),
        httr::user_agent(chromeAgent),
        httr::accept_json()
      )
    }, error = function(e) NULL)
    
    if (!is.null(res) && httr::status_code(res) == 200) {
      return(jsonlite::fromJSON(httr::content(res, "text", encoding = "UTF-8")))
    }
    return(NULL)
  }
  
  message(paste("Mapping", length(uniqueNodes), "identifiers via UniProt API..."))
  
  for (i in seq_along(uniqueNodes)) {
    node <- uniqueNodes[i]
    
    # 1. Query reviewed Swiss-Prot entries first to obtain canonical gene symbols
    jsonRes <- queryUniProt(paste0("(", node, ") AND (taxonomy_id:", taxId, ") AND (reviewed:true)"))
    
    # 2. Fall back to unreviewed entries if no reviewed record matches
    if (is.null(jsonRes) || is.null(jsonRes$results$primaryAccession) || length(jsonRes$results$primaryAccession) == 0) {
      jsonRes <- queryUniProt(paste0("(", node, ") AND (taxonomy_id:", taxId, ")"))
    }
    
    if (!is.null(jsonRes) && !is.null(jsonRes$results$primaryAccession) && length(jsonRes$results$primaryAccession) > 0) {
      uniprotIDs[i] <- jsonRes$results$primaryAccession[1]
      
      primarySym <- tryCatch({
        jsonRes$results$genes[[1]]$geneName$value[1]
      }, error = function(e) NULL)
      
      if (!is.null(primarySym) && !is.na(primarySym) && nzchar(primarySym)) {
        geneSymbols[i] <- as.character(primarySym)
      }
    }
    
    Sys.sleep(0.1)
  }
  
  outDf <- data.frame(nodeName = uniqueNodes, uniprotID = uniprotIDs, stringsAsFactors = FALSE)
  if (includeGeneSymbol) {
    outDf$geneSymbol <- geneSymbols
  }
  
  return(outDf)
}

# [END]