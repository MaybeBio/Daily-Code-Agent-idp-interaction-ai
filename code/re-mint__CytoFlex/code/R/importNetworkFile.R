#' Import Cytoscape Export File and Calculate Degree Centrality
#'
#' Parses an exported Cytoscape network file—either a tab/whitespace-delimited
#' Simple Interaction Format (\code{.sif}) file, a Cytoscape Edge Table
#' (\code{.csv}) containing \code{"SOURCE (interaction) TARGET"} strings, or a
#' Cytoscape Node Table (\code{.csv}) containing \code{name} and \code{Degree}
#' columns—and returns unweighted node degree centrality.
#'
#' @param filePath A character string specifying the path to a \code{.sif} or \code{.csv} file.
#'
#' @return A data frame containing two columns: \code{nodeName} (character) and
#'   \code{degreeCentrality} (integer).
#' @export
#'
#' @examples
#' tmpSif <- tempfile(fileext = ".sif")
#' writeLines(c("YKR026C\tpp\tYGL122C", "YGL122C\tpp\tYOL123W"), tmpSif)
#' nodeDegrees <- importNetworkFile(filePath = tmpSif)
#' print(nodeDegrees)
#' unlink(tmpSif)
#'
#' @references
#' Shannon, P., Markiel, A., Ozier, O., Baliga, N. S., Wang, J. T., Ramage, D.,
#' Amin, N., Schwikowski, B., & Ideker, T. (2003). Cytoscape: a software
#' environment for integrated models of biomolecular interaction networks.
#' \emph{Genome Research}, 13(11), 2498--2504.
#'
importNetworkFile <- function(filePath) {
  
  if (!is.character(filePath) || length(filePath) != 1 || !file.exists(filePath)) {
    stop("filePath must point to an existing .sif or .csv file.")
  }
  
  ext <- tolower(tools::file_ext(filePath))
  
  if (ext == "sif") {
    rawLines <- readLines(filePath, warn = FALSE)
    rawLines <- trimws(rawLines)
    rawLines <- rawLines[nzchar(rawLines)]
    
    if (length(rawLines) == 0) {
      stop("The provided .sif file is empty.")
    }
    
    sources <- character(0)
    targets <- character(0)
    
    for (line in rawLines) {
      parts <- strsplit(line, "\\s+")[[1]]
      if (length(parts) >= 3) {
        src <- parts[1]
        tgts <- parts[3:length(parts)]
        sources <- c(sources, rep(src, length(tgts)))
        targets <- c(targets, tgts)
      }
    }
    
    if (length(sources) == 0) {
      stop("No valid 'source interaction target' rows found in the .sif file.")
    }
    
    allNodes <- c(sources, targets)
    degTable <- as.data.frame(table(allNodes), stringsAsFactors = FALSE)
    colnames(degTable) <- c("nodeName", "degreeCentrality")
    degTable$degreeCentrality <- as.integer(degTable$degreeCentrality)
    return(degTable)
    
  } else if (ext == "csv") {
    df <- utils::read.csv(filePath, stringsAsFactors = FALSE, check.names = FALSE)
    
    if (nrow(df) == 0) {
      stop("The provided .csv file is empty.")
    }
    
    # Case 1: Cytoscape Node Table export (contains 'Degree' and 'name' or 'COMMON')
    if ("Degree" %in% colnames(df) && any(c("COMMON", "name") %in% colnames(df))) {
      nameCol <- if ("COMMON" %in% colnames(df) && any(nzchar(df$COMMON))) "COMMON" else "name"
      out <- data.frame(
        nodeName = as.character(df[[nameCol]]),
        degreeCentrality = as.integer(df[["Degree"]]),
        stringsAsFactors = FALSE
      )
      out <- out[!is.na(out$nodeName) & nzchar(out$nodeName), , drop = FALSE]
      return(out)
    }
    
    # Case 2: Cytoscape Edge Table export (e.g. 'name' = "YDR277C (pp) YDL194W")
    edgeCol <- intersect(c("name", "shared name"), colnames(df))[1]
    if (!is.na(edgeCol)) {
      edgeStrings <- as.character(df[[edgeCol]])
      matches <- regexec("^(\\S+)\\s+\\([^)]+\\)\\s+(\\S+)$", edgeStrings)
      parsed <- regmatches(edgeStrings, matches)
      valid <- parsed[lengths(parsed) == 3]
      
      if (length(valid) > 0) {
        sources <- vapply(valid, `[`, character(1), 2)
        targets <- vapply(valid, `[`, character(1), 3)
        allNodes <- c(sources, targets)
        degTable <- as.data.frame(table(allNodes), stringsAsFactors = FALSE)
        colnames(degTable) <- c("nodeName", "degreeCentrality")
        degTable$degreeCentrality <- as.integer(degTable$degreeCentrality)
        return(degTable)
      }
    }
    
    stop("Unrecognized Cytoscape .csv structure. Provide an Edge Table ('name' column) or Node Table ('name' and 'Degree').")
    
  } else {
    stop("Unsupported file extension. Please provide a .sif or .csv file.")
  }
}

# [END]