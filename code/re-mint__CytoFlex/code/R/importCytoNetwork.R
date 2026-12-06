# Purpose: Import network from Cytoscape and calculate degree centrality via CyREST
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 3, 2026
# Version: 2.1.0 (Dynamic Attribute Extraction)
# Bugs and Issues: None known

# ---- SECTION: FUNCTION DEFINITION ----

#' Import Cytoscape Network and Calculate Degree Centrality
#'
#' Connects to an active Cytoscape session via the CyREST API using native HTTP 
#' requests, retrieves the full Cytoscape.js network graph topology, and calculates 
#' the unweighted degree centrality for every node.
#'
#' @param nameColumn A character string specifying which Cytoscape node attribute to use for the node name. Defaults to \code{"name"}.
#'
#' @return A data frame containing two columns: \code{nodeName} (character) and \code{degreeCentrality} (integer).
#' @export
#'
#' @examples
#' \dontrun{
#' # Pull using standard locus codes (default)
#' nodeDegrees <- importCytoNetwork()
#' 
#' # Pull using standard gene symbols (Yeast Perturbation network)
#' nodeDegrees <- importCytoNetwork(nameColumn = "COMMON")
#' }
#' 
importCytoNetwork <- function(nameColumn = "name") {
  
  baseUrl <- "http://localhost:1234/v1"
  
  # 1. Ping test to ensure CyREST is running
  cytoStatus <- tryCatch({
    httr::status_code(httr::GET(paste0(baseUrl, "/version"))) == 200
  }, error = function(e) FALSE)
  
  if (!cytoStatus) {
    stop("Unable to connect to Cytoscape. Please ensure Cytoscape is open and the REST API is active.")
  }
  
  # 2. Retrieve SUIDs using explicit JSON accept headers[cite: 3]
  netListRes <- httr::GET(paste0(baseUrl, "/networks"), httr::accept_json())
  if (httr::status_code(netListRes) != 200) stop("Failed to retrieve network list.")
  
  suids <- unlist(jsonlite::fromJSON(httr::content(netListRes, "text", encoding = "UTF-8")))
  suidVector <- as.numeric(suids)
  suidVector <- suidVector[!is.na(suidVector)]
  
  if (length(suidVector) == 0) stop("No networks are currently loaded in Cytoscape.")
  
  activeSuid <- max(suidVector)
  
  # 3. Retrieve the full Cytoscape.js network graph[cite: 3]
  graphRes <- httr::GET(paste0(baseUrl, "/networks/", activeSuid), httr::accept_json())
  if (httr::status_code(graphRes) != 200) stop("Failed to retrieve network graph.")
  
  graphJson <- jsonlite::fromJSON(httr::content(graphRes, "text", encoding = "UTF-8"), simplifyVector = FALSE)
  if (!is.null(graphJson$error)) stop("Cytoscape API Error: ", graphJson$error)
  
  # 4. Extract Nodes and Map IDs to Names dynamically
  nodesList <- graphJson$elements$nodes
  if (length(nodesList) == 0) stop("The specified Cytoscape network contains no nodes.")
  
  nodeIds <- sapply(nodesList, function(n) as.character(n$data$id))
  nodeNames <- sapply(nodesList, function(n) {
    # Attempt to pull the user-specified column first
    nm <- n$data[[nameColumn]]
    # Fallback cascade to ensure no empty names[cite: 3]
    if (is.null(nm)) nm <- n$data$name
    if (is.null(nm)) nm <- n$data$`shared name`
    if (is.null(nm)) nm <- n$data$id
    as.character(nm)
  })
  masterNodes <- data.frame(id = nodeIds, nodeName = nodeNames, stringsAsFactors = FALSE)
  
  # 5. Extract Edges and Calculate Centrality[cite: 3]
  edgesList <- graphJson$elements$edges
  
  if (length(edgesList) > 0) {
    sources <- sapply(edgesList, function(e) as.character(e$data$source))
    targets <- sapply(edgesList, function(e) as.character(e$data$target))
    
    allEdgeIds <- c(sources, targets)
    allEdgeIds <- allEdgeIds[allEdgeIds != ""]
    
    degreeTable <- as.data.frame(table(allEdgeIds), stringsAsFactors = FALSE)
    colnames(degreeTable) <- c("id", "degreeCentrality")
    
    finalTable <- merge(masterNodes, degreeTable, by = "id", all.x = TRUE)
  } else {
    finalTable <- masterNodes
    finalTable$degreeCentrality <- 0
  }
  
  # 6. Clean up missing degrees for disconnected nodes[cite: 3]
  finalTable$degreeCentrality[is.na(finalTable$degreeCentrality)] <- 0
  finalTable$degreeCentrality <- as.integer(finalTable$degreeCentrality)
  
  finalOutput <- finalTable[, c("nodeName", "degreeCentrality")]
  
  return(finalOutput)
}

# [END]