# Purpose: Fetch protein structures with caching and rate-limit handling
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 3, 2026
# Version: 0.3.0 (Local Caching & HTTP 429 Retry Logic)
# Bugs and Issues: None known

# ---- SECTION: FUNCTION DEFINITION ----

#' Get Dihedral Angles from PDB or AlphaFold (Cached)
#'
#' Downloads a protein structure from the RCSB PDB or AlphaFold database 
#' and calculates backbone dihedral angles. Implements local caching to 
#' prevent EBI rate-limiting (HTTP 429).
#'
#' @param proteinId A character string representing the PDB ID or UniProt ID.
#' @param source A character string: \code{"PDB"} or \code{"AlphaFold"}.
#' @param angleType A character string: \code{"phi"} or \code{"psi"}.
#'
#' @return A numeric vector of the requested dihedral angles in degrees.
#' @export
#'
getDihedralAngles <- function(proteinId, source = "AlphaFold", angleType = "phi") {
  
  if (!requireNamespace("bio3d", quietly = TRUE)) stop("The 'bio3d' package must be installed.")
  if (!requireNamespace("httr", quietly = TRUE)) stop("The 'httr' package must be installed.")
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("The 'jsonlite' package must be installed.")
  
  source <- toupper(source)
  angleType <- tolower(angleType)
  
  if (!(angleType %in% c("phi", "psi"))) stop("angleType must be 'phi' or 'psi'.")
  
  pdbData <- NULL
  chrome_agent <- "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
  
  if (source == "PDB") {
    pdbData <- tryCatch({
      suppressWarnings(suppressMessages(bio3d::read.pdb(proteinId)))
    }, error = function(e) NULL)
    
  } else if (source == "ALPHAFOLD") {
    
    # Define a persistent local cache directory within the package or user space
    cacheDir <- file.path(tempdir(), "CytoFlex_AlphaFold_Cache")
    if (!dir.exists(cacheDir)) dir.create(cacheDir, recursive = TRUE)
    
    cachedPdb <- file.path(cacheDir, paste0(proteinId, ".pdb"))
    
    # 1. CACHE CHECK: If we already downloaded this file in a previous run, use it instantly!
    if (file.exists(cachedPdb) && file.size(cachedPdb) > 0) {
      pdbData <- tryCatch({
        suppressWarnings(suppressMessages(bio3d::read.pdb(cachedPdb)))
      }, error = function(e) NULL)
    }
    
    # 2. If not cached, fetch via API with Retry Logic for 429 errors
    if (is.null(pdbData)) {
      apiUrl <- paste0("https://alphafold.ebi.ac.uk/api/prediction/", proteinId)
      
      apiRes <- NULL
      attempts <- 0
      max_attempts <- 3
      
      while(attempts < max_attempts && is.null(apiRes)) {
        attempts <- attempts + 1
        res <- tryCatch({
          httr::GET(apiUrl, httr::user_agent(chrome_agent))
        }, error = function(e) NULL)
        
        if (!is.null(res)) {
          status <- httr::status_code(res)
          if (status == 200) {
            apiRes <- jsonlite::fromJSON(httr::content(res, "text", encoding = "UTF-8"))
          } else if (status == 429) {
            # Exponential backoff if rate-limited
            Sys.sleep(2 * attempts)
          } else {
            break
          }
        }
        Sys.sleep(0.2)
      }
      
      if (is.null(apiRes) || length(apiRes) == 0 || is.null(apiRes$pdbUrl)) {
        stop(paste("UniProt ID", proteinId, "was not found or API rate-limit exceeded."))
      }
      
      fetchTarget <- apiRes$pdbUrl[1]
      
      # Download and save directly to cache
      dlRes <- tryCatch({
        httr::GET(fetchTarget, 
                  httr::user_agent(chrome_agent), 
                  httr::write_disk(cachedPdb, overwrite = TRUE))
      }, error = function(e) NULL)
      
      if (!is.null(dlRes) && httr::status_code(dlRes) == 200) {
        pdbData <- tryCatch({
          suppressWarnings(suppressMessages(bio3d::read.pdb(cachedPdb)))
        }, error = function(e) NULL)
      } else {
        statusCode <- if (!is.null(dlRes)) httr::status_code(dlRes) else "Timeout/SSL Error"
        stop(paste("AlphaFold download failed. HTTP Status:", statusCode))
      }
    }
    
  } else {
    stop("source must be either 'PDB' or 'AlphaFold'.")
  }
  
  if (is.null(pdbData)) stop(paste("Failed to parse structure for ID:", proteinId))
  
  torsions <- tryCatch({
    suppressWarnings(bio3d::torsion.pdb(pdbData))
  }, error = function(e) stop("Failed to calculate torsion angles."))
  
  angles <- if (angleType == "phi") torsions$phi else torsions$psi
  
  return(as.numeric(angles))
}

# [END]