# Purpose: Interactive Shiny application for CytoFlex structural network exploration
# Author: Babak Eric Jadidzadeh Comillas
# Date: December 2, 2026
# Version: 0.3.1
# Bugs and Issues: None known
# Adapted from Shiny layout and reactive patterns:
# Posit Software, PBC. (2024). Shiny Basics. https://shiny.posit.co/r/getstarted/shiny-basics/lesson1/

library(shiny)
library(ggplot2)
library(CytoFlex)

ui <- fluidPage(
  titlePanel("CytoFlex: Network Connectivity & Structural Flexibility Explorer"),
  
  sidebarLayout(
    sidebarPanel(
      tags$p(
        "Explore the relationship between protein network degree centrality and ",
        "backbone dihedral circular variance using the bundled demo dataset or by ",
        "uploading a Cytoscape network export to fetch live AlphaFold structures."
      ),
      tags$p(
        tags$b("Accepted upload formats: "),
        "A Cytoscape ", tags$code(".sif"), " edge list (tab/space-separated ",
        tags$code("source interaction target"), " rows) or a Cytoscape ",
        tags$code(".csv"), " Edge Table / Node Table export."
      ),
      radioButtons(
        inputId = "dataSource",
        label = "Select data source:",
        choices = c(
          "Bundled demo data (cytoNodeData)" = "demo",
          "Upload Cytoscape export (.sif or .csv)" = "upload"
        ),
        selected = "demo"
      ),
      conditionalPanel(
        condition = "input.dataSource == 'upload'",
        fileInput(
          inputId = "networkFile",
          label = "Upload .sif or .csv file:",
          accept = c(".sif", ".csv", "text/csv", "text/plain")
        ),
        numericInput(
          inputId = "taxId",
          label = "NCBI Taxonomy ID (4932 = Yeast, 3702 = Arabidopsis):",
          value = 4932,
          min = 1,
          step = 1
        ),
        selectInput(
          inputId = "angleType",
          label = "Backbone dihedral angle:",
          choices = c("Phi (phi)" = "phi", "Psi (psi)" = "psi"),
          selected = "phi"
        )
      ),
      sliderInput(
        inputId = "minDegree",
        label = "Minimum degree centrality filter:",
        min = 1,
        max = 15,
        value = 5,
        step = 1
      ),
      actionButton(inputId = "runBtn", label = "Run Analysis", class = "btn-primary"),
      hr(),
      tags$small(
        "Demo data: bundled data(cytoNodeData). ",
        "See ?importNetworkFile and ?getDihedralAngles for methodology details."
      )
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel(
          title = "Polar Plot",
          br(),
          plotOutput(outputId = "flexPlot", height = "600px")
        ),
        tabPanel(
          title = "Correlation Summary",
          br(),
          verbatimTextOutput(outputId = "corSummary")
        ),
        tabPanel(
          title = "Data Table",
          br(),
          tableOutput(outputId = "dataPreview")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  
  analysisData <- eventReactive(input$runBtn, {
    if (input$dataSource == "demo") {
      env <- new.env(parent = emptyenv())
      utils::data("cytoNodeData", package = "CytoFlex", envir = env)
      df <- env$cytoNodeData
      df <- df[!is.na(df$degreeCentrality) & !is.na(df$circularVariance), , drop = FALSE]
      df <- df[df$degreeCentrality >= input$minDegree, , drop = FALSE]
      validate(need(nrow(df) > 0, "No demo nodes meet the minimum degree centrality filter."))
      return(df[order(-df$degreeCentrality), , drop = FALSE])
    }
    
    req(input$networkFile)
    tempPath <- file.path(tempdir(), input$networkFile$name)
    file.copy(input$networkFile$datapath, tempPath, overwrite = TRUE)
    
    netData <- tryCatch(
      CytoFlex::importNetworkFile(filePath = tempPath),
      error = function(e) {
        validate(need(FALSE, paste("File parsing error:", e$message)))
      }
    )
    
    filteredNet <- netData[netData$degreeCentrality >= input$minDegree, , drop = FALSE]
    validate(need(nrow(filteredNet) > 0, "No nodes in the uploaded file meet the minimum degree filter."))
    
    withProgress(message = "Running CytoFlex structural pipeline...", value = 0, {
      incProgress(0.2, detail = paste("Mapping", nrow(filteredNet), "nodes via UniProt API..."))
      idMap <- CytoFlex::mapToUniProt(
        nodeNames = filteredNet$nodeName,
        taxId = input$taxId,
        includeGeneSymbol = TRUE
      )
      merged <- merge(filteredNet, idMap, by = "nodeName", all.x = TRUE)
      if ("geneSymbol" %in% colnames(merged)) {
        merged$nodeName <- merged$geneSymbol
      }
      merged$circularVariance <- NA_real_
      
      nNodes <- nrow(merged)
      for (i in seq_len(nNodes)) {
        uid <- merged$uniprotID[i]
        incProgress(
          0.7 / max(1, nNodes),
          detail = paste0("Fetching AlphaFold structure (", i, "/", nNodes, "): ", merged$nodeName[i])
        )
        if (!is.na(uid)) {
          angles <- tryCatch(
            CytoFlex::getDihedralAngles(
              proteinId = uid,
              source = "AlphaFold",
              angleType = input$angleType
            ),
            error = function(e) NULL
          )
          if (!is.null(angles)) {
            merged$circularVariance[i] <- CytoFlex::calcDihedralVariance(angleVector = angles, naRm = TRUE)
          }
        }
      }
      
      incProgress(0.1, detail = "Finalizing results...")
      cleaned <- merged[
        !is.na(merged$circularVariance),
        c("nodeName", "uniprotID", "degreeCentrality", "circularVariance"),
        drop = FALSE
      ]
      validate(need(nrow(cleaned) > 0, "No valid AlphaFold structures were retrieved for the selected nodes."))
      cleaned[order(-cleaned$degreeCentrality), , drop = FALSE]
    })
  }, ignoreNULL = FALSE)
  
  output$flexPlot <- renderPlot({
    df <- analysisData()
    CytoFlex::plotFlexibilityNetwork(inputData = df)
  })
  
  output$corSummary <- renderPrint({
    df <- analysisData()
    cat("Data source:", ifelse(input$dataSource == "demo", "Bundled cytoNodeData", input$networkFile$name), "\n")
    cat("Nodes analyzed:", nrow(df), "\n")
    if (input$dataSource == "upload") {
      cat("Dihedral angle analyzed:", input$angleType, "\n")
    }
    if (nrow(df) >= 2 && length(unique(df$circularVariance)) > 1) {
      corVal <- CytoFlex::correlateFlexDegree(
        flexScores = df$circularVariance,
        degreeScores = df$degreeCentrality
      )
      cat("Johnson-Wehrly circular-linear correlation:", round(corVal, 4), "\n")
    } else {
      cat("Not enough distinct observations to compute circular-linear correlation.\n")
    }
  })
  
  output$dataPreview <- renderTable({
    analysisData()
  })
}

shinyApp(ui = ui, server = server)