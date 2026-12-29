#
# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.
#
# Find out more about building applications with Shiny here:
#
#    https://shiny.posit.co/
#

library(shiny)
library(SeqArray)
library(dplyr)

source("funciones.R", encoding = "UTF-8")

options(shiny.maxRequestSize = 2 * 1024^3)

# Define UI for application
ui <- fluidPage(
    tags$head(tags$style(css_reporte_html())),

    h2("Resistencia a insecticidas", class = "rep-app-title"),

    div(
        class = "rep-controls",
        fileInput(
            "gds", "Seleccione archivo GDS",
            accept = ".gds",
            buttonLabel = "Buscar",
            placeholder = "Ningún archivo seleccionado"
        ),
        actionButton("analizar", "Analizar", class = "btn-primary"),
        uiOutput("descarga_ui")
    ),

    uiOutput("reporte_web")
)



# Define server logic
server <- function(input, output, session) {

  resultado_final <- reactiveVal(NULL)

  # Al elegir otro archivo se limpia el reporte anterior
  observeEvent(input$gds, {
    resultado_final(NULL)
  })

  # El análisis se ejecuta solo al pulsar el botón "Analizar"
  observeEvent(input$analizar, {
    if (is.null(input$gds)) {
      showNotification("Seleccione primero un archivo .gds.", type = "warning")
      return()
    }

    resultado_final(NULL)

    tryCatch({
      withProgress(message = "Analizando archivo GDS...", value = 0.2, {
        # Se relee DataBase.csv en cada análisis por si fue editada
        base <- leer_base()
        incProgress(0.2)

        # SeqArray: seqOpen, seqSummary, seqSetFilterPos, seqGetData, seqApply y seqClose
        analisis <- analizar_gds(
          ruta_gds = input$gds$datapath,
          resistencia = base,
          nombre_archivo = input$gds$name
        )
        incProgress(0.6)
        resultado_final(analisis)
      })
    }, error = function(e) {
      showNotification(
        paste("Error al analizar el archivo:", conditionMessage(e)),
        type = "error", duration = NULL
      )
    })
  })

  # Botón de descarga: aparece cuando hay resultados
  output$descarga_ui <- renderUI({
    if (is.null(resultado_final())) return(NULL)
    downloadButton("reporte", "Descargar reporte (PDF)", class = "btn-success")
  })

  # Reporte web con el mismo contenido y diseño que el PDF
  output$reporte_web <- renderUI({
    if (is.null(resultado_final())) {
      return(div(
        class = "rep-empty",
        "Seleccione un archivo .gds y haga clic en «Analizar» para generar el reporte."
      ))
    }
    generar_html_reporte(resultado_final())
  })

  output$reporte <- downloadHandler(
    filename = function() {
      req(resultado_final())
      base <- sub("\\.gds$", "", basename(resultado_final()$archivo), ignore.case = TRUE)
      base <- gsub("[^A-Za-z0-9._-]", "_", base)
      paste0("Reporte_resistencia_", base, "_", format(Sys.Date(), "%Y%m%d"), ".pdf")
    },
    content = function(file) {
      req(resultado_final())
      generar_reporte_pdf(file, resultado_final())
    },
    contentType = "application/pdf"
  )


}

# Run the application
shinyApp(ui = ui, server = server)
