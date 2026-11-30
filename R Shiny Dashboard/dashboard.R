
library(shiny)


# DCDM GROUP 4 - IMPC GENE EXPLORER


# Load the datasets
impc_data <- read.csv("impc_pvalues.csv")

cluster_matrix <- as.matrix(
  read.csv(
    "gene_clustering_matrix.csv",
    row.names = 1,
    check.names = FALSE
  )
)

# USER INTERFACE


ui <- fluidPage(

  titlePanel("DCDM Group 4 - IMPC Gene Explorer"),

  tabsetPanel(

    # TAB 1: GENE EXPLORER
    tabPanel(
      "Gene Explorer",

      h3("Phenotype Associations for a Selected Gene"),
      p("Select a gene to explore its associated phenotypes."),

      selectInput(
        "gene",
        "Select a gene:",
        choices = sort(unique(impc_data$gene_symbol))
      ),

      textOutput("selected_gene"),

      plotOutput("gene_plot", height = "600px"),

      p(
        "This graph shows up to 20 unique phenotypes with the smallest recorded ",
        "p-values for the selected gene. Where multiple records exist for the same ",
        "phenotype, the smallest p-value is used for display. ",
        "Blue bars indicate p-values below 0.05, while grey bars indicate ",
        "p-values of 0.05 or above. The red dashed line marks p = 0.05. ",
        "Bar heights are capped at -log10(p-value) = 10 for readability. ",
        "Higher bars indicate stronger statistical evidence, not larger biological effects."
      )
    ),

    # TAB 2: PHENOTYPE EXPLORER
    tabPanel(
      "Phenotype Explorer",

      h3("Knockout Genes for a Selected Phenotype"),
      p("Select a phenotype to explore associated knockout genes."),

      selectInput(
        "phenotype",
        "Select a phenotype:",
        choices = sort(unique(impc_data$parameter_name))
      ),

      plotOutput("phenotype_plot", height = "600px"),

      p(
        "The graph displays up to 20 records with the smallest ",
        "p-values for the selected phenotype. ",
        "Blue bars indicate p-values below 0.05, and grey bars ",
        "indicate p-values of 0.05 or above. ",
        "The red dashed line marks p = 0.05. ",
        "These results show statistical evidence, not effect size."
      )
    ),

    # TAB 3: GENE CLUSTERING
    tabPanel(
      "Gene Clustering",

      h3("Clustering of Knockout Genes"),

      p(
        "Heatmap showing statistical association patterns ",
        "across six selected phenotypes."
      ),

      plotOutput("cluster_plot", height = "700px"),

      p(
        "Lighter colours indicate lower -log10(p-values), ",
        "while darker colours indicate higher -log10(p-values). ",
        "Values above 5 are capped at 5 for display and clustering. ",
        "This exploratory analysis includes five genes with ",
        "complete data across six phenotypes. ",
        "Clustering reflects patterns of statistical association, ",
        "not phenotype effect sizes."
      )
    )

  )
)

# SERVER


server <- function(input, output) {


  # PLOT 1: GENE EXPLORER


  output$selected_gene <- renderText({
    paste("Selected gene:", input$gene)
  })


  output$gene_plot <- renderPlot({

    # Get records for the selected gene
    gene_data <- impc_data[
      impc_data$gene_symbol == input$gene &
        !is.na(impc_data$p_value) &
        !is.na(impc_data$parameter_name),
    ]

    req(nrow(gene_data) > 0)

    # Keep the smallest p-value for each unique phenotype
    gene_data <- aggregate(
      p_value ~ parameter_name,
      data = gene_data,
      FUN = min
    )

    # Sort from smallest to largest p-value
    gene_data <- gene_data[
      order(gene_data$p_value),
    ]

    # Display up to 20 unique phenotypes
    gene_data <- head(gene_data, 20)

    # Convert p-values to scores and cap at 10
    scores <- -log10(pmax(gene_data$p_value, 1e-300))
    display_scores <- pmin(scores, 10)

    # Make space for long phenotype names
    par(mar = c(5, 12, 4, 2))

    # Horizontal bar chart
    barplot(
      rev(display_scores),
      names.arg = rev(gene_data$parameter_name),
      horiz = TRUE,
      las = 1,
      cex.names = 0.7,
      col = ifelse(
        rev(gene_data$p_value) < 0.05,
        "steelblue",
        "grey70"
      ),
      main = paste("Top 20 Phenotypes for", input$gene),
      xlab = "-log10(p-value), capped at 10",
      xlim = c(0, 11)
    )

    # Significance threshold
    abline(v = -log10(0.05), col = "red", lty = 2)

  })



  # PLOT 2: PHENOTYPE EXPLORER

  output$phenotype_plot <- renderPlot({

    phenotype_data <- impc_data[
      impc_data$parameter_name == input$phenotype &
        !is.na(impc_data$p_value),
    ]

    req(nrow(phenotype_data) > 0)

    # Sort by p-value, smallest first
    phenotype_data <- phenotype_data[
      order(phenotype_data$p_value),
    ]

    # Keep up to 20 records
    phenotype_data <- head(phenotype_data, 20)

    barplot(
      -log10(pmax(phenotype_data$p_value, 1e-300)),
      names.arg = phenotype_data$gene_symbol,
      las = 2,
      cex.names = 0.7,
      col = ifelse(
        phenotype_data$p_value < 0.05,
        "steelblue",
        "grey70"
      ),
      main = paste("Knockout genes for", input$phenotype),
      ylab = "-log10(p-value)"
    )

    # Red dashed significance threshold
    abline(h = -log10(0.05), col = "red", lty = 2)

  })

  # PLOT 3: GENE CLUSTERING


  output$cluster_plot <- renderPlot({

    # Cap high scores for clearer visualisation
    display_matrix <- pmin(cluster_matrix, 5)

    heatmap(
      display_matrix,
      Rowv = TRUE,
      Colv = NA,
      scale = "none",
      margins = c(12, 6),
      cexCol = 0.7,
      cexRow = 1,
      main = "Clustering of Knockout Genes",
      xlab = "Phenotypes",
      ylab = "Genes"
    )

  })

}

# LAUNCH DASHBOARD

shinyApp(ui = ui, server = server)
