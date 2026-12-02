
# load libraries
library(shiny)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(DT)


# DCDM GROUP 4 - IMPC GENE EXPLORER

# Load the dataset
impc_data <- read.csv("impc_pvalues.csv")

cluster_matrix <- as.matrix(
  read.csv(
    "gene_clustering_matrix_13genes.csv",
    row.names = 1,
    check.names = FALSE
  )
)

# Load all gene clustering profiles for Plot 3
all_gene_profiles <- read.csv(
  "all_gene_clustering_profiles.csv",
  stringsAsFactors = FALSE
)

# Load collaborator genes: phenotype tests and mouse lines (both exported from the HPC)
mouse_plot_data <- read.delim(
  "collaborator_tests.tsv",
  stringsAsFactors = FALSE
)

mouse_plot_data$p_value <- suppressWarnings(
  as.numeric(mouse_plot_data$p_value)
)

# Tests are stored per gene, not per mouse line
mouse_plot_data$mouse_line <- mouse_plot_data$gene_symbol

mouse_lines <- read.delim(
  "collaborator_mouse_lines.tsv",
  na.strings = c("NA", "NULL")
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
        "This lollipop plot displays up to 20 unique phenotypes with the ",
        "smallest recorded p-values for the selected gene. ",
        "Where multiple records exist for the same phenotype, ",
        "the smallest p-value is displayed. ",
        "Blue dots indicate statistically significant associations (p < 0.05), ",
        "while grey dots indicate non-significant associations (p >= 0.05). ",
        "The red dashed line marks p = 0.05. ",
        "Scores are capped at -log10(p) = 6 for readability. ",
        "Higher scores indicate stronger statistical evidence, not larger biological effects."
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
        "This horizontal dot plot displays up to 20 unique knockout genes ",
        "with the smallest recorded p-values for the selected phenotype. ",
        "Where multiple records exist for one gene, the smallest p-value is used. ",
        "Blue dots indicate p-values below 0.05, while grey dots indicate ",
        "p-values of 0.05 or above. ",
        "The red dashed line marks p = 0.05. ",
        "Displayed -log10(p) scores are capped at 6 for readability. ",
        "Higher scores indicate stronger statistical evidence, not larger biological effects."
      )
    ),
    
    # TAB 3: GENE CLUSTERING
    tabPanel(
      "Gene Clustering",
      
      h3("K-means Clustering of Knockout Genes"),
      
      p(
        "Exploratory K-means clustering based on phenotype ",
        "statistical scores. Genes are displayed using ",
        "principal component analysis (PCA)."
      ),
      
      # Choose which clustering analysis to display
      selectInput(
        inputId = "clustering_dataset",
        label = "Choose clustering analysis:",
        choices = c(
          "All genes (2,848) — Overall association profiles" = "all",
          "Shared phenotypes (13 genes) — Direct comparison" = "shared"
        ),
        selected = "all"
      ),
      
      sliderInput(
        inputId = "cluster_k",
        label = "Number of clusters (K):",
        min = 2,
        max = 6,
        value = 2,
        step = 1,
        width = "320px"
      ),
      
      plotOutput("cluster_plot", height = "650px"),
      
      uiOutput("clustering_explanation")
    ),
    
    # TAB 4: COLLABORATOR GENES
    tabPanel(
      "Collaborator Genes",
      
      h3("All Tested Phenotypes for the Collaborator's Genes"),
      
      p("Select a knockout gene to view all its tested phenotypes."),
      
      selectInput(
        inputId = "mouse_line",
        label = "Select a knockout gene:",
        choices = sort(unique(mouse_plot_data$mouse_line)),
        selected = "Pcsk4",
        width = "300px"
      ),
      
      div(
        style = "height: 600px; overflow-y: auto; overflow-x: hidden; border: 1px solid #e5e5e5; padding: 10px;",
        uiOutput("mouse_plot_container")
      ),
      
      h4("Mouse lines available for this gene"),
      tableOutput("mouse_lines_table"),
      
      p(
        "This plot displays the statistical association scores for all ",
        "phenotypes tested for the selected knockout gene. ",
        "Blue bars indicate p-values below 0.05, while grey bars ",
        "indicate p-values of 0.05 or above. ",
        "The red dashed line marks the significance threshold. ",
        "Tests are recorded per gene in the database, so the mouse lines ",
        "above are not matched to individual p-values."
      )
    ),
    
    # TAB 5: DATA TABLE
    tabPanel(
      "Data Table",
      
      h3("P-values for the Collaborator's Genes"),
      
      selectInput(
        inputId = "table_gene",
        label = "Select a knockout gene:",
        choices = sort(unique(mouse_plot_data$gene_symbol)),
        selected = "Pcsk4",
        width = "300px"
      ),
      
      DTOutput("gene_table"),
      
      p("Each row is one tested phenotype, using the smallest p-value where there are several. Rows with p < 0.05 are highlighted.")
    )

    
  )  # Close tabsetPanel
)    # Close fluidPage

# SERVER

server <- function(input, output) {
  # Dynamic explanation for Plot 3
  output$clustering_explanation <- renderUI({
    
    if (input$clustering_dataset == "all") {
      
      p(
        "This analysis groups all 2,848 genes using four summary measures ",
        "of their phenotype association scores: mean, median, maximum ",
        "and proportion of significant results. PCA visualises the clusters ",
        "in two dimensions, while diamonds indicate cluster centres. ",
        "K = 2 gave the highest average silhouette score (0.514) among ",
        "the values tested, although users can explore other values ",
        "using the slider. These clusters reflect overall statistical ",
        "association patterns rather than the same specific phenotypes."
      )
      
    } else {
      
      p(
        "This analysis compares 13 genes measured for the same three ",
        "phenotypes: pre-pulse inhibition, glucose and whole arena ",
        "average speed. K-means groups genes based on similarities ",
        "in their statistical scores, while PCA visualises the clusters ",
        "in two dimensions. Diamonds indicate cluster centres. ",
        "K = 2 gave the highest average silhouette score (0.476) ",
        "among the values tested, but other values can be explored ",
        "using the slider."
      )
      
    }
    
  })
  
  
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
    
    # Convert p-values to scores and cap at 6
    scores <- -log10(pmax(gene_data$p_value, 1e-300))
    display_scores <- pmin(scores, 6)
    
    # Prepare data for the lollipop chart
    gene_data$score <- display_scores
    
    gene_data$significance <- ifelse(
      gene_data$p_value < 0.05,
      "Significant (p < 0.05)",
      "Not significant (p >= 0.05)"
    )
    
    # Order phenotypes by statistical score
    gene_data$parameter_name <- factor(
      gene_data$parameter_name,
      levels = rev(gene_data$parameter_name)
    )
    
    # Create the horizontal lollipop chart
    ggplot(
      gene_data,
      aes(x = score, y = parameter_name)
    ) +
      geom_segment(
        aes(x = 0, xend = score, yend = parameter_name),
        colour = "grey75",
        linewidth = 0.7
      ) +
      geom_point(
        aes(colour = significance),
        size = 3
      ) +
      geom_vline(
        xintercept = -log10(0.05),
        colour = "red",
        linetype = "dashed",
        linewidth = 0.7
      ) +
      scale_colour_manual(
        values = c(
          "Significant (p < 0.05)" = "steelblue",
          "Not significant (p >= 0.05)" = "grey50"
        )
      ) +
      scale_x_continuous(
        limits = c(0, 6.5),
        breaks = 0:6
      ) +
      labs(
        title = paste("Phenotype Associations for", input$gene),
        x = expression(-log[10](p)),
        y = NULL,
        colour = "Statistical significance"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom"
      )
  })
  
  
  
  # PLOT 2: PHENOTYPE EXPLORER
  output$phenotype_plot <- renderPlot({
    
    phenotype_data <- impc_data[
      impc_data$parameter_name == input$phenotype &
        !is.na(impc_data$p_value),
    ]
    
    req(nrow(phenotype_data) > 0)
    
    # Keep the smallest p-value for each knockout gene
    phenotype_data <- aggregate(
      p_value ~ gene_symbol,
      data = phenotype_data,
      FUN = min
    )
    
    # Sort genes by p-value
    phenotype_data <- phenotype_data[
      order(phenotype_data$p_value),
    ]
    
    # Display the top 20 unique genes
    phenotype_data <- head(phenotype_data, 20)
    
    # Calculate statistical scores and cap at 6
    scores <- -log10(pmax(phenotype_data$p_value, 1e-300))
    display_scores <- pmin(scores, 6)
    
    # Prepare data for the lollipop chart
    phenotype_data$score <- display_scores
    
    phenotype_data$significance <- ifelse(
      phenotype_data$p_value < 0.05,
      "Significant (p < 0.05)",
      "Not significant (p >= 0.05)"
    )
    
    # Keep genes ordered by their statistical scores
    phenotype_data$gene_symbol <- factor(
      phenotype_data$gene_symbol,
      levels = rev(unique(phenotype_data$gene_symbol))
    )
    
    # Create the horizontal dot plot
    ggplot(
      phenotype_data,
      aes(x = score, y = gene_symbol)
    ) +
      geom_point(
        aes(colour = significance),
        size = 3.5
      ) +
      geom_vline(
        xintercept = -log10(0.05),
        colour = "red",
        linetype = "dashed",
        linewidth = 0.7
      ) +
      scale_colour_manual(
        values = c(
          "Significant (p < 0.05)" = "steelblue",
          "Not significant (p >= 0.05)" = "grey50"
        )
      ) +
      scale_x_continuous(
        limits = c(0, 6.5),
        breaks = 0:6
      ) +
      labs(
        title = paste("Knockout Gene Associations for", input$phenotype),
        x = expression(-log[10](p)),
        y = NULL,
        colour = "Statistical significance"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", size = 16),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom"
      )
  })
  
  
  # PLOT 3: INTERACTIVE GENE CLUSTERING
  output$cluster_plot <- renderPlot({
    
    
    # Select the clustering dataset
    point_size <- if (input$clustering_dataset == "all") 1.8 else 5
    point_alpha <- if (input$clustering_dataset == "all") 0.5 else 0.9
    
    if (input$clustering_dataset == "all") {
      
      cluster_features <- all_gene_profiles %>%
        dplyr::select(
          mean_score,
          median_score,
          max_score,
          proportion_significant
        ) %>%
        as.matrix()
      
      cluster_data <- scale(cluster_features)
      gene_names <- all_gene_profiles$gene_symbol
      subtitle_text <- "2,848 genes | 4 statistical association features"
      
    } else {
      
      cluster_data <- cluster_matrix
      gene_names <- rownames(cluster_matrix)
      subtitle_text <- "13 genes | 3 shared phenotypes"
      
    }
    
    # Perform K-means clustering
    set.seed(123)
    
    km <- kmeans(
      cluster_data,
      centers = input$cluster_k,
      nstart = 50
    )
    
    # Perform PCA
    pca <- prcomp(
      cluster_data,
      center = TRUE,
      scale. = FALSE
    )
    
    variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
    
    # Prepare plotting data
    plot_data <- data.frame(
      Gene = gene_names,
      PC1 = pca$x[, 1],
      PC2 = pca$x[, 2],
      Cluster = factor(km$cluster)
    )
    
    cluster_sizes <- table(plot_data$Cluster)
    
    # Calculate cluster centres
    centres <- aggregate(
      cbind(PC1, PC2) ~ Cluster,
      data = plot_data,
      FUN = mean
    )
    
    # Create plot
    p <- ggplot(
      plot_data,
      aes(x = PC1, y = PC2, colour = Cluster)
    ) +
      geom_hline(
        yintercept = 0,
        colour = "grey85"
      ) +
      geom_vline(
        xintercept = 0,
        colour = "grey85"
      ) +
      geom_point(
        size = point_size,
        alpha = point_alpha
      ) +
      geom_point(
        data = centres,
        shape = 23,
        size = 6,
        fill = "white",
        stroke = 1.5,
        show.legend = FALSE
      ) +
      scale_colour_manual(
        values = c(
          "1" = "#D85A9B",  # Pink
          "2" = "#159A9C",  # Teal
          "3" = "#8B75C9",  # Purple
          "4" = "#E8A44C",  # Orange
          "5" = "#5887C7",  # Blue
          "6" = "#79A86D"   # Green
        ),
        labels = paste0(
          "Cluster ", names(cluster_sizes),
          " (n = ", as.integer(cluster_sizes), ")"
        )
      ) +
      labs(
        title = "Phenotype-Based Clustering of Knockout Genes",
        subtitle = subtitle_text,
        x = paste0(
          "Principal Component 1 (",
          round(variance[1], 1),
          "%)"
        ),
        y = paste0(
          "Principal Component 2 (",
          round(variance[2], 1),
          "%)"
        ),
        colour = NULL,
        caption = if (input$clustering_dataset == "all") {
          "Clusters represent overall statistical association profiles. Diamonds indicate cluster centres."
        } else {
          "Clusters represent shared-phenotype scores. Diamonds indicate cluster centres."
        }
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", size = 17),
        plot.subtitle = element_text(colour = "grey40"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        axis.title = element_text(face = "bold")
      )
    
    # Label genes only in the 13 gene view
    if (input$clustering_dataset == "shared") {
      
      p <- p +
        ggrepel::geom_text_repel(
          aes(label = Gene),
          size = 4,
          fontface = "bold",
          max.overlaps = Inf,
          seed = 123,
          show.legend = FALSE
        )
      
    }
    
    print(p)
    
  })
  
  
  # PLOT 4: KNOCKOUT MOUSE-LINE PHENOTYPES
  # Adjust Plot 4 height based on the number of phenotypes
  output$mouse_plot_container <- renderUI({
    
    req(input$mouse_line)
    
    n <- mouse_plot_data %>%
      dplyr::filter(mouse_line == input$mouse_line) %>%
      dplyr::pull(parameter_name) %>%
      unique() %>%
      length()
    
    plot_height <- max(500, n * 24 + 150)
    
    plotOutput(
      "all_phenotypes_plot",
      height = paste0(plot_height, "px"),
      width = "100%"
    )
    
  })
  
  
  output$all_phenotypes_plot <- renderPlot({
    req(input$mouse_line)
    
    # Select records for the chosen knockout mouse line
    all_data <- mouse_plot_data %>%
      dplyr::filter(
        mouse_line == input$mouse_line,
        !is.na(parameter_name),
        !is.na(p_value),
        p_value >= 0,
        p_value <= 1
      ) %>%
      dplyr::group_by(parameter_name) %>%
      dplyr::summarise(
        p_value = min(p_value),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        score = pmin(-log10(pmax(p_value, 1e-300)), 6),
        significance = ifelse(
          p_value < 0.05,
          "Significant (p < 0.05)",
          "Not significant"
        )
      ) %>%
      dplyr::arrange(score)
    
    req(nrow(all_data) > 0)
    
    # Plot all tested phenotypes
    ggplot(
      all_data,
      aes(
        x = score,
        y = reorder(parameter_name, score),
        fill = significance
      )
    ) +
      geom_col(width = 0.7) +
      geom_vline(
        xintercept = -log10(0.05),
        colour = "#D94F4F",
        linetype = "dashed",
        linewidth = 0.8
      ) +
      scale_fill_manual(
        values = c(
          "Significant (p < 0.05)" = "#2878B5",
          "Not significant" = "#B8BEC7"
        )
      ) +
      scale_x_continuous(limits = c(0, 6.3)) +
      labs(
        title = "Phenotype Scores for the Selected Knockout Gene",
        subtitle = paste(nrow(all_data), "distinct tested phenotypes"),
        x = expression(-log[10](p)),
        y = NULL,
        fill = NULL
      ) +
      theme_minimal(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        axis.text.y = element_text(size = 8)
      )
    
  })


# MOUSE LINES TABLE (Tab 4)
output$mouse_lines_table <- renderTable({
  req(input$mouse_line)
  mouse_lines[mouse_lines$gene_symbol == input$mouse_line, ]
})


# PLOT 5: DATA TABLE
output$gene_table <- renderDT({
  req(input$table_gene)
  
  table_data <- mouse_plot_data %>%
    dplyr::filter(
      gene_symbol == input$table_gene,
      !is.na(parameter_name),
      !is.na(p_value)
    ) %>%
    dplyr::group_by(parameter_name) %>%
    dplyr::summarise(p_value = min(p_value), .groups = "drop") %>%
    dplyr::mutate(
      score = round(pmin(-log10(pmax(p_value, 1e-300)), 6), 2),
      p_value = signif(p_value, 3)
    ) %>%
    dplyr::arrange(p_value)
  
  names(table_data) <- c("Phenotype", "p-value", "Score")
  
  datatable(table_data, rownames = FALSE, options = list(pageLength = 10)) %>%
    formatStyle(
      "p-value", target = "row",
      backgroundColor = styleInterval(0.05, c("#E6F1FB", "white"))
    )
  })
 }
  

# LAUNCH DASHBOARD
shinyApp(ui = ui, server = server)
