# Load packages
library(shiny)
library(bslib)
library(rtracklayer)
library(ggplot2)
library(ggtranscript)
library(dplyr)
library(DT)

# Set Working Directory
setwd("C:/Users/anemani/Desktop/Fall2025")

# Load data
load('ESPRESSO_assemblyGTF_classification.RData')
dte <- read.csv("Placenta_DTE.csv")
deg <- read.csv("Placenta_DEG.csv")


class_out <- class[,c('isoform','strand','length','exons',
                      'structural_category','subcategory','coding',
                      'predicted_NMD','dist_to_CAGE_peak','dist_to_polyA_site',
                      'polyA_motif_found')]
colnames(class_out) <- c('Isoform','Strand','Length','Number of exons','Structural category',
                         'Subcategory','Coding','Predicted NMD','Distance to CAGE peak',
                         'Distance to polyA site','PolyA motif found')

# UI
ui <- page_sidebar(
  title = "Transcript Visualization",
  sidebar = sidebar(
    selectizeInput(
      inputId = "gene_input",
      label = "Select or Enter Gene:",
      choices = NULL,
      options = list(
        placeholder = "Type to search HGNC symbol or Ensembl ID",
        maxOptions = 50,
        create = TRUE
      )
    ),
    actionButton(
      inputId = "plot_button",
      label = "Plot Transcripts",
      class = "btn-primary",
      width = "100%"
    ),
    hr(),
    checkboxInput(
      inputId = "show_table",
      label = "Show annotation table",
      value = FALSE
    ),
    hr(),
    checkboxInput(
      inputId = "show_effect_plot",
      label = "Show transcript-level effect plot",
      value = FALSE
    ),
    hr(),
    helpText("Start typing to see suggestions. Select an HGNC symbol or Ensembl gene ID."),
    uiOutput("gene_info")
  ),
  card(
    card_header("Transcript Structure"),
    plotOutput("transcript_plot", height = "600px"),
    plotOutput("effect_plot", height = "600px")
  ),
  uiOutput("table_card")
)

# Server
server <- function(input, output, session) {
  
  # Populate gene choices for autocomplete
  observe({
    # Get unique HGNC symbols and Ensembl IDs
    hgnc_symbols <- unique(class$hgnc_symbol[!is.na(class$hgnc_symbol) & class$hgnc_symbol != ""])
    ensembl_ids <- unique(class$associated_gene)
    
    # Remove version numbers from Ensembl IDs for cleaner display
    ensembl_clean <- unique(sub("\\..*$", "", ensembl_ids))
    
    # Combine and sort
    all_genes <- c(hgnc_symbols, ensembl_clean)
    all_genes <- sort(unique(all_genes))
    
    # Update selectize choices
    updateSelectizeInput(
      session,
      "gene_input",
      choices = all_genes,
      server = TRUE
    )
  })
  
  # Reactive value to store filtered data
  gene_data <- eventReactive(input$plot_button, {
    req(input$gene_input)
    
    gene_search <- trimws(input$gene_input)
    
    # Search in class dataframe (case-insensitive)
    gene_match <- class %>%
      filter(
        tolower(hgnc_symbol) == tolower(gene_search) | 
          grepl(gene_search, associated_gene, ignore.case = TRUE)
      )
    
    if (nrow(gene_match) == 0) {
      return(NULL)
    }
    
    # Extract transcript names (isoforms) for this gene
    transcript_names <- unique(gene_match$isoform)
    
    if (length(transcript_names) == 0) {
      return(NULL)
    }
    
    # Filter GRanges object 'a' for these transcripts
    gene_ranges <- a[a$transcript_id %in% transcript_names]
    
    if (length(gene_ranges) == 0) {
      return(NULL)
    }
    
    # Create a mapping of transcript to structural category and additional info
    transcript_categories <- gene_match %>%
      select(isoform, structural_category) %>%
      distinct()
    
    list(
      ranges = gene_ranges,
      gene_info = gene_match,
      transcript_names = transcript_names,
      transcript_categories = transcript_categories,
      gene_name = ifelse(!is.na(gene_match$hgnc_symbol[1]) && gene_match$hgnc_symbol[1] != "", 
                         gene_match$hgnc_symbol[1], 
                         gene_search)
    )
  })
  
  # Display gene information
  output$gene_info <- renderUI({
    data <- gene_data()
    if (is.null(data)) {
      return(div(
        class = "alert alert-warning",
        "Gene not found. Please check your input."
      ))
    }
    
    gene_info <- data$gene_info
    div(
      class = "alert alert-info",
      strong("Gene found:"), br(),
      sprintf("HGNC: %s", ifelse(!is.na(gene_info$hgnc_symbol[1]) && gene_info$hgnc_symbol[1] != "", 
                                 gene_info$hgnc_symbol[1], "N/A")), br(),
      sprintf("Ensembl: %s", unique(gene_info$associated_gene)[1]), br(),
      sprintf("Transcripts: %d", length(data$transcript_names))
    )
  })
  
  # Create transcript plot
  output$transcript_plot <- renderPlot({
    data <- gene_data()
    req(data)
    
    # Convert GRanges to dataframe
    gene_df <- as.data.frame(data$ranges)
    
    # Add structural category to gene_df
    gene_df <- gene_df %>%
      left_join(data$transcript_categories, by = c("transcript_id" = "isoform"))
    
    # Create category labels mapping
    category_labels <- c(
      "full-splice_match" = "FSM",
      "novel_in_catalog" = "NIC",
      "novel_not_in_catalog" = "NNIC",
      "incomplete-splice_match" = "ISM",
      "fusion" = "Fusion",
      "genic" = "Genic",
      "intergenic" = "Intergenic",
      "genic_intron" = "Genic intron",
      "antisense" = "Antisense"
    )
    
    # Apply labels
    gene_df$structural_category_label <- category_labels[gene_df$structural_category]
    
    # Define colors for each category
    category_colors <- c(
      "FSM" = "#2E86AB",
      "NIC" = "#A23B72",
      "NNIC" = "#F18F01",
      "ISM" = "#C73E1D",
      "Fusion" = "#6A994E",
      "Genic" = "#BC4B51",
      "Intergenic" = "#8B5A3C",
      "Genic intron" = "#6C757D",
      "Antisense" = "#540B0E"
    )
    
    # Extract exons
    exons <- gene_df %>%
      filter(type == "exon")
    
    if (nrow(exons) == 0) {
      # If no exons found, plot all features
      p <- gene_df %>%
        ggplot(aes(
          xstart = start,
          xend = end,
          y = transcript_id
        )) +
        geom_range(aes(fill = structural_category_label)) +
        scale_fill_manual(
          values = category_colors,
          name = "Category",
          breaks = names(category_colors)
        ) +
        labs(
          title = paste("Transcript Structure:", data$gene_name),
          x = paste("Genomic Position (", unique(gene_df$seqnames), ")", sep = ""),
          y = "Transcript"
        ) +
        theme_bw() +
        theme(
          plot.title = element_text(size = 16, face = "bold"),
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          legend.position = "right"
        )
      
      return(p)
    }
    
    # Create introns from exons
    introns <- to_intron(exons, "transcript_id")
    
    # Add structural category to introns
    introns <- introns %>%
      left_join(
        exons %>% select(transcript_id, structural_category_label) %>% distinct(),
        by = "transcript_id"
      )
    
    # Check if CDS exists
    cds <- gene_df %>%
      filter(type == "CDS")
    
    # Create base plot
    p <- exons %>%
      ggplot(aes(
        xstart = start,
        xend = end,
        y = transcript_id
      ))
    
    # Add exons and CDS
    if (nrow(cds) > 0) {
      # If CDS available, show exons as white outline with CDS filled
      p <- p + 
        geom_range(
          fill = "white",
          height = 0.25
        ) +
        geom_range(
          data = cds,
          aes(fill = structural_category_label)
        )
    } else {
      # If no CDS, just fill exons with color
      p <- p + 
        geom_range(
          aes(fill = structural_category_label),
          height = 0.25
        )
    }
    
    # Add introns
    if ("strand" %in% colnames(introns)) {
      p <- p +
        geom_intron(
          data = introns,
          aes(strand = strand),
          arrow.min.intron.length = 200
        )
    } else {
      p <- p +
        geom_intron(
          data = introns,
          arrow.min.intron.length = 200
        )
    }
    
    # Add color scale and styling
    p <- p +
      scale_fill_manual(
        values = category_colors,
        name = "Category",
        breaks = names(category_colors),
        drop = FALSE
      ) +
      labs(
        title = paste("Transcript Structure:", data$gene_name),
        x = paste("Genomic Position (", unique(exons$seqnames), ")", sep = ""),
        y = "Transcript"
      ) +
      theme_bw() +
      theme(
        plot.title = element_text(size = 16, face = "bold"),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        legend.position = "right",
        legend.title = element_text(size = 11, face = "bold"),
        legend.text = element_text(size = 10)
      )
    
    return(p)
  })
  
  # Placenta DTE + DEG Plot
  
  output$effect_plot <- renderPlot({
    req(input$show_effect_plot)
    data <- gene_data()
    req(data)
    
    transcripts <- data$transcript_names
    
    # Subset for selected transcripts
    df_dte_sub <- dte %>% 
      filter(transcript_id %in% transcripts)
    
    # If no results, show helpful message
    validate(
      need(nrow(df_dte_sub) > 0, "No transcript-level data available for this gene.")
    )
    
  
    # Isolate gene
    gene_id_ensemble <- unique(data$gene_info$associated_gene)[1]
    cat("Selected gene ID:", gene_id_ensemble, "\n")
    
    # Subset for gene (GUSTO + lr-assembly only)
    df_deg_sub <- deg[deg$gene_id == gene_id_ensemble & deg$cohort == "GUSTO" & deg$annotation == "lr-assembly", ]
    cat("Number of rows in df_deg_sub:", nrow(df_deg_sub), "\n")
    print(df_deg_sub)[1]
    
    ggplot(df_dte_sub, aes(x = transcript_id, y = 2^(log2FoldChange))) +
      geom_point() +
      geom_errorbar(aes(ymin = 2^(log2FoldChange-(1.96*lfcSE)), ymax = 2^(log2FoldChange+(1.96*lfcSE))), width = 0.1) +
      scale_y_continuous(trans = "log2")+
      geom_rect(data = df_deg_sub, 
                aes(xmin = -Inf, xmax = Inf,
                    ymin = 2^(log2FoldChange-(1.96*lfcSE)), 
                    ymax = 2^(log2FoldChange+(1.96*lfcSE))),
                fill = "gray", alpha = 0.3, inherit.aes = FALSE) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "red")+
      coord_flip() +
      theme_bw() +
      labs(
        title = paste("Effect Estimates for Transcripts in", data$gene_name, "(Gene Effect Shaded in Grey)"),
        x = "Transcript",
        y = "Estimate (log2 scale)"
      )
  })
  
  
  # Conditionally show annotation table
  output$table_card <- renderUI({
    if (input$show_table) {
      card(
        card_header("Transcript Annotations"),
        DTOutput("annotation_table")
      )
    }
  })
  
  # Create annotation table
  output$annotation_table <- renderDT({
    data <- gene_data()
    req(data)
    req(input$show_table)
    
    # Filter class_out dataframe to only show transcripts in the plot
    annotation_df <- class_out %>%
      filter(Isoform %in% data$transcript_names)
    
    # Create a nicer table with DT
    datatable(
      annotation_df,
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        autoWidth = TRUE,
        columnDefs = list(
          list(width = '150px', targets = "_all")
        )
      ),
      rownames = FALSE,
      class = 'cell-border stripe',
      filter = 'top'
    )
  })
}

# Run the app
shinyApp(ui = ui, server = server)