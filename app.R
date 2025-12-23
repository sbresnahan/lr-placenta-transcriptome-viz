# Load packages
library(shiny)
library(bslib)
library(rtracklayer)
library(ggplot2)
library(ggtranscript)
library(dplyr)
library(DT)

# Set Working Directory
# setwd("C:/Users/anemani/Desktop/Fall2025")

# Load data
load('ESPRESSO_assemblyGTF_classification.RData')
dte <- read.csv("Placenta_DTE.csv")
deg <- read.csv("Placenta_DEG.csv")


class_out <- class[,c('transcript_id','strand','length','exons',
                      'structural_category','subcategory','coding',
                      'predicted_NMD','dist_to_CAGE_peak','dist_to_polyA_site',
                      'polyA_motif_found')]
colnames(class_out) <- c('Transcript','Strand','Length','Number of exons','Structural category',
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
    uiOutput("transcript_selector"),
    hr(),
    uiOutput("zoom_controls"),
    hr(),
    h5("Show Visualizations"),
    checkboxInput(
      inputId = "show_structure",
      label = "Show Transcript Structure",
      value = TRUE
    ),
    checkboxInput(
      inputId = "show_effects",
      label = "Show Effect Plot",
      value = TRUE
    ),
    checkboxInput(
      inputId = "show_annotations",
      label = "Show Annotation Table",
      value = TRUE
    ),
    hr(),
    helpText("Start typing to see suggestions. Select an HGNC symbol or Ensembl gene ID."),
    uiOutput("gene_info")
  ),
  uiOutput("dynamic_layout")
)

# Server
server <- function(input, output, session) {
  
  # Populate gene choices for autocomplete
  observe({
    # Get unique HGNC symbols and Ensembl IDs
    hgnc_symbols <- unique(dplyr::filter(class, !is.na(hgnc_symbol) & hgnc_symbol != "")$hgnc_symbol)
    ensembl_ids <- unique(class$associated_gene)
    
    # Remove version numbers from Ensembl IDs for cleaner display
    ensembl_clean <- unique(sub("\\..*$", "", ensembl_ids))
    
    # Combine and sort
    all_genes <- sort(unique(c(hgnc_symbols, ensembl_clean)))
    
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
    gene_match <- dplyr::filter(class,
                                tolower(hgnc_symbol) == tolower(gene_search) | 
                                  grepl(gene_search, associated_gene, ignore.case = TRUE)
    )
    
    if (nrow(gene_match) == 0) {
      return(NULL)
    }
    
    # Extract transcript names (isoforms) for this gene
    transcript_names <- unique(gene_match$transcript_id)
    if (length(transcript_names) == 0) return(NULL)
    
    # Filter GRanges object 'a' for these transcripts
    gene_ranges <- a[a$transcript_id %in% transcript_names]
    if (length(gene_ranges) == 0) return(NULL)
    
    # Create a mapping of transcript to structural category and additional info
    transcript_categories <- gene_match %>%
      dplyr::select(transcript_id, structural_category) %>%
      dplyr::distinct()
    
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
  # Transcript selector UI
  output$transcript_selector <- renderUI({
    data <- gene_data()
    req(data)
    
    transcript_names <- data$transcript_names
    
    if (length(transcript_names) > 1) {
      tagList(
        div(
          style = "max-height: 150px; overflow-y: auto; border: 1px solid #ddd; padding: 10px; border-radius: 4px;",
          checkboxGroupInput(
            inputId = "selected_transcripts",
            label = NULL,
            choices = transcript_names,
            selected = if(length(transcript_names) > 20) transcript_names[1:20] else transcript_names
          )
        ),
        tags$label(paste("Select Transcripts (", length(transcript_names), " total):", sep = "")),
        br(),
        actionButton(
          inputId = "select_all",
          label = "Select All",
          class = "btn-sm btn-secondary",
          style = "margin-right: 5px; margin-top: 5px;"
        ),
        actionButton(
          inputId = "deselect_all",
          label = "Deselect All",
          class = "btn-sm btn-secondary",
          style = "margin-top: 5px;"
        )
      )
    }
  })
  
  # Select all transcripts
  observeEvent(input$select_all, {
    data <- gene_data()
    req(data)
    updateCheckboxGroupInput(session, "selected_transcripts", selected = data$transcript_names)
  })
  
  # Deselect all transcripts
  observeEvent(input$deselect_all, {
    updateCheckboxGroupInput(session, "selected_transcripts", selected = character(0))
  })
  
  # Reactive value to track number of transcripts
  n_transcripts_reactive <- reactive({
    data <- gene_data()
    req(data)
    
    length(if(!is.null(input$selected_transcripts) && length(input$selected_transcripts) > 0) {
      input$selected_transcripts
    } else {
      data$transcript_names
    })
  })
  
  # Calculate number of visible transcripts based on stretch
  n_visible_transcripts <- reactive({
    stretch <- if(!is.null(input$stretch_factor)) input$stretch_factor else 1
    # Base: 20 transcripts at stretch=1
    # More stretch = fewer transcripts (more space per transcript)
    # Less stretch = more transcripts (less space per transcript)
    round(20 / stretch)
  })
  
  # Update scroll slider max when transcript selection or stretch changes
  observe({
    n_trans <- n_transcripts_reactive()
    n_visible <- n_visible_transcripts()
    
    # Max scroll position is total transcripts minus visible window + 1
    max_scroll <- max(1, n_trans - n_visible + 1)
    
    updateSliderInput(
      session,
      "scroll_position",
      max = max_scroll
    )
  })
  
  # Reset scroll position when new gene is plotted
  observeEvent(input$plot_button, {
    updateSliderInput(session, "scroll_position", value = 1)
  })
  
  # Stretch and scroll controls UI
  output$zoom_controls <- renderUI({
    data <- gene_data()
    req(data)
    
    tagList(
      h5("View Controls"),
      sliderInput(
        inputId = "stretch_factor",
        label = "Stretch (spacing per transcript):",
        min = 0.5,
        max = 5,
        value = 1,
        step = 0.1
      ),
      sliderInput(
        inputId = "scroll_position",
        label = "Scroll (view position):",
        min = 1,
        max = max(1, n_transcripts_reactive()),
        value = 1,
        step = 1
      ),
      uiOutput("scroll_info")
    )
  })
  
  # Separate scroll info output to avoid circular dependency
  output$scroll_info <- renderUI({
    n_transcripts <- n_transcripts_reactive()
    n_visible <- n_visible_transcripts()
    scroll_pos <- if(!is.null(input$scroll_position)) input$scroll_position else 1
    
    end_pos <- min(scroll_pos + n_visible - 1, n_transcripts)
    
    helpText(paste("Showing", n_visible, "transcripts at a time: transcripts", 
                   scroll_pos, "to", end_pos, "of", n_transcripts))
  })
  
  # Update zoom range when user brushes
  observeEvent(input$plot_brush, {
    brush <- input$plot_brush
    if (!is.null(brush)) {
      zoom_range(c(brush$xmin, brush$xmax))
    }
  })
  
  # Reset zoom
  observeEvent(input$reset_zoom, {
    zoom_range(NULL)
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
  
  # Dynamic layout based on which visualizations are selected
  output$dynamic_layout <- renderUI({
    req(gene_data())
    
    # Count how many visualizations are selected
    show_viz <- c(
      structure = input$show_structure,
      effects = input$show_effects,
      annotations = input$show_annotations
    )
    
    # Default to all TRUE if inputs not yet initialized
    if (is.null(input$show_structure)) show_viz["structure"] <- TRUE
    if (is.null(input$show_effects)) show_viz["effects"] <- TRUE
    if (is.null(input$show_annotations)) show_viz["annotations"] <- TRUE
    
    n_selected <- sum(show_viz)
    
    # If none selected, show message
    if (n_selected == 0) {
      return(div(
        class = "alert alert-info",
        "Please select at least one visualization to display."
      ))
    }
    
    # Calculate row heights based on number of selected visualizations
    # Each gets equal fraction (1/n_selected)
    row_height <- rep(1, n_selected)
    
    # Build list of cards to display
    cards_list <- list()
    
    if (show_viz["structure"]) {
      cards_list <- c(cards_list, list(
        card(
          card_header("Transcript Structure"),
          uiOutput("dynamic_plot_ui")
        )
      ))
    }
    
    if (show_viz["effects"]) {
      cards_list <- c(cards_list, list(
        card(
          card_header("Transcript-Level Effect Plot"),
          plotOutput("effect_plot", height = "100%")
        )
      ))
    }
    
    if (show_viz["annotations"]) {
      cards_list <- c(cards_list, list(
        card(
          card_header("Transcript Annotations"),
          DTOutput("annotation_table")
        )
      ))
    }
    
    # Create layout with appropriate number of rows
    do.call(
      layout_columns,
      c(
        list(col_widths = rep(12, n_selected)),
        list(row_heights = row_height),
        cards_list
      )
    )
  })
  
  # Dynamic plot UI with height adjusted based on number of visible panels
  output$dynamic_plot_ui <- renderUI({
    data <- visible_transcript_data()
    req(data)
    
    # Count how many visualizations are selected
    show_viz <- c(
      structure = ifelse(is.null(input$show_structure), TRUE, input$show_structure),
      effects = ifelse(is.null(input$show_effects), TRUE, input$show_effects),
      annotations = ifelse(is.null(input$show_annotations), TRUE, input$show_annotations)
    )
    
    n_selected <- sum(show_viz)
    
    # Adjust height based on number of panels
    # If 1 panel: use larger height, if 2: medium, if 3: smaller
    plot_height <- switch(as.character(n_selected),
                          "1" = "800px",
                          "2" = "500px",
                          "3" = "400px",
                          "400px")
    
    plotOutput("transcript_plot", height = plot_height)
  })
  
  # Get selected transcripts for plotting
  selected_transcript_data <- reactive({
    data <- gene_data()
    req(data)
    
    # Get selected transcripts
    if (!is.null(input$selected_transcripts) && length(input$selected_transcripts) > 0) {
      selected <- input$selected_transcripts
    } else {
      # Default to all transcripts if none selected or selector not available
      selected <- data$transcript_names
    }
    
    # Filter ranges for selected transcripts
    selected_ranges <- data$ranges[data$ranges$transcript_id %in% selected]
    
    list(
      ranges = selected_ranges,
      gene_info = data$gene_info,
      transcript_names = selected,
      transcript_categories = dplyr::filter(data$transcript_categories, transcript_id %in% selected),
      gene_name = data$gene_name
    )
  })
  
  # Get currently visible transcripts (based on scroll position)
  visible_transcript_data <- reactive({
    data <- selected_transcript_data()
    req(data)
    
    # Get scroll position and calculate visible transcripts
    scroll_pos <- if(!is.null(input$scroll_position)) input$scroll_position else 1
    n_visible <- n_visible_transcripts()
    all_transcripts <- data$transcript_names
    
    # Subset to visible transcripts based on scroll position
    start_idx <- scroll_pos
    end_idx <- min(scroll_pos + n_visible - 1, length(all_transcripts))
    visible_transcripts <- all_transcripts[start_idx:end_idx]
    
    list(
      ranges = data$ranges[data$ranges$transcript_id %in% visible_transcripts],
      gene_info = data$gene_info,
      transcript_names = visible_transcripts,
      transcript_categories = dplyr::filter(data$transcript_categories, transcript_id %in% visible_transcripts),
      gene_name = data$gene_name,
      start_idx = start_idx,
      end_idx = end_idx,
      total_count = length(all_transcripts)
    )
  })
  
  # Create transcript plot
  output$transcript_plot <- renderPlot({
    data <- visible_transcript_data()
    req(data)
    req(length(data$transcript_names) > 0)
    
    # Convert GRanges to dataframe
    gene_df <- as.data.frame(data$ranges)
    
    # Add structural category to gene_df
    gene_df <- dplyr::left_join(gene_df, data$transcript_categories, by = "transcript_id")
    
    # Create category labels mapping
    category_labels <- c("full-splice_match" = "FSM",
                         "incomplete-splice_match" = "ISM",
                         "novel_in_catalog" = "NIC", 
                         "novel_not_in_catalog" = "NNC",
                         "genic" = "Genic Genomic",
                         "antisense" = "Antisense",
                         "fusion" = "Fusion",
                         "intergenic" = "Intergenic",
                         "genic_intron" = "Genic Intron")
    
    # Apply labels
    gene_df$structural_category_label <- category_labels[gene_df$structural_category]
    
    # Define colors for each category
    category_colors <- c(
      "FSM" = "#66c2a5",
      "ISM" = "#fc8d62",
      "NIC" = "#8da0cb",
      "NNC" = "#e78ac3",
      "Genic Genomic" = "#ffd92f",
      "Antisense" = "#e5c494",
      "Fusion" = "#c87774",
      "Intergenic" = "#d3adaf",
      "Genic Intron" = "#b3b3b3"
    )
    
    # Extract exons
    exons <- dplyr::filter(gene_df, type == "exon")
    
    if (nrow(exons) == 0) {
      # If no exons found, plot all features
      p <- gene_df %>%
        ggplot2::ggplot(aes(xstart = start, xend = end, y = transcript_id)) +
        ggtranscript::geom_range(aes(fill = structural_category_label)) +
        ggplot2::scale_fill_manual(
          values = category_colors,
          name = "Category",
          breaks = names(category_colors)
        ) +
        ggplot2::labs(
          title = paste("Transcript Structure:", data$gene_name),
          x = paste("Genomic Position (", unique(gene_df$seqnames), ")", sep = ""),
          y = "Transcript"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
          plot.title = element_text(size = 14, face = "bold"),
          axis.text = element_text(size = 9),
          axis.title = element_text(size = 11),
          legend.position = "right"
        )
      
      return(p)
    }
    
    # Create introns from exons
    introns <- ggtranscript::to_intron(exons, "transcript_id")
    
    # Add structural category to introns
    introns <- dplyr::left_join(
      introns, 
      dplyr::distinct(dplyr::select(exons, transcript_id, structural_category_label)),
      by = "transcript_id"
    )
    
    # Check if CDS exists
    cds <- dplyr::filter(gene_df, type == "CDS")
    
    # Create base plot
    p <- exons %>%
      ggplot2::ggplot(aes(xstart = start, xend = end, y = transcript_id))
    
    # Add exons and CDS
    if (nrow(cds) > 0) {
      p <- p + 
        ggtranscript::geom_range(fill = "white", height = 0.25) +
        ggtranscript::geom_range(data = cds, aes(fill = structural_category_label))
    } else {
      p <- p + ggtranscript::geom_range(aes(fill = structural_category_label), height = 0.25)
    }
    
    # Add introns
    if ("strand" %in% colnames(introns)) {
      p <- p + ggtranscript::geom_intron(data = introns, aes(strand = strand), arrow.min.intron.length = 200)
    } else {
      p <- p + ggtranscript::geom_intron(data = introns, arrow.min.intron.length = 200)
    }
    
    # Add color scale and styling
    p <- p +
      ggplot2::scale_fill_manual(
        values = category_colors,
        name = "Category",
        breaks = names(category_colors),
        drop = FALSE
      ) +
      ggplot2::labs(
        title = paste("Transcript Structure:", data$gene_name, 
                      sprintf("(showing %d-%d of %d)", 
                              data$start_idx, data$end_idx, data$total_count)),
        x = paste("Genomic Position (", unique(exons$seqnames), ")", sep = ""),
        y = "Transcript"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        plot.title = element_text(size = 14, face = "bold"),
        axis.text.y = element_text(size = 9),
        axis.text.x = element_text(size = 9),
        axis.title = element_text(size = 11),
        legend.position = "right",
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 9)
      )
    
    return(p)
  })
  
  # Effect plot
  output$effect_plot <- renderPlot({
    data <- visible_transcript_data()
    req(data)
    
    transcripts <- data$transcript_names
    
    # Subset for visible transcripts only
    df_dte_sub <- dplyr::filter(dte, transcript_id %in% transcripts)
    
    # If no results, show helpful message
    validate(
      need(nrow(df_dte_sub) > 0, "No transcript-level data available for these transcripts.")
    )
    
    # Subset for gene (GUSTO + lr-assembly only)
    gene_id_ensemble <- unique(data$gene_info$associated_gene)[1]
    df_deg_sub <- dplyr::filter(deg, gene_id == gene_id_ensemble & cohort == "GUSTO" & annotation == "lr-assembly")
    
    # Ensure transcript_id is a factor with the same levels and order as in the structure plot
    df_dte_sub$transcript_id <- factor(df_dte_sub$transcript_id, levels = transcripts)
    
    ggplot2::ggplot(df_dte_sub, ggplot2::aes(x = transcript_id, y = 2^(log2FoldChange))) +
      ggplot2::geom_point() +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = 2^(log2FoldChange-(1.96*lfcSE)), ymax = 2^(log2FoldChange+(1.96*lfcSE))), width = 0.1) +
      ggplot2::scale_y_continuous(trans = "log2") +
      ggplot2::geom_rect(data = df_deg_sub, 
                         ggplot2::aes(xmin = -Inf, xmax = Inf,
                                      ymin = 2^(log2FoldChange-(1.96*lfcSE)), 
                                      ymax = 2^(log2FoldChange+(1.96*lfcSE))),
                         fill = "gray", alpha = 0.3, inherit.aes = FALSE) +
      ggplot2::geom_hline(yintercept = 1, linetype = "dotted", color = "red") +
      ggplot2::coord_flip() +
      ggplot2::theme_bw() +
      ggplot2::theme(
        plot.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 9),
        axis.title = element_text(size = 11)
      ) +
      ggplot2::labs(
        title = paste("Effect Estimates:", data$gene_name),
        x = "Transcript",
        y = "Estimate (log2 scale)"
      )
  })
  
  # Annotation table
  output$annotation_table <- renderDT({
    data <- visible_transcript_data()
    req(data)
    
    annotation_df <- dplyr::filter(class_out, Transcript %in% data$transcript_names)
    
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