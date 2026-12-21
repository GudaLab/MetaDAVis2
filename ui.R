library(shiny)
library(shinydashboard)
library(shinyjs)
library(shinyFiles)
library(DT)
library(plotly)
library(shinycssloaders)

source("scripts/metadavis2_ui.R", local = TRUE)

timeoutSeconds <- 36000

inactivity <- sprintf("function idleTimer() {
var t = setTimeout(logout, %s);
window.onmousemove = resetTimer; // catches mouse movements
window.onmousedown = resetTimer; // catches mouse movements
window.onclick = resetTimer;     // catches mouse clicks
window.onscroll = resetTimer;    // catches scrolling
window.onkeypress = resetTimer;  //catches keyboard actions

function logout() {
Shiny.setInputValue('timeOut', '%ss')
}

function resetTimer() {
clearTimeout(t);
t = setTimeout(logout, %s);  // time is in milliseconds (1000 is 1 second)
}
}
idleTimer();", timeoutSeconds*1000, timeoutSeconds, timeoutSeconds*1000)

shinyUI(md_restyle_ui(
  dashboardPage(
    skin = "black",
    title = "MetaDAVis2",
    dashboardHeader(title = "MetaDAVis2", titleWidth = 290,
      tags$li(class = "dropdown", tags$a(href = "https://www.gudalab-rtools.net", target = "_blank",
        icon("globe"), " Gudalab-Rtools"))),
    dashboardSidebar(
      width = 290,
      radioButtons("analysis_mode", "Analysis type",
        choices = c("16S Metagenome (ampliseq)" = "s16",
                    "Whole Metagenome Taxonomic Profiling" = "taxprofiler"),
        selected = "s16"),
      sidebarMenuOutput("sidebar_menu")
    ),
    dashboardBody(
      useShinyjs(),
      tags$script(inactivity),
      tags$head(tags$link(rel = "stylesheet", type = "text/css", href = "metadavis2.css"), tags$style(HTML(md_restyle_css)), tags$script(src = "metadavis2.js")),
      tags$head(tags$style(HTML("
        .content-wrapper, .right-side { background-color: #f4f6f9; }
        .box { border-top: 3px solid #3c8dbc; border-radius: 6px; box-shadow: 0 1px 4px rgba(15,23,42,0.08); }
        .main-header .logo { font-weight: 700; letter-spacing: 0.02em; }
        .btn { border-radius: 6px; }
        #view_count { color: #dc2626; font-weight: 700; }
        .views-center { text-align: center; }
        .run-status-badge { display: inline-block; padding: 4px 10px; margin-right: 10px; border-radius: 999px; font-size: 12px; font-weight: 700; letter-spacing: 0.02em; text-transform: uppercase; }
        .run-status-badge.idle, .run-status-badge.viewed { background: #e5e7eb; color: #374151; }
        .run-status-badge.loading, .run-status-badge.running { background: #fef3c7; color: #92400e; }
        .run-status-badge.completed-successfully { background: #dcfce7; color: #166534; }
        .run-status-badge.failed { background: #fee2e2; color: #991b1b; }
        .run-log-card { margin-bottom: 14px; padding: 14px 16px; border-radius: 8px; border: 1px solid #d9e2ef; border-left: 5px solid #94a3b8; background: #ffffff; box-shadow: 0 1px 3px rgba(15, 23, 42, 0.08); }
        .run-log-card.loading, .run-log-card.running { border-left-color: #f59e0b; }
        .run-log-card.completed-successfully { border-left-color: #16a34a; }
        .run-log-card.failed { border-left-color: #dc2626; }
        .run-log-card.viewed { border-left-color: #64748b; }
        .run-log-title { font-size: 16px; font-weight: 700; margin-bottom: 6px; }
        .run-log-meta { color: #64748b; font-size: 13px; margin-bottom: 8px; }
        .run-log-message { margin-bottom: 10px; }
        .run-log-params { margin: 0; padding: 10px 12px; border-radius: 6px; background: #f8fafc; white-space: pre-wrap; font-family: Consolas, 'Courier New', monospace; font-size: 12px; }
        .run-log-empty { padding: 14px 16px; border-radius: 8px; border: 1px dashed #cbd5e1; background: #f8fafc; color: #475569; }
        /* All Submit (action) buttons and Download buttons -> blue */
        .btn.action-button, .btn.shiny-download-link { background-color: #3c8dbc !important; border-color: #2e6da4 !important; color: #ffffff !important; }
        .btn.action-button:hover, .btn.action-button:focus, .btn.action-button:active, .btn.shiny-download-link:hover, .btn.shiny-download-link:focus, .btn.shiny-download-link:active { background-color: #31708f !important; border-color: #2e6da4 !important; color: #ffffff !important; }
      "))),
      tabItems(
        ## ---------------- Home ----------------
        md_home_ui(),
        md_ecology_page_ui("core"),
        md_ecology_page_ui("ordination"),
        md_ecology_page_ui("simper"),
        md_ecology_page_ui("compare"),
        md_ecology_page_ui("dmm"),
        md_guide_ui(),
        md_manual_ui("16s"),
        md_manual_ui("wmtp"),
        md_about_ui(),
        ## ---------------- Upload ----------------
        tabItem(tabName = "upload",
          sidebarLayout(
            sidebarPanel(
              h3("Upload files"),
              selectInput("select_file_type", label = "Select Input format", choices = list("Qiime2" = "qiime_format", "Taxa count file (prepare your own file based on example)" = "check", "16S Greengenes example - GSE113690 (no upload)" = "example_16s"), selected = "qiime_format"),
              conditionalPanel("input.analysis_mode == 's16' && input.select_file_type == 'example_16s'",
                helpText(HTML("<b>16S Greengenes (GSE113690)</b> - 286 samples, Autism vs Healthy. No upload needed: choose a level below and click <b>Submit</b> to load it, then run any analysis tab."))),
              h5("Taxa count tables use TSV; QIIME2 exports use CSV."),
              fluidRow(
                box(id = "box1", width = 12,
                  column(width = 8, fileInput("file1", "Upload count file ", accept = c(".tsv", ".txt", ".csv"), multiple = F)),
                  column(width = 4, selectInput("file1_split", "Fields separated by", c("tab" = "\t", "Comma" =","), selected = "tab"))
                )
              ),
              fluidRow(
                box(id = "box2", width = 12,
                  column(width = 8, fileInput("metadata", "Upload meta-data ", accept = c(".tsv", ".txt", ".csv"), multiple = F)),
                  column(width = 4, selectInput("metadata_split", "Fields separated by", c("tab" = "\t", "Comma" =","), selected = "tab"))
                )
              ),
              selectInput("metadata_group_column", "Metadata column for condition groups", choices = character()),
              helpText("Choose any metadata column for grouping. The selected values are used as Condition throughout the application; column names do not need to be changed."),
              radioButtons("select_RA_type", "Choose the level to display", choices = c("Kingdom" = 1, "Phylum" = 2, "Class" = 3, "Order" = 4, "Family" = 5,  "Genus" = 6, "Species" = 7), selected = 4),
              actionButton("action_level", "Submit")
            ),
            mainPanel(
              tabsetPanel(
                type = "tabs",
                tabPanel("Summary",
                  h4("Download example data"),
                  tags$b("Qiime2 format"), br(),
                  a(href="example_data/Qiime2_Greengenes_output_level7.csv", "Qiime2 Greengenes Output format", download=NA, target="_blank"), br(),
                  a(href="example_data/Qiime2_metadata_for_Greengenes.csv", "Qiime2 metadata for greengenes", download=NA, target="_blank"), br(),
                  a(href="example_data/Qiime2_Silva_output_level7.csv", "Qiime2 Silva Outpus format", download=NA, target="_blank"), br(),
                  a(href="example_data/Qiime2_metadata_for_Silva.csv", "Qiime2 metadata for Silva", download=NA, target="_blank"), br(),
                  tags$b("Taxa count file (Prepare your input accourding to our count and metadata format)", download=NA, target="_blank"), br(),
                  a(href="example_data/Taxa_count_file.tsv", "Count files format", download=NA, target="_blank"), br(),
                  a(href="example_data/Tax_metadata.tsv", "Metadata", download=NA, target="_blank"),
                  br(), br(),
                  tags$b("16S nf-core/ampliseq example (Autism vs Healthy, 286 samples; load level-7 as 'Qiime2' with the CSV metadata)"),
                  br(),
                  a(href="example_data/16S_ampliseq/greengenes2/greengenes2_level7.csv", "Greengenes2 level-7 (Qiime2 CSV) — recommended", download=NA, target="_blank"), br(),
                  a(href="example_data/16S_ampliseq/silva/silva_level7.csv", "SILVA level-7 (Qiime2 CSV)", download=NA, target="_blank"), br(),
                  a(href="example_data/16S_ampliseq/sbdi_gtdb/sbdi_gtdb_level7.csv", "SBDI-GTDB level-7 (Qiime2 CSV)", download=NA, target="_blank"), br(),
                  a(href="example_data/16S_ampliseq/greengenes2/metadata_16S.csv", "16S metadata (CSV, Samples/Condition)", download=NA, target="_blank"), br(),
                  a(href="example_data/16S_ampliseq/greengenes2/ASV_table.tsv", "ASV count table (for Phylogenetic tab)", download=NA, target="_blank"), br(),
                  a(href="example_data/16S_ampliseq/greengenes2/tree.nwk", "Phylogenetic tree (.nwk, for Phylogenetic tab)", download=NA, target="_blank"),
                  hr(),
                  h4("After the data is uploaded and checked, it will be displayed in the table summary below."),
                  hr(),
                  h4("Number of OTUs"),
                  withSpinner(verbatimTextOutput("text_level")),
                  h4("Metadata"),
                  withSpinner(verbatimTextOutput("text_metadata"))
                ),
                tabPanel("Taxonomy table",
                  h4("Display the taxonomy counts for each samples"),
                  withSpinner(dataTableOutput("taxonomy_table")),
                  downloadButton(outputId = "download_taxonomy_table", label = "Download as csv")
                ),
                tabPanel("Metadata table",
                  h4("Display the metadata file"),
                  fluidRow(column(withSpinner(dataTableOutput("metadata_table")),
                    downloadButton(outputId = "download_metadata_table", label = "Download as csv"), width = 4))
                ),
                tabPanel("No. of conditions",
                  h4("Display the number of condition based on your metadata"),
                  fluidRow(column(withSpinner(dataTableOutput("conditions_table")),
                    downloadButton(outputId = "download_conditions_table", label = "Download as csv"), width = 4))
                ),
                tabPanel("Counts in samples",
                  h4("Display the total number of counts in each samples"),
                  fluidRow(column(withSpinner(dataTableOutput("count_table")),
                    downloadButton(outputId = "download_count_table", label = "Download as csv"), width = 4))
                )
              )
            )
          )
        ),
        ## ---------------- Quality control (new) ----------------
        tabItem(tabName = "qc",
          sidebarLayout(
            sidebarPanel(
              h3("Quality control / filtering"),
              helpText("Filter taxa by prevalence and total abundance, then choose filtered or raw data. Abundance thresholds use the input units: sequencing counts for count profiles, reported abundance values for relative profiles."),
              selectInput("input_RA_qc", label = "Selected input", choices = "No data loaded"),
              numericInput("qc_min_prevalence", "Minimum taxon prevalence (% of samples)", value = 10, min = 0, max = 100, step = 1),
              numericInput("qc_min_count", "Minimum total abundance per taxon", value = 10, min = 0, step = 1),
              numericInput("qc_min_libsize", "Minimum sample total (input units)", value = 0, min = 0, step = 100),
              radioButtons("use_filtered_data", "Use filtered data for downstream analyses?",
                           choices = c("Raw (unfiltered)" = "no", "Filtered (QC)" = "yes"), selected = "no"),
              actionButton("action_qc", "Apply / preview filter")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Filtering summary",
                  h4("Before vs after filtering"),
                  withSpinner(verbatimTextOutput("qc_summary_text")),
                  withSpinner(dataTableOutput("qc_summary_table")),
                  downloadButton("download_qc_summary", "Download summary as csv")
                ),
                tabPanel("Filtered library sizes",
                  h4("Per-sample library size after filtering"),
                  withSpinner(dataTableOutput("qc_libsize_table"))
                )
              )
            )
          )
        ),
        ## ---------------- Distribution ----------------
        tabItem(tabName = "dist_group",
          sidebarLayout(
            sidebarPanel(
              h3("Distribution of top taxa (groups)"), selectInput("input_RA_bar_plot_group", label = "Selected input", choices = "No data loaded"),
              radioButtons("select_plot_type_group", "Types of plot", choices = c("Abundance (%) - stacked bar" = 1,"Abundance value - stacked bar" = 2, "Relative frequency - stacked bar" = 3), selected = 1),
              selectInput("color_palette_group", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              numericInput("top_n_bar_plot_group", label = "Number of top taxa (Max = 100)", value = 15),
              selectInput("select_image_type_group", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_m1_bar_plot_group", "Submit")
            ),
            mainPanel(
              withSpinner(plotOutput("bar_plot_group", width = "50%", height = "600px")),
              fluidRow(
                column(3, numericInput("bar_plot_group_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                column(3, numericInput("bar_plot_group_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                column(3, numericInput("bar_plot_group_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                column(3, md_font_size_input("bar_plot_group_output_font_size"))
              ),
              downloadButton(outputId = "download_bar_plot_group", label = "Download plot")
            )
          )
        ),
        tabItem(tabName = "dist_individual",
          sidebarLayout(
            sidebarPanel(
              h3("Distribution of top taxa (samples)"),
              selectInput("input_RA_bar_plot_individual", label = "Selected input", choices = "No data loaded"),
              radioButtons("select_plot_type_individual", "Types of plot", choices = c("Abundance (%) - stacked bar" = 1,"Abundance value - stacked bar" = 2, "Relative frequency - stacked bar" = 3), selected = 1),
              selectInput("color_palette_individual", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              numericInput("top_n_bar_plot_individual", label = "Number of top taxa (Max = 100)", value = 15),
              selectInput("select_image_type_individual", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_m1_bar_plot_individual", "Submit")
            ),
            mainPanel(
              withSpinner(plotOutput("bar_plot_individual", height = "600px")),
              fluidRow(
                column(3, numericInput("bar_plot_individual_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                column(3, numericInput("bar_plot_individual_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                column(3, numericInput("bar_plot_individual_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                column(3, md_font_size_input("bar_plot_individual_output_font_size"))
              ),
              downloadButton(outputId = "download_bar_plot_individual", label = "Download plot")
            )
          )
        ),
        ## ---------------- Diversity ----------------
        tabItem(tabName = "div_alpha",
          sidebarLayout(
            sidebarPanel(
              h3("Alpha diversity"),
              selectInput("input_RA_Alpha", label = "Selected input",choices = "No data loaded"),
              selectInput("select_alpha", label = "Select Method", choices = list("Observed" = 1, "Chao1" = 2, "ACE" = 3, "Shannon" = 4, "Simpson" = 5, "InvSimpson" = 6, "Fisher"=7, "All_Combined"=8), selected = 1),
              radioButtons("select_alpha_pvalue", label = "Wilcoxon test", choices = c("Yes (show's Pvalue)" = "Yes", "No" = "No", "Show *" = "star"), selected = "No"),
              radioButtons("select_plot",label = "Types of plot", choices = c("Box plot" = 1, "Violin plot" = 2), selected = 1),
              selectInput("select_alpha_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("select_image_type_alpha", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_alpha_diversity", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Alpha diversity plot",
                  h3("Boxplot"),
                  withSpinner(plotOutput("boxplot_Alpha_Div", height = "600px")),
                  br(), br(),
                  fluidRow(
                    column(3, numericInput("Boxplot_alpha_div_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_alpha_div_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_alpha_div_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_alpha_div_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_Alpha_Div", label = "Download plot")
                ),
                tabPanel("Summary Table",
                  h3("Result - alpha diversity estimates for each metagenome"),
                  hr(),
                  withSpinner(dataTableOutput("alpha_table")),
                  downloadButton(outputId = "download_result_alpha", label = "Download as csv")
                )
              )
            )
          )
        ),
        tabItem(tabName = "div_beta",
          sidebarLayout(
            sidebarPanel(
              h3("Beta diversity"),
              selectInput("input_RA_Beta", label = "Selected input", choices = "No data loaded"),
              h4("PERMANOVA Options"),
              selectInput("select_beta", label = "Select diversity methods", choices = c("bray"="bray", "manhattan"="manhattan", "jaccard"="jaccard", "euclidean"="euclidean", "canberra"="canberra", "clark"="clark", "kulczynski"="kulczynski", "gower"="gower", "altGower"="altGower", "morisita"="morisita", "horn"="horn", "mountford"="mountford", "raup"="raup", "binomial"="binomial", "chao"="chao", "cao"="cao", "mahalanobis"="mahalanobis", "chisq"="chisq", "chord"="chord", "hellinger"="hellinger", "aitchison"="aitchison", "robust.aitchison"="robust.aitchison"), selected = "bray"),
              numericInput("adonis_permutations", "Number of permutations", value = 99, min = 1, step = 1),
              selectInput("adonis_dissimilarities", label = "Square root of dissimilarities", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE"),
              radioButtons("select_beta_boxplot_pvalue", label = "Boxplot Wilcoxon test", choices = c("Yes (show's Pvalue)" = "Yes", "No" = "No", "Show *" = "star"), selected = "No"),
              radioButtons("select_beta_pvalue", label = "PERMANOVA p-value", choices = c("Yes (show's Pvalue)" = "Yes", "No" = "No", "Show *" = "star"), selected = "No"),
              selectInput("select_method", "Select ordination based method", choices = c("PCoA" = "PCoA", "NMDS" = "NMDS", "DCA" = "DCA", "RDA" = "RDA", "MDS" = "MDS"), selected = "PCoA"),
              selectInput("select_beta_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("select_image_type_beta", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_beta_diversity", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Beta diversity Plot",
                  h3("Beta diversity plot"),
                  withSpinner(plotOutput("boxplot_Beta_Div", height = "600px")),
                  fluidRow(
                    column(3, numericInput("Boxplot_beta_div_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_beta_div_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_beta_div_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_beta_div_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_beta_Div", label = "Download plot")
                ),
                tabPanel("Summary Table",
                  h3("Result - distance between all the samples"),
                  hr(),
                  withSpinner(dataTableOutput("beta_table")),
                  downloadButton(outputId = "download_result_beta", label = "Download as csv")
                ),
                tabPanel("Adonis Table",
                  h3("Result - Permutation test for adonis under reduced model"),
                  hr(),
                  withSpinner(dataTableOutput("beta_table2")),
                  downloadButton(outputId = "download_result_beta2", label = "Download as csv")
                )
              )
            )
          )
        ),
        tabItem(tabName = "div_phylo",
          sidebarLayout(
            sidebarPanel(
              h3("Phylogenetic diversity"),
              helpText("Uses an ASV/feature count table + a Newick tree (e.g. nf-core/ampliseq tree.nwk). Load your metadata on the Upload tab first; sample names must match."),
              conditionalPanel("input.analysis_mode == 's16' && input.select_file_type == 'example_16s'",
                helpText(HTML("<b>16S Greengenes example active</b> - the ASV table + tree auto-load; just click Submit (no upload needed)."))),
              conditionalPanel("input.analysis_mode != 's16' || input.select_file_type != 'example_16s'",
                fileInput("input_phylo_asv", "ASV/feature count table (TSV/CSV)", accept = c(".tsv", ".txt", ".csv")),
                fileInput("input_phylo_tree", "Phylogenetic tree (Newick .nwk)", accept = c(".nwk", ".tree", ".txt"))
              ),
              radioButtons("phylo_unifrac", "UniFrac type", choices = c("Weighted" = "weighted", "Unweighted" = "unweighted"), selected = "weighted"),
              numericInput("phylo_permutations", "PERMANOVA permutations", value = 999, min = 99, step = 100),
              selectInput("phylo_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "Spectral"="Spectral", "Set1"="Set1", "Set2"="Set2", "Dark2"="Dark2", "Paired"="Paired"), selected = "RdYlBu"),
              selectInput("select_image_type_phylo", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_phylo", "Submit")
            ),
            mainPanel(
              verbatimTextOutput("text_phylo"),
              tabsetPanel(type = "tabs",
                tabPanel("Tree",
                  fluidRow(
                    column(3, selectInput("phylo_tree_layout", "Layout", choices = c("Fan" = "fan", "Phylogram" = "phylogram", "Cladogram" = "cladogram", "Radial" = "radial", "Unrooted" = "unrooted"), selected = "fan")),
                    column(3, checkboxInput("phylo_show_tip", "Show feature (tip) names", value = FALSE)),
                    column(3, checkboxInput("phylo_show_support", "Show node support / bootstrap values", value = FALSE)),
                    column(3, numericInput("phylo_tip_size", "Label size", value = 0.5, min = 0.1, max = 3, step = 0.1))
                  ),
                  helpText("Tip names are the feature/ASV IDs; with many tips they overlap heavily - increase Label size or use Phylogram/Fan layout when showing them."),
                  withSpinner(plotOutput("plot_phylo_tree", height = "700px")),
                  fluidRow(
                    column(3, numericInput("phylo_tree_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("phylo_tree_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("phylo_tree_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px"))
                  ),
                  downloadButton("download_plot_phylo_tree", "Download plot")
                ),
                tabPanel("Faith's PD (alpha)",
                  withSpinner(plotOutput("plot_phylo_pd", height = "550px")),
                  fluidRow(
                    column(3, numericInput("phylo_pd_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("phylo_pd_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("phylo_pd_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("phylo_pd_output_font_size"))
                  ),
                  downloadButton("download_plot_phylo_pd", "Download plot"),
                  downloadButton("download_result_phylo_pd", "Download PD table (csv)")
                ),
                tabPanel("UniFrac PCoA (beta)",
                  withSpinner(plotOutput("plot_phylo_unifrac", height = "550px")),
                  fluidRow(
                    column(3, numericInput("phylo_unifrac_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("phylo_unifrac_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("phylo_unifrac_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("phylo_unifrac_output_font_size"))
                  ),
                  downloadButton("download_plot_phylo_unifrac", "Download plot")
                ),
                tabPanel("PERMANOVA",
                  withSpinner(dataTableOutput("phylo_permanova_table")),
                  downloadButton("download_result_phylo_permanova", "Download as csv")
                )
              )
            )
          )
        ),
        ## ---------------- Dimension reduction ----------------
        tabItem(tabName = "dr_pca2d",
          sidebarLayout(
            sidebarPanel(
              h3("PCA-2D"),
              selectInput("input_RA_pca", label = "Selected input", choices = "No data loaded"),
              selectInput("select_pca_label", "Label", choices = c("TRUE"="TRUE", "FALSE"="FALSE"), selected = "FALSE"),
              numericInput("select_pca_label_size", label = "Label size", value = 3),
              selectInput("select_pca_frame", "Frame", choices = c("TRUE"="TRUE", "FALSE"="FALSE"), selected = "FALSE"),
              selectInput("select_pca_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("select_image_type_pca", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_pca", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("PCA 2D Plot",
                  h3("Principal Component Analysis (PCA)"),
                  withSpinner(plotOutput("plot_pca", width = "70%", height = "500px")),
                  fluidRow(
                    column(3, numericInput("pca_plot_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("pca_plot_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("pca_plot_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("pca_plot_output_font_size"))
                  ),
                  downloadButton(outputId = "download_plot_pca", label = "Download plot")
                ),
                tabPanel("Summary Table",
                  fluidRow(column(withSpinner(dataTableOutput("pca_table")),
                    downloadButton(outputId = "download_result_pca", label = "Download as csv"), width = 6))
                )
              )
            )
          )
        ),
        tabItem(tabName = "dr_pca3d",
          sidebarLayout(
            sidebarPanel(
              h3("PCA-3D"),
              selectInput("input_RA_pca3d", label = "Selected input", choices = "No data loaded"),
              selectInput("select_pca3d_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              actionButton("action_pca3d", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("PCA 3D Plot",
                  h3("Principal Component Analysis (PCA)"),
                  withSpinner(plotlyOutput("plot_pca3d", height = "700px", width= "800px"))
                ),
                tabPanel("Summary Table",
                  fluidRow(column(withSpinner(dataTableOutput("pca3d_table")),
                    downloadButton(outputId = "download_result_pca3d", label = "Download as csv"), width = 6))
                )
              )
            )
          )
        ),
        tabItem(tabName = "dr_tsne",
          sidebarLayout(
            sidebarPanel(
              h3("t-SNE"),
              selectInput("input_tsne", label = "Selected input", choices = "No data loaded"),
              selectInput("select_tsne_method", "Select method", choices = c("counts"="counts", "rclr"="rclr", "hellinger"="hellinger", "pa"="pa", "rank"="rank", "relabundance"="relabundance"), selected = "counts"),
              selectInput("select_tsne_dimension", "Select dimension to display", choices = c("2" = 2, "3" = 3), selected = 2),
              selectInput("select_tsne_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("select_image_type_tsne", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_tsne", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("t-SNE Plot",
                  h3("t-distributed Stochastic Neighbor Embedding (t-SNE)"),
                  withSpinner(plotOutput("plot_tsne", width = "70%", height = "500px")),
                  fluidRow(
                    column(3, numericInput("tsne_plot_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("tsne_plot_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("tsne_plot_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("tsne_plot_output_font_size"))
                  ),
                  downloadButton(outputId = "download_plot_tsne", label = "Download plot")
                ),
                tabPanel("Summary Table",
                  fluidRow(column(withSpinner(dataTableOutput("tsne_table")),
                    downloadButton(outputId = "download_result_tsne", label = "Download as csv"), width = 6))
                )
              )
            )
          )
        ),
        tabItem(tabName = "dr_umap",
          sidebarLayout(
            sidebarPanel(
              h3("UMAP"),
              selectInput("input_umap", label = "Selected input", choices = "No data loaded"),
              selectInput("select_umap_method", "Select method", choices = c("counts"="counts", "rclr"="rclr", "hellinger"="hellinger", "pa"="pa", "rank"="rank", "relabundance"="relabundance"), selected = "counts"),
              selectInput("select_umap_kvalue", "Select k value (for graph construction)", choices = c("2" = 2, "3" = 3, "4" = 4, "5" = 5, "6" = 6, "7" = 7, "8" = 8, "9" = 9, "10" = 10, "11" = 11, "12" = 12, "13" = 13, "14" = 14, "15" = 15), selected = 2),
              selectInput("select_umap_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("select_image_type_umap", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_umap", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("UMAP Plot",
                  h3("Uniform Manifold Approximation and Projection for Dimension Reduction (UMAP)"),
                  withSpinner(plotOutput("plot_umap", width = "100%", height = "500px")),
                  fluidRow(
                    column(3, numericInput("umap_plot_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("umap_plot_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("umap_plot_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("umap_plot_output_font_size"))
                  ),
                  downloadButton(outputId = "download_plot_umap", label = "Download plot")
                ),
                tabPanel("Summary Table based on condition",
                  fluidRow(column(withSpinner(dataTableOutput("umap_table")),
                    downloadButton(outputId = "download_result_umap", label = "Download as csv"), width = 6))
                ),
                tabPanel("Summary Table based on cluster",
                  fluidRow(column(withSpinner(dataTableOutput("umap_table1")),
                    downloadButton(outputId = "download_result_umap1", label = "Download as csv"), width = 6))
                )
              )
            )
          )
        ),
        tabItem(tabName = "dr_ml",
          sidebarLayout(
            sidebarPanel(
              h3("ML classifier (mikropml)"),
              selectInput("input_RA_ml", label = "Selected input", choices = "No data loaded"),
              selectInput("ml_method", "Algorithm",
                          choices = c("Random forest" = "rf", "SVM (radial)" = "svmRadial",
                                      "Elastic net (glmnet)" = "glmnet", "XGBoost" = "xgbTree",
                                      "Decision tree" = "rpart2"), selected = "glmnet"),
              numericInput("ml_kfold", "Cross-validation folds", value = 5, min = 2, step = 1),
              numericInput("ml_training_frac", "Training fraction", value = 0.8, min = 0.5, max = 0.9, step = 0.05),
              numericInput("ml_cpus", "Maximum CPUs", value = 8, min = 1, max = 8, step = 1),
              helpText("Uses up to the selected number of CPUs, limited by the server allocation. The actual CPU count is recorded in the results and Run Log."),
              selectInput("ml_importance", "Feature importance", choices = c("Model-based (fast)" = "model",
                "Permutation (slower)" = "permutation", "None" = "none"), selected = "model"),
              helpText("Model-based importance uses scores from the fitted model. It is unavailable for SVM; use permutation importance if needed."),
              conditionalPanel("input.ml_importance == 'permutation'",
                numericInput("ml_importance_top_n", "Maximum features to permute", value = 50, min = 1, max = 500, step = 10),
                numericInput("ml_importance_permutations", "Permutations per feature", value = 20, min = 2, max = 100, step = 5),
                helpText("Features are ranked using the training model (or training-data variance), then permuted individually in the held-out samples. Constant held-out features are skipped. Fewer features and permutations finish faster; progress appears in Run Log.")),
              selectInput("select_image_type_ml", label = "Output image format",
                          choices = image_format_choices, selected = ".jpg"),
              actionButton("action_ml_classifier", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Feature importance",
                  verbatimTextOutput("text_ml"),
                  withSpinner(plotOutput("plot_ml", height = "600px")),
                  fluidRow(
                    column(3, numericInput("ml_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("ml_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("ml_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("ml_output_font_size"))
                  ),
                  downloadButton("download_plot_ml", "Download plot")
                ),
                tabPanel("ROC curve",
                  withSpinner(plotOutput("plot_ml_roc", height = "600px")),
                  fluidRow(
                    column(3, numericInput("ml_roc_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("ml_roc_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("ml_roc_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("ml_roc_output_font_size"))
                  ),
                  downloadButton("download_plot_ml_roc", "Download plot"),
                  downloadButton("download_result_ml_roc", "Download ROC data (csv)")
                ),
                tabPanel("Precision-recall",
                  withSpinner(plotOutput("plot_ml_pr", height = "600px")),
                  fluidRow(
                    column(3, numericInput("ml_pr_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("ml_pr_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("ml_pr_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("ml_pr_output_font_size"))
                  ),
                  downloadButton("download_plot_ml_pr", "Download plot")
                ),
                tabPanel("Confusion matrix",
                  withSpinner(plotOutput("plot_ml_confusion", height = "600px")),
                  fluidRow(
                    column(3, numericInput("ml_confusion_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("ml_confusion_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("ml_confusion_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("ml_confusion_output_font_size"))
                  ),
                  downloadButton("download_plot_ml_confusion", "Download plot")
                ),
                tabPanel("CV performance",
                  withSpinner(plotOutput("plot_ml_cv", height = "600px")),
                  fluidRow(
                    column(3, numericInput("ml_cv_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("ml_cv_output_width", label = h5("Figure width (in)"), value = 8, width = "300px")),
                    column(3, numericInput("ml_cv_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("ml_cv_output_font_size"))
                  ),
                  downloadButton("download_plot_ml_cv", "Download plot")
                ),
                tabPanel("Performance", withSpinner(dataTableOutput("ml_performance_table")),
                  downloadButton("download_result_ml_performance", "Download as csv")),
                tabPanel("Importance table", withSpinner(dataTableOutput("ml_importance_table")),
                  downloadButton("download_result_ml_importance", "Download as csv"))
              )
            )
          )
        ),
        ## ---------------- Correlation ----------------
        tabItem(tabName = "corr_taxa",
          sidebarLayout(
            sidebarPanel(
              h3("Compute correlation between taxa for selected condition(s)"),
              selectInput("input_taxa_condition_based_correlation", label = "Selected input", choices = "No data loaded"),
              selectInput("input_taxa_condition_based_correlation2", label = "Select condition(s)", choices = character(), multiple = TRUE),
              radioButtons("select_taxa_condition_based_correlation_method", "Correlation methods", choices = c("pearson" = "pearson","kendall" = "kendall", "spearman" = "spearman"), selected = "spearman"),
              numericInput("select_taxa_condition_based_correlation_label_size", label = "Label size", value = 3),
              selectInput("select_taxa_condition_geom_shape", label = "Geom shapes", choices = list("circle"="circle", "tile"="tile", "text"="text"), selected = "circle"),
              selectInput("taxa_condition_correlation_taxa_scope", label = "Taxa to include", choices = list("All taxa" = "all", "Top N most variable" = "topn"), selected = "all"),
              conditionalPanel(
                condition = "input.taxa_condition_correlation_taxa_scope == 'topn'",
                numericInput("taxa_condition_correlation_top_n", label = "Number of taxa (N)", value = 50, min = 2, step = 1)
              ),
              selectInput("select_image_taxa_condition_based_correlation", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_taxa_condition_based_correlation", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Correlation plot",
                  uiOutput("taxa_condition_based_correlation_plot_ui"),
                  h4("Taxa based correlation plot."),
                  fluidRow(
                    column(3, numericInput("taxa_condition_based_correlation_output_height", label = h5("Download height (inches)"), value = 8, min = 2, max = 49, width = "300px")),
                    column(3, numericInput("taxa_condition_based_correlation_output_width", label = h5("Download width (inches)"), value = 8, min = 2, max = 49, width = "300px")),
                    column(3, numericInput("taxa_condition_based_correlation_output_dpi", label = h5("Download resolution (DPI)"), value = 300, min = 72, max = 300, width = "300px")),
                    column(3, md_font_size_input("taxa_condition_based_correlation_output_font_size"))
                  ),
                  downloadButton(outputId = "download_plot_taxa_condition_based_correlation", label = "Download plot")
                ),
                tabPanel("Summary Table",
                  fluidRow(column(withSpinner(dataTableOutput("taxa_condition_based_correlation_table")),
                    downloadButton(outputId = "download_result_taxa_condition_based_correlation", label = "Download as csv"), width = 8))
                )
              )
            )
          )
        ),
        tabItem(tabName = "corr_sample",
          sidebarLayout(
            sidebarPanel(
              h3("Compute correlation between samples"),
              selectInput("input_samples_based_correlation", label = "Selected input", choices = "No data loaded"),
              selectInput("input_samples_based_correlation2", label = "Select condition(s)", choices = character(), multiple = TRUE),
              radioButtons("select_samples_based_correlation_method", "Correlation methods", choices = c("pearson" = "pearson","kendall" = "kendall", "spearman" = "spearman"), selected = "spearman"),
              numericInput("select_samples_based_correlation_label_size", label = "Label size", value = 3),
              selectInput("select_sample_geom_shape", label = "Geom shapes", choices = list("circle"="circle", "tile"="tile", "text"="text"), selected = "circle"),
              selectInput("select_image_type_samples_based_correlation", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_samples_based_correlation", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Correlation plot",
                  withSpinner(plotOutput("plot_samples_based_correlation", width = "100%", height = "1000px")),
                  h4("Taxa Samples based correlation plot for selected condition(s)."),
                  fluidRow(
                    column(3, numericInput("samples_based_correlation_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("samples_based_correlation_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("samples_based_correlation_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("samples_based_correlation_output_font_size"))
                  ),
                  downloadButton(outputId = "download_plot_samples_based_correlation", label = "Download plot")
                ),
                tabPanel("Summary Table",
                  fluidRow(column(withSpinner(dataTableOutput("samples_based_correlation_table")),
                    downloadButton(outputId = "download_result_samples_based_correlation", label = "Download as csv"), width = 8))
                )
              )
            )
          )
        ),
        tabItem(tabName = "corr_network",
          sidebarLayout(
            sidebarPanel(
              h3("Co-occurrence network"),
              selectInput("input_RA_network", label = "Selected input", choices = "No data loaded"),
              selectInput("network_measure", label = "Association measure",
                          choices = c("Spearman" = "spearman", "Pearson" = "pearson",
                                      "SparCC" = "sparcc", "SpiecEasi" = "spieceasi"), selected = "spearman"),
              numericInput("network_n_taxa", "Top N taxa (by frequency)", value = 50, min = 5, step = 5),
              numericInput("network_thresh", "Edge |association| threshold", value = 0.3, min = 0, max = 1, step = 0.05),
              radioButtons("network_compare", "Compare two conditions", choices = c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE"),
              selectInput("select_image_type_network", label = "Output image format",
                          choices = image_format_choices, selected = ".jpg"),
              actionButton("action_cooccurrence_network", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Network plot",
                  verbatimTextOutput("text_network"),
                  fluidRow(
                    column(3, numericInput("network_label_size", "Label font size", value = 1.2, min = 0.2, max = 6, step = 0.1)),
                    column(3, numericInput("network_node_size", "Node size", value = 1.5, min = 0.2, max = 8, step = 0.1)),
                    column(3, checkboxInput("network_show_labels", "Show node labels", value = TRUE)),
                    column(3, checkboxInput("network_label_scale", "Scale label size by node degree", value = FALSE))
                  ),
                  withSpinner(plotOutput("plot_network", height = "650px")),
                  fluidRow(
                    column(3, numericInput("network_output_height", label = h5("Figure height (in)"), value = 8, width = "300px")),
                    column(3, numericInput("network_output_width", label = h5("Figure width (in)"), value = 12, width = "300px")),
                    column(3, numericInput("network_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px"))
                  ),
                  downloadButton("download_plot_network", "Download plot")
                ),
                tabPanel("Hub taxa", withSpinner(dataTableOutput("network_hub_table")),
                  downloadButton("download_result_network_hub", "Download as csv")),
                tabPanel("Centrality", withSpinner(dataTableOutput("network_centrality_table")),
                  downloadButton("download_result_network_centrality", "Download as csv")),
                tabPanel("Group comparison", withSpinner(dataTableOutput("network_comparison_table")),
                  downloadButton("download_result_network_comparison", "Download as csv"))
              )
            )
          )
        ),
        ## ---------------- Heatmap ----------------
        tabItem(tabName = "heatmap",
          sidebarLayout(
            sidebarPanel(
              h3("Heatmap - active abundance"),
              selectInput("input_heatmap", label = "Selected input", choices = "No data loaded"),
              selectInput("heatmap_taxa_scope", "Taxa to include", choices = c("All taxa" = "all", "Top N most variable taxa" = "topn"), selected = "all"),
              conditionalPanel("input.heatmap_taxa_scope == 'topn'", numericInput("heatmap_top_n", "Top N most variable taxa", 50, min = 2, step = 10)),
              helpText("Variance is calculated across the active samples before heatmap normalization, using the same ranking as taxa correlation."),
              selectInput("heatmap_clustering_method_rows", label = "Clustering method rows", choices = list("complete" = "complete", "single"= "single", "average (UPGMA)" = "average", "mcquitty (WPGMA)" = "mcquitty", "median (WPGMC)" = "median", "centroid (UPGMC)" = "centroid"), selected = "complete"),
              selectInput("heatmap_clustering_method_columns", label = "Clustering method columns", choices = list("complete" = "complete", "single"= "single", "average (UPGMA)" = "average", "mcquitty (WPGMA)" = "mcquitty", "median (WPGMC)" = "median", "centroid (UPGMC)" = "centroid"), selected = "complete"),
              selectInput("heatmap_normalization", label = "Normalization method", choices = list("scale"="scale", "minmax"="minmax", "log"="log", "Row normalization"="row", "Column normalization"="column", "None"="none"), selected = "scale"),
              selectInput("heatmap_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("heatmap_row_names", "Show row names", choices = c("TRUE"="TRUE", "FALSE"="FALSE"), selected = TRUE),
              numericInput("heatmap_row_names_size", label = "Row name size", value = 7),
              selectInput("heatmap_column_names", "Show column names", choices = c("TRUE"="TRUE", "FALSE"="FALSE"), selected = TRUE),
              numericInput("heatmap_column_names_size", label = "Column name size", value = 7),
              selectInput("heatmap_row_dend", "Show row dendrogram", choices = c("TRUE"="TRUE", "FALSE"="FALSE"), selected = TRUE),
              selectInput("heatmap_column_dend", "Show column dendrogram", choices = c("TRUE"="TRUE", "FALSE"="FALSE"), selected = TRUE),
              selectInput("select_image_type_heatmap", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_heatmap", "Submit")
            ),
            mainPanel(
              h4("Heatmap of the active abundance table"),
              textOutput("heatmap_selection_status"),
              withSpinner(plotOutput("plot_heatmap", width = "100%", height = "1000px")),
              fluidRow(
                column(3, numericInput("heatmap_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                column(3, numericInput("heatmap_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                column(3, numericInput("heatmap_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px"))
              ),
              downloadButton(outputId = "download_heatmap", label = "Download Heatmap")
            )
          )
        ),
        ## ---------------- Differential abundance (two groups) ----------------
        ## ---------------- Differential analysis (consolidated) ----------------
        tabItem(tabName = "diff",
          sidebarLayout(
            sidebarPanel(
              h3("Differential analysis"),
              radioButtons("diff_type", "Comparison", c("Two-group" = "two", "Multi-group" = "multi"), selected = "two"),
              selectInput("diff_method", "Method", choices = c("Wilcoxon Rank Sum" = "wilcox", "t-test" = "ttest", "metagenomeSeq" = "metagenomeseq", "DESeq2" = "deseq2", "Limma-Voom" = "limma", "edgeR" = "edger", "ANCOM-BC2" = "ancombc2", "ALDEx2" = "aldex2")),
              conditionalPanel("input.diff_type == 'two'",
                selectInput("group1_diff", "Select condition1 (Control)", choices = character()),
                selectInput("group2_diff", "Select condition2 (Test)", choices = character())
              ),
              conditionalPanel("input.diff_type == 'multi'",
                radioButtons("diff_adhoc", "Post-hoc test", c("Yes" = "Yes", "No" = "No"), selected = "No")
              ),
              selectInput("diff_pvalue", "Test correction", list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("diff_alpha", "FDR / P-value threshold", value = 0.05, min = 0, max = 1, step = 0.01),
              radioButtons("diff_plot", "Types of plot", c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4, "log2FC bar plot" = 5, "MA plot" = 6, "Cleveland dot plot" = 7, "Manhattan plot" = 8), selected = 1),
              radioButtons("diff_taxa_mode", "Significant taxa in plot", c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel("input.diff_taxa_mode == 'selected'",
                numericInput("diff_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("diff_labels", "Show labels (volcano / MA / Manhattan / heatmap)", value = TRUE),
              conditionalPanel("input.diff_method == 'ancombc2'",
                numericInput("diff_ancombc2_prev", "ANCOM-BC2 prevalence cut-off", value = 0.10, min = 0, max = 1, step = 0.05)),
              conditionalPanel("input.diff_method == 'aldex2'",
                numericInput("diff_aldex2_mc", "ALDEx2 Monte-Carlo samples", value = 128, min = 16, step = 16)),
              selectInput("diff_color", "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("select_image_type_diff", "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_diff", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - taxa that were significantly different"),
                  withSpinner(verbatimTextOutput("text_diff_level")),
                  fluidRow(column(withSpinner(dataTableOutput("diff_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(4, h4("Download significant"), downloadButton("download_diff_1", "Download as csv")),
                    column(4, h4("Download all"), downloadButton("download_diff_2", "Download as csv")),
                    column(4, h4("Total counts in each sample"), downloadButton("download_diff_3", "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_diff", width = "100%", height = "800px")),
                  uiOutput("diff_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_diff_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_diff_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_diff_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_diff_output_font_size"))
                  ),
                  downloadButton("download_boxplot_diff", "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_wilcox",
          sidebarLayout(
            sidebarPanel(
              h3("Wilcoxon Rank Sum test"),
              selectInput("input_wilcoxtest", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_wilcoxtest", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_wilcoxtest", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_wilcoxtest_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("wilcoxtest_pvalue","FDR or Pvalue", value = "0.05"),
              selectInput("wilcox_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_wilcoxtest_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4), selected = 1),
              radioButtons("wilcoxtest_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.wilcoxtest_plot_taxa_mode == 'selected'",
                numericInput("wilcoxtest_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_wilcoxtest_plot_labels", "Show volcano/heatmap labels", value = TRUE),
              selectInput("select_image_type_wilcoxtest", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_wilcoxtest", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups"),
                  withSpinner(verbatimTextOutput("text_wilcoxtest_level")),
                  fluidRow(column(withSpinner(dataTableOutput("wilcoxtest_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_wilcoxtest_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_wilcoxtest_2", label = "Download as csv")),
                    column(3, h4("Download relative frequency"), downloadButton(outputId = "download_result_wilcoxtest_3", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_wilcoxtest_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_wilcoxtest", width = "100%", height = "800px")),
                  uiOutput("wilcoxtest_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_wilcoxtest_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_wilcoxtest_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_wilcoxtest_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_wilcoxtest_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_wilcoxtest", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_ttest",
          sidebarLayout(
            sidebarPanel(
              h3("t-test: Two sample t-test"),
              selectInput("input_ttest", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_ttest", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_ttest", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_ttest_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("ttest_pvalue","FDR or Pvalue", value = "0.05"),
              selectInput("ttest_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_ttest_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4), selected = 1),
              radioButtons("ttest_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.ttest_plot_taxa_mode == 'selected'",
                numericInput("ttest_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_ttest_plot_labels", "Show volcano/heatmap labels", value = TRUE),
              selectInput("select_image_type_ttest", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_ttest", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups"),
                  withSpinner(verbatimTextOutput("text_ttest_level")),
                  fluidRow(column(withSpinner(dataTableOutput("ttest_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_ttest_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_ttest_2", label = "Download as csv")),
                    column(3, h4("Download relative frequency"), downloadButton(outputId = "download_result_ttest_3", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_ttest_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_ttest", width = "100%", height = "800px")),
                  uiOutput("ttest_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_ttest_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_ttest_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_ttest_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_ttest_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_ttest", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_metagenomeseq",
          sidebarLayout(
            sidebarPanel(
              h3("metagenomeSeq"),
              selectInput("input_RA_metagenomeseq", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_metagenomeseq", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_metagenomeseq", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_metagenomeseq_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("metagenomeseq_pvalue","FDR or Pvalue", value = "0.05"),
              selectInput("metagenomeseq_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_metagenomeseq_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4), selected = 1),
              radioButtons("metagenomeseq_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.metagenomeseq_plot_taxa_mode == 'selected'",
                numericInput("metagenomeseq_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_metagenomeseq_plot_labels", "Show volcano/heatmap labels", value = TRUE),
              selectInput("select_image_type_metagenomeseq", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_metagenomeseq", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups"),
                  withSpinner(verbatimTextOutput("text_metagenomeseq_level")),
                  fluidRow(column(withSpinner(dataTableOutput("metagenomeseq_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_metagenomeseq_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_metagenomeseq_2", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_metagenomeseq_3", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_metagenomeseq", width = "100%", height = "800px")),
                  uiOutput("metagenomeseq_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_metagenomeseq_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_metagenomeseq_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_metagenomeseq_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_metagenomeseq_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_metagenomeseq", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_deseq2",
          sidebarLayout(
            sidebarPanel(
              h3("DESeq2"),
              selectInput("input_RA_deseq2", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_deseq2", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_deseq2", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_deseq2_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("deseq2_pvalue","FDR or Pvalue", value = "0.05"),
              selectInput("deseq2_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_deseq2_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4), selected = 1),
              radioButtons("deseq2_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.deseq2_plot_taxa_mode == 'selected'",
                numericInput("deseq2_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_deseq2_plot_labels", "Show volcano/heatmap labels", value = TRUE),
              selectInput("select_image_type_deseq2", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_deseq2", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups"),
                  withSpinner(verbatimTextOutput("text_deseq2_level")),
                  fluidRow(column(withSpinner(dataTableOutput("deseq2_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_deseq2_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_deseq2_2", label = "Download as csv")),
                    column(3, h4("Download normalized count"), downloadButton(outputId = "download_result_deseq2_3", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_deseq2_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_deseq2", width = "100%", height = "800px")),
                  uiOutput("deseq2_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_deseq2_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_deseq2_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_deseq2_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_deseq2_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_deseq2", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_lefse",
          sidebarLayout(
            sidebarPanel(
              h3("Linear discriminant analysis (LDA) Effect Size (LEfSe)"),
              selectInput("input_RA_LEfSe", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_LEfSe", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_LEfSe", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_LEfSe_method", label = "Method", choices = list("BH"="BH", "holm"="holm", "hochberg"="hochberg", "hommel"="hommel", "bonferroni"="bonferroni", "BY"="BY", "none"="none"), selected = "BH"),
              numericInput("select_LEfSe_pvalue","kruskal.threshold", value = "0.05"),
              numericInput("select_LEfSe_threshold","lda.threshold", value = "2"),
              selectInput("select_LEfSe_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              selectInput("select_image_type_LEfSe", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_LEfSe", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups"),
                  withSpinner(verbatimTextOutput("text_LEfSe_level")),
                  fluidRow(column(withSpinner(dataTableOutput("LEfSe_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_LEfSe_1", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_LEfSe_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_LEfSe", width = "100%", height = "800px")),
                  fluidRow(
                    column(3, numericInput("Boxplot_LEfSe_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_LEfSe_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_LEfSe_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_LEfSe_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_LEfSe", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_maaslin3",
          sidebarLayout(
            sidebarPanel(
              h3("Microbiome Multivariable Associations with Linear Models"),
              selectInput("input_RA_MaAsLin3", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_MaAsLin3", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_MaAsLin3", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_MaAsLin3_normalization", label = "Normalization", choices = list("TSS - total sum scaling"="TSS", "CLR - centered log ratio"="CLR", "NONE"="NONE"), selected = "TSS"),
              selectInput("select_MaAsLin3_transformation", label = "Transformation", choices = list("LOG"="LOG", "PLOG"="PLOG", "NONE"="NONE"), selected = "TSS"),
              selectInput("select_MaAsLin3_correction", label = "Correction", choices = list("BH"="BH"), selected = "BH"),
              numericInput("select_MaAsLin3_pvalue","FDR corrected q-value", value = "0.1"),
              actionButton("action_MaAsLin3", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Results",
                  h3("Results"),
                  withSpinner(verbatimTextOutput("text_MaAsLin3_level")),
                  h3("Download results"),
                  downloadButton(outputId = "download_zip_MaAsLin3", label = "Download Output as ZIP")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_limma",
          sidebarLayout(
            sidebarPanel(
              h3("Limma-Voom"),
              selectInput("input_RA_limma", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_limma", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_limma", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_limma_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("limma_pvalue","FDR or Pvalue", value = "0.05"),
              selectInput("limma_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_limma_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4), selected = 1),
              radioButtons("limma_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.limma_plot_taxa_mode == 'selected'",
                numericInput("limma_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_limma_plot_labels", "Show volcano/heatmap labels", value = TRUE),
              selectInput("select_image_type_limma", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_limma", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups"),
                  withSpinner(verbatimTextOutput("text_limma_level")),
                  fluidRow(column(withSpinner(dataTableOutput("limma_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_limma_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_limma_2", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_limma_3", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_limma", width = "100%", height = "800px")),
                  uiOutput("limma_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_limma_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_limma_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_limma_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_limma_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_limma", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_edger",
          sidebarLayout(
            sidebarPanel(
              h3("edgeR"),
              selectInput("input_RA_edger", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_edger", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_edger", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_edger_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("edger_pvalue","FDR or Pvalue", value = "0.05"),
              selectInput("edger_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_edger_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Heatmap" = 3), selected = 1),
              radioButtons("edger_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.edger_plot_taxa_mode == 'selected'",
                numericInput("edger_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_edger_plot_labels", "Show heatmap labels", value = TRUE),
              selectInput("select_image_type_edger", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_edger", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups"),
                  withSpinner(verbatimTextOutput("text_edger_level")),
                  fluidRow(column(withSpinner(dataTableOutput("edger_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_edger_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_edger_2", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_edger_3", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_edger", width = "100%", height = "800px")),
                  uiOutput("edger_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_edger_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_edger_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_edger_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_edger_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_edger", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_ancombc2",
          sidebarLayout(
            sidebarPanel(
              h3("ANCOM-BC2"),
              selectInput("input_RA_ancombc2", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_ancombc2", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_ancombc2", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_ancombc2_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("ancombc2_pvalue","FDR or Pvalue", value = "0.05"),
              numericInput("ancombc2_prevalence", "Prevalence cut-off", value = 0.10, min = 0, max = 1, step = 0.05),
              selectInput("ancombc2_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_ancombc2_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4), selected = 1),
              radioButtons("ancombc2_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.ancombc2_plot_taxa_mode == 'selected'",
                numericInput("ancombc2_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_ancombc2_plot_labels", "Show volcano/heatmap labels", value = TRUE),
              selectInput("select_image_type_ancombc2", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_ancombc2", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups (ANCOM-BC2)"),
                  withSpinner(verbatimTextOutput("text_ancombc2_level")),
                  fluidRow(column(withSpinner(dataTableOutput("ancombc2_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_ancombc2_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_ancombc2_2", label = "Download as csv")),
                    column(3, h4("Download log-relative frequency"), downloadButton(outputId = "download_result_ancombc2_3", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_ancombc2_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_ancombc2", width = "100%", height = "800px")),
                  uiOutput("ancombc2_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_ancombc2_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_ancombc2_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_ancombc2_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_ancombc2_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_ancombc2", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_aldex2",
          sidebarLayout(
            sidebarPanel(
              h3("ALDEx2 (compositional)"),
              selectInput("input_RA_aldex2", label = "Selected input", choices = "No data loaded"),
              selectInput("group1_aldex2", label = "Select condition1 (Control)", choices = character()),
              selectInput("group2_aldex2", label = "Select condition2 (Test)", choices = character()),
              selectInput("select_aldex2_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("aldex2_pvalue","FDR or Pvalue", value = "0.05"),
              numericInput("aldex2_mc_samples", "Monte-Carlo samples (mc.samples)", value = 128, min = 16, step = 16),
              selectInput("aldex2_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("select_aldex2_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Volcano plot" = 3, "Heatmap" = 4), selected = 1),
              radioButtons("aldex2_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.aldex2_plot_taxa_mode == 'selected'",
                numericInput("aldex2_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_aldex2_plot_labels", "Show volcano/heatmap labels", value = TRUE),
              selectInput("select_image_type_aldex2", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_aldex2", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between two groups (ALDEx2)"),
                  withSpinner(verbatimTextOutput("text_aldex2_level")),
                  fluidRow(column(withSpinner(dataTableOutput("aldex2_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_aldex2_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_aldex2_2", label = "Download as csv")),
                    column(3, h4("Download log-relative frequency"), downloadButton(outputId = "download_result_aldex2_3", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_aldex2_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_aldex2", width = "100%", height = "800px")),
                  uiOutput("aldex2_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_aldex2_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_aldex2_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_aldex2_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_aldex2_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_aldex2", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_marker",
          sidebarLayout(
            sidebarPanel(
              h3("microbiomeMarker"),
              selectInput("input_RA_marker", label = "Selected input", choices = "No data loaded"),
              selectInput("marker_method", "Method",
                          choices = c("LEfSe" = "lefse", "ALDEx2" = "aldex", "ANCOM" = "ancom",
                                      "edgeR" = "edger", "DESeq2" = "deseq2", "metagenomeSeq" = "metagenomeseq"), selected = "lefse"),
              numericInput("marker_lda", "LDA score cut-off (LEfSe)", value = 2, min = 0, step = 0.5),
              numericInput("marker_pvalue", "p-value cut-off", value = 0.05, min = 0, max = 1, step = 0.01),
              radioButtons("marker_taxa_mode", "Significant markers in plot", c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel("input.marker_taxa_mode == 'selected'",
                numericInput("marker_top_n", "Number of significant markers in plot (largest |effect size|)", value = 25, min = 2, max = 100, step = 1)),
              selectInput("select_image_type_marker", label = "Output image format",
                          choices = image_format_choices, selected = ".jpg"),
              actionButton("action_microbiome_marker", "Submit")
            ),
            mainPanel(
              tabsetPanel(id = "marker_tabs", type = "tabs",
                tabPanel("Effect size",
                  verbatimTextOutput("text_marker"),
                  withSpinner(plotOutput("plot_marker_ef", height = "600px")),
                  fluidRow(
                    column(3, numericInput("marker_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("marker_output_width", label = h5("Figure width (in)"), value = 9, width = "300px")),
                    column(3, numericInput("marker_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("marker_output_font_size"))
                  ),
                  downloadButton("download_plot_marker_ef", "Download plot")
                ),
                tabPanel("Markers", withSpinner(dataTableOutput("marker_table")),
                  downloadButton("download_result_marker", "Download as csv"))
              )
            )
          )
        ),
        tabItem(tabName = "da_functional",
          sidebarLayout(
            sidebarPanel(
              h3("Functional prediction (PICRUSt2)"),
              helpText(HTML("Upload a PICRUSt2 <b>abundance table</b> below. Use a <b>*_descrip.tsv</b> file (columns: function, description, samples...) to get pathway/enzyme <b>names</b> automatically. Do NOT upload the ASV table here. Samples must match the loaded metadata.")),
              conditionalPanel("input.analysis_mode == 's16' && input.select_file_type == 'example_16s'",
                helpText(HTML("<b>16S Greengenes example active</b> - the greengenes2 PICRUSt2 table for the selected <b>Feature type</b> (MetaCyc / KO / EC) auto-loads with names; just click Submit (no upload needed)."))),
              conditionalPanel("input.analysis_mode != 's16' || input.select_file_type != 'example_16s'",
                fileInput("functional_file", "PICRUSt2 abundance table (TSV)", accept = c(".tsv", ".txt", ".csv"))),
              tags$div(style = "font-size:12px; margin-bottom:8px;",
                tags$b("Download an example and upload it as the abundance table above:"), br(),
                tags$b("16S example (greengenes2):"), br(),
				a(href="example_data/16S_ampliseq/greengenes2/picrust/METACYC_path_abun_unstrat_descrip.tsv", "MetaCyc pathway table (feature_type = MetaCyc)", download=NA, target="_blank"), br(),
				a(href="example_data/16S_ampliseq/greengenes2/picrust/KO_pred_metagenome_unstrat_descrip.tsv", "KO table (feature_type = KO)", download=NA, target="_blank"), br(),
                a(href="example_data/16S_ampliseq/greengenes2/picrust/EC_pred_metagenome_unstrat_descrip.tsv", "EC table (feature_type = EC)", download=NA, target="_blank"), br()
                ),
              selectInput("functional_method", "DA method",
                          choices = c("ALDEx2" = "ALDEx2", "DESeq2" = "DESeq2", "edgeR" = "edgeR",
                                      "LinDA" = "LinDA", "limma voom" = "limma voom", "Maaslin2" = "Maaslin2"), selected = "ALDEx2"),
              numericInput("functional_pvalue", "Adjusted p cut-off", value = 0.05, min = 0, max = 1, step = 0.01),
              selectInput("functional_feature_type", "Feature type", choices = c( "MetaCyc","KO", "EC"), selected = "MetaCyc"),
              selectInput("select_image_type_functional", label = "Output image format",
                          choices = image_format_choices, selected = ".jpg"),
              actionButton("action_functional_prediction", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Pathway plot",
                  verbatimTextOutput("text_functional"),
                  withSpinner(plotOutput("plot_functional", height = "650px")),
                  fluidRow(
                    column(3, numericInput("functional_output_height", label = h5("Figure height (in)"), value = 9, width = "300px")),
                    column(3, numericInput("functional_output_width", label = h5("Figure width (in)"), value = 12, width = "300px")),
                    column(3, numericInput("functional_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("functional_output_font_size"))
                  ),
                  downloadButton("download_plot_functional", "Download plot")
                ),
                tabPanel("Significant", withSpinner(dataTableOutput("functional_sig_table")),
                  downloadButton("download_result_functional_sig", "Download as csv")),
                tabPanel("All results", withSpinner(dataTableOutput("functional_all_table")),
                  downloadButton("download_result_functional_all", "Download as csv"))
              )
            )
          )
        ),
        tabItem(tabName = "da_kruskal",
          sidebarLayout(
            sidebarPanel(
              h3("Kruskal-Wallis test"),
              selectInput("input_kruskal_wallis_test", label = "Selected input", choices = "No data loaded"),
              selectInput("select_kruskal_wallis_test_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("kruskal_wallis_test_pvalue","FDR or Pvalue", value = "0.05"),
              radioButtons("kruskal_wallis_test_ad_hoc", "Post-hoc test", choices = c("Yes" = "Yes", "No" = "No"), selected = "No"),
              selectInput("kruskal_wallis_test_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("kruskal_wallis_test_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Heatmap" = 3), selected = 1),
              radioButtons("kruskal_wallis_test_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.kruskal_wallis_test_plot_taxa_mode == 'selected'",
                numericInput("kruskal_wallis_test_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_kruskal_wallis_test_plot_labels", "Show heatmap labels", value = TRUE),
              selectInput("select_image_type_kruskal_wallis_test", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_kruskal_wallis_test", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between multiple groups"),
                  withSpinner(verbatimTextOutput("text_kruskal_wallis_test_level")),
                  fluidRow(column(withSpinner(dataTableOutput("kruskal_wallis_test_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_kruskal_wallis_test_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_kruskal_wallis_test_2", label = "Download as csv")),
                    column(3, h4("Download relative frequency"), downloadButton(outputId = "download_result_kruskal_wallis_test_3", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_kruskal_wallis_test_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_kruskal_wallis_test", width = "100%", height = "1500px")),
                  uiOutput("kruskal_wallis_test_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_kruskal_wallis_test_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_kruskal_wallis_test_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_kruskal_wallis_test_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_kruskal_wallis_test_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_kruskal_wallis_test", label = "Download plot")
                )
              )
            )
          )
        ),
        tabItem(tabName = "da_anova",
          sidebarLayout(
            sidebarPanel(
              h3("Analysis of variance: ANOVA"),
              selectInput("input_anova", label = "Selected input", choices = "No data loaded"),
              selectInput("select_anova_pvalue", label = "Test correction", choices = list("Benjamini-Hochberg FDR" = "padj", "P-value" = "pvalue"), selected = "padj"),
              numericInput("anova_pvalue","FDR or Pvalue", value = "0.05"),
              radioButtons("anova_ad_hoc", "Post-hoc test", choices = c("Yes" = "Yes", "No" = "No"), selected = "No"),
              selectInput("anova_color_palette", label = "Colors", choices = list("RdYlBu"="RdYlBu", "RdYlGn"="RdYlGn", "BrBG"="BrBG", "PiYG"="PiYG", "PRGn"="PRGn", "PuOr"="PuOr", "RdBu"="RdBu", "RdGy"="RdGy", "Spectral"="Spectral", "Blues"="Blues", "Reds"="Reds", "Greens"="Greens", "Greys"="Greys", "Oranges"="Oranges", "Accent"="Accent", "Dark2"="Dark2","Paired"="Paired","Pastel1"="Pastel1","Pastel2"="Pastel2","Set1"="Set1","Set2"="Set2","Set3"="Set3"), selected = "RdYlBu"),
              radioButtons("anova_plot", "Types of plot", choices = c("Grouped box plot" = 1, "Individual box plot" = 2, "Heatmap" = 3), selected = 1),
              radioButtons("anova_plot_taxa_mode", "Significant taxa in plot", choices = c("All significant" = "all", "Selected number" = "selected"), selected = "all"),
              conditionalPanel(condition = "input.anova_plot_taxa_mode == 'selected'",
                numericInput("anova_plot_top_n", "Number of significant taxa in plot", value = 25, min = 2, max = 100, step = 1)),
              checkboxInput("show_anova_plot_labels", "Show heatmap labels", value = TRUE),
              selectInput("select_image_type_anova", label = "Output image format", choices = image_format_choices, selected = ".jpg"),
              actionButton("action_anova", "Submit")
            ),
            mainPanel(
              tabsetPanel(type = "tabs",
                tabPanel("Summary Table",
                  h3("Result - OTUs that were significantly different between multiple groups"),
                  withSpinner(verbatimTextOutput("text_anova_level")),
                  fluidRow(column(withSpinner(dataTableOutput("anova_table")), width = 12)),
                  hr(),
                  fluidRow(
                    column(3, h4("Download significant"), downloadButton(outputId = "download_result_anova_1", label = "Download as csv")),
                    column(3, h4("Download all"), downloadButton(outputId = "download_result_anova_2", label = "Download as csv")),
                    column(3, h4("Download relative frequency"), downloadButton(outputId = "download_result_anova_3", label = "Download as csv")),
                    column(3, h4("Total counts in each samples"), downloadButton(outputId = "download_result_anova_4", label = "Download as csv"))
                  )
                ),
                tabPanel("Plot",
                  h3("Plot"),
                  withSpinner(plotOutput("boxplot_anova", width = "100%", height = "1500px")),
                  uiOutput("anova_individual_plot_page_ui"),
                  fluidRow(
                    column(3, numericInput("Boxplot_anova_output_height", label = h5("Figure height (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_anova_output_width", label = h5("Figure width (up to 49 inches)"), value = 8, width = "300px")),
                    column(3, numericInput("Boxplot_anova_output_dpi", label = h5("Figure resolution (dpi:72 to 300)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("Boxplot_anova_output_font_size"))
                  ),
                  downloadButton(outputId = "download_Boxplot_anova", label = "Download plot")
                )
              )
            )
          )
        ),
        ## ---------------- Taxon presence / gene pangenome ----------------
        tabItem(tabName = "pangenome",
          sidebarLayout(
            sidebarPanel(
              h3("Taxon presence / Pangenome"),
              radioButtons("pangenome_source", "Input", choices = c("Generate from loaded taxonomic profile" = "taxonomy", "Upload gene matrix (pangenome)" = "genes"), selected = "taxonomy"),
              conditionalPanel("input.pangenome_source == 'taxonomy'",
                helpText("Uses the active taxonomic rank and QC selection for either 16S or Whole Metagenome Taxonomic Profiling. Every abundance above zero becomes 1; zero becomes 0. The generated taxon-by-sample CSV is available below. This describes taxon presence across samples.")),
              conditionalPanel("input.pangenome_source == 'genes'",
                fileInput("pangenome_file", "Gene presence/absence file (CSV/TSV)", accept = c(".csv", ".tsv", ".txt")),
                selectInput("pangenome_orientation", "Numeric matrix layout", choices = c("Gene rows, genome columns" = "features", "Genome rows, gene columns" = "genomes")),
                helpText("Roary/Panaroo files are detected automatically. Gene-level pangenomics uses actual gene clusters across genomes. The optional micropan package adds a Heaps-law fit.")),
              numericInput("pangenome_nperm", "Accumulation permutations", value = 100, min = 2, max = 9999, step = 10),
              numericInput("pangenome_seed", "Random seed", value = 2026, min = 1, step = 1),
              selectInput("pangenome_heatmap_scope", "Presence heatmap features", c("All taxa / gene clusters" = "all", "Top N most variable" = "topn"), selected = "topn"),
              conditionalPanel("input.pangenome_heatmap_scope == 'topn'", numericInput("pangenome_heatmap_top_n", "Top N most variable features", 50, min = 1, step = 10)),
              selectInput("pangenome_sample_order", "Heatmap and bar-chart sample order", c("Condition groups" = "condition", "Jaccard clustering" = "cluster", "Input order" = "input")),
              checkboxInput("pangenome_labels", "Show all sample / genome labels", FALSE),
              selectInput("select_image_type_pangenome", label = "Output image format",
                          choices = image_format_choices, selected = ".jpg"),
              actionButton("action_pangenome", "Submit")
            ),
            mainPanel(
              textOutput("pangenome_input_status"),
              tabsetPanel(type = "tabs",
                tabPanel("Accumulation",
                  verbatimTextOutput("text_pangenome"),
                  withSpinner(plotOutput("plot_pangenome_rare", height = "550px")),
                  fluidRow(
                    column(3, numericInput("pangenome_output_height", label = h5("Figure height (in)"), value = 7, width = "300px")),
                    column(3, numericInput("pangenome_output_width", label = h5("Figure width (in)"), value = 9, width = "300px")),
                    column(3, numericInput("pangenome_output_dpi", label = h5("Figure resolution (dpi)"), value = 300, width = "300px")),
                    column(3, md_font_size_input("pangenome_output_font_size"))
                  ),
                  downloadButton("download_plot_pangenome_rare", "Download plot")
                ),
                tabPanel("Core, shared and singleton composition",
                  withSpinner(plotOutput("plot_pangenome_comp", height = "550px")),
                  fluidRow(
                    column(3, numericInput("pangenome_composition_output_height", "Figure height (inches)", 7, min = 2, max = 49)),
                    column(3, numericInput("pangenome_composition_output_width", "Figure width (inches)", 9, min = 2, max = 49)),
                    column(3, numericInput("pangenome_composition_output_dpi", "Figure resolution (DPI)", 300, min = 72, max = 300)),
                    column(3, md_font_size_input("pangenome_composition_output_font_size", label = "Font size (% of default)", width = NULL))),
                  downloadButton("download_plot_pangenome_comp", "Download plot")
                ),
                tabPanel("More presence / absence figures", uiOutput("pangenome_more_figures")),
                tabPanel("Summary", withSpinner(dataTableOutput("pangenome_summary_table")),
                  downloadButton("download_result_pangenome_summary", "Download as csv")),
                tabPanel("Generated presence/absence matrix",
                  withSpinner(dataTableOutput("pangenome_presence_table")),
                  downloadButton("download_result_pangenome_presence", "Download as csv")),
                tabPanel("Feature occupancy",
                  withSpinner(dataTableOutput("pangenome_occupancy_table")),
                  downloadButton("download_result_pangenome_occupancy", "Download as csv")),
                tabPanel("Per-sample / genome summary",
                  withSpinner(dataTableOutput("pangenome_samples_table")),
                  downloadButton("download_result_pangenome_samples", "Download as csv")),
                tabPanel("Accumulation table",
                  withSpinner(dataTableOutput("pangenome_accumulation_table")),
                  downloadButton("download_result_pangenome_accumulation", "Download as csv")),
                tabPanel("Pairwise turnover",
                  withSpinner(dataTableOutput("pangenome_fluidity_table")),
                  downloadButton("download_result_pangenome_fluidity", "Download as csv")),
                tabPanel("Pairwise comparisons",
                  withSpinner(dataTableOutput("pangenome_pairwise_table")),
                  downloadButton("download_result_pangenome_pairwise", "Download as csv")),
                tabPanel("Gene-level model",
                  conditionalPanel("input.pangenome_source == 'genes'",
                    withSpinner(dataTableOutput("pangenome_heaps_table")),
                    downloadButton("download_result_pangenome_heaps", "Download as csv"))),
                tabPanel("Generation parameters",
                  withSpinner(dataTableOutput("pangenome_parameters_table")),
                  downloadButton("download_result_pangenome_parameters", "Download as csv"))
              )
            )
          )
        ),
        md_bulk_ui(),
        md_run_log_ui(),
        md_tp_ui(),
        md_session_ui()
      )
    )
  )
))
