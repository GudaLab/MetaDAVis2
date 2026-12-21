# Home, Run Log and Session Info use the VST-DAVis2 dashboard components.
source("scripts/ui_restyle.R", local = TRUE)
source("scripts/manual_ui.R", local = TRUE)
# The reference app uses shinyWidgets' unite/primary controls for submissions.
actionButton <- function(inputId, label, ...) {
  if (is.character(label) && length(label) == 1 && grepl("^(Submit|Load profile|Run analysis|Apply / preview filter)$", label))
    shinyWidgets::actionBttn(inputId, label, ..., style = "unite", color = "primary")
  else shiny::actionButton(inputId, label, ...)
}

md_tp_format_choices <- function() {
  catalog <- tp_profile_catalog()
  c(stats::setNames(catalog$id, catalog$label), "MEGAN / seven taxonomy columns + samples" = "megan",
    "Other database / TAXPASTA taxon IDs" = "taxpasta", "Other database / MetaPhlAn or Sylph clades" = "mpa",
    "Other database / native mOTUs" = "motus", "Other database / feature × samples" = "wide")
}
md_page_header <- function(title, glyph = "bacteria") {
  tags$div(class = "md-page-header", h2(icon(glyph), title), tags$span(class = "md-page-group", "MetaDAVis2"))
}

md_home_ui <- function() tabItem(tabName = "home",
  fluidRow(column(12, div(class = "md-hero", h1("MetaDAVis2"),
    p(class = "lead", "Metagenome Data Analysis and Visualization"),
    p("Analyze 16S nf-core/ampliseq and whole-metagenome nf-core/taxprofiler or MEGAN outputs in one R Shiny application. Explore abundance, diversity, community composition and differential abundance with downloadable figures, tables and a session run log."),
    div(class = "md-hero-actions",
      actionButton("home_go_start", "Start an analysis", icon = icon("play"), class = "btn-primary btn-lg"),
      actionButton("home_go_example", "Try the 16S example", icon = icon("flask"), class = "btn-default btn-lg"),
      actionButton("home_go_shotgun", "Try the shotgun example", icon = icon("bacteria"), class = "btn-default btn-lg"),
      actionButton("home_go_manual", "Read the manual", icon = icon("book-open"), class = "btn-default btn-lg"))))),
  fluidRow(
    valueBox("2", "Analysis workflows: 16S amplicon and shotgun taxonomic profiling", icon = icon("file-import"), color = "light-blue", width = 4),
    valueBox("9", "Bundled taxprofiler tables (60 samples each)", icon = icon("bacteria"), color = "green", width = 4),
    valueBox(textOutput("view_count", inline = TRUE), "Total views", icon = icon("users"), color = "teal", width = 4)),
  fluidRow(box(width = 12, title = "Workflow", status = "primary", solidHeader = TRUE,
    div(class = "md-flow",
      div(class = "step", tags$b("1. Load"), span("16S tables, merged shotgun profiles or bundled examples")),
      div(class = "arrow", HTML("&#10140;")),
      div(class = "step", tags$b("2. Inspect and filter"), span("Match sample metadata, select rank, filter abundance and prevalence")),
      div(class = "arrow", HTML("&#10140;")),
      div(class = "step", tags$b("3. Explore"), span("Abundance distributions, diversity, ordination and heatmaps")),
      div(class = "arrow", HTML("&#10140;")),
      div(class = "step", tags$b("4. Compare"), span("Differential abundance and effect-size/multivariable models")),
      div(class = "arrow", HTML("&#10140;")),
      div(class = "step", tags$b("5. Export"), span("Figures, tables, annotated R objects, bulk ZIP and Run Log"))))),
  fluidRow(
    box(width = 6, title = "Core workflow", status = "primary", solidHeader = TRUE,
      tags$ul(class = "md-feature-list", tags$li(tags$b("16S:"), " QIIME2/ampliseq and taxonomy/count tables."),
        tags$li(tags$b("Explore:"), " QC, distributions, alpha/beta diversity, PCA, t-SNE, UMAP, correlations and heatmaps."),
        tags$li(tags$b("Compare:"), " Differential abundance, LEfSe, MaAsLin3, classification and networks."))),
    box(width = 6, title = HTML("Whole metagenome <span class='md-badge-new'>NEW</span>"), status = "success", solidHeader = TRUE,
      tags$ul(class = "md-feature-list", tags$li(tags$b("Profiles:"), " TAXPASTA (Kraken2, KrakenUniq, Centrifuge, DIAMOND, Kaiju, mOTUs), native MetaPhlAn/Sylph merged tables and MEGAN taxonomy/count tables."),
        tags$li(tags$b("Inputs:"), " Bundled examples or uploaded merged tables and metadata."),
        tags$li(tags$b("Measurement scale:"), " Counts and relative abundance are tracked; method choices follow the input type.")))),
  fluidRow(
    box(width = 6, title = "Quick start", status = "primary", solidHeader = TRUE,
      tags$ol(class = "md-feature-list", tags$li("Choose an analysis type in the sidebar or try either example above."),
        tags$li("Load the data and choose the grouping column and taxonomic rank."),
        tags$li("Inspect the import summary, then run downstream analyses from the sidebar."),
        tags$li("Review progress and parameters in Run Log. Export completed results from Bulk Download."))),
    box(width = 6, title = "Run MetaDAVis2 locally", status = "primary", solidHeader = TRUE,
      p("Install dependencies once, then launch the application from its directory:"),
      tags$pre("Rscript scripts/install_packages.R\nR -e \"shiny::runApp('.', launch.browser = TRUE)\""),
      p("Use --all with the installer for optional analysis engines. Session Info reports installed versions. Application startup does not install or update packages."))),
  fluidRow(
    box(width = 7, title = "Previous version (MetaDAVis)", status = "primary", solidHeader = TRUE,
      p("MetaDAVis2 extends MetaDAVis. Citation for the previous version:"),
      p("Jagadesan S, Guda C (2025). MetaDAVis: An R shiny application for metagenomic data analysis and visualization. PLoS ONE 20(4): e0319949. ",
        a(href = "https://doi.org/10.1371/journal.pone.0319949", target = "_blank", "doi:10.1371/journal.pone.0319949")),
      p(tags$b("Previous web app: "), a(href = "https://www.gudalab-rtools.net/MetaDAVis", target = "_blank", "MetaDAVis"))),
    box(width = 5, title = "Contact", status = "primary", solidHeader = TRUE,
      p(tags$b("Developed and maintained by")), p("Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center."),
      p(a(href = "https://www.gudalab-rtools.net", target = "_blank", "Gudalab-Rtools")),
      p("Questions and bug reports: ", a(href = "https://github.com/GudaLab", target = "_blank", "GitHub (GudaLab)")))))

md_tp_ui <- function() tabItem(tabName = "tp_upload", md_page_header("Load taxprofiler / MEGAN results", "upload"),
  sidebarLayout(sidebarPanel(
    radioButtons("tp_source", "Data source", c("GSE113540 taxprofiler example" = "example", "MEGAN whole-metagenome example" = "megan_example", "Upload merged table" = "upload")),
    conditionalPanel("input.tp_source != 'upload'", selectInput("tp_profile", "Profiler / database", choices = character())),
    conditionalPanel("input.tp_source == 'upload'",
      fileInput("tp_file", "Merged profiler table", accept = c(".tsv", ".txt", ".csv")),
      selectInput("tp_format", "Table format / profiler / database", md_tp_format_choices(), selected = "kraken2_k2_standard.tsv"),
      conditionalPanel("['taxpasta','mpa','motus','wide','megan'].indexOf(input.tp_format) >= 0",
        radioButtons("tp_abundance", "Measurement scale", c("Sequencing counts" = "counts", "Relative abundance" = "relative"))),
      helpText("Named profiler/database choices set the parser and measurement scale automatically. Upload the corresponding merged table."),
      conditionalPanel("input.tp_format == 'megan'", helpText("MEGAN tables contain Level_1–Level_7 (or Kingdom–Species) followed by sample abundances. Upload matching metadata; a separate taxonomy map is unnecessary.")),
      fileInput("tp_taxonomy", "Taxonomy map (for TAXPASTA rank aggregation)", accept = c(".tsv", ".csv"))),
    conditionalPanel("input.tp_source == 'upload'", fileInput("tp_meta", "Sample metadata (first column = sample ID)", accept = c(".tsv", ".txt", ".csv"))),
    selectInput("tp_group", "Metadata column for condition groups", choices = "Condition"),
    helpText("Choose any metadata column. Its values become Condition for every downstream analysis; lowercase condition and uppercase Condition are both accepted."),
    selectInput("tp_rank", "Taxonomic rank", choices = c(tp_levels, "Feature"), selected = "Species"),
    actionButton("tp_action", "Load profile", icon = icon("play")),
    helpText("Select one profiler and database per analysis. Profile suffixes are matched to metadata IDs. Fractional abundances stay fractional.")),
    mainPanel(
      box(width = 12, title = "Import summary", status = "primary", solidHeader = TRUE, verbatimTextOutput("tp_summary")),
      box(width = 12, title = "Available profiles", status = "success", solidHeader = TRUE, DTOutput("tp_profiles")),
      box(width = 12, title = "Active abundance table", status = "success", solidHeader = TRUE, downloadButton("tp_download_abundance", "Download abundance.csv"), DTOutput("tp_preview")),
      box(width = 12, title = "Metadata and sample matching", status = "success", solidHeader = TRUE, DTOutput("tp_metadata"), DTOutput("tp_sample_map")),
      box(width = 12, title = "Example files", status = "primary", solidHeader = TRUE,
        a(href = "example_data/Megan_WGS_output.tsv", "MEGAN whole-metagenome taxonomy and counts", download = NA), br(),
        a(href = "example_data/Megan_WGS_metadata.tsv", "MEGAN sample metadata", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/metaphlan/metaphlan_metaphlan_vJun23_combined_reports.txt", "MetaPhlAn merged profiles", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/sylph/sylph_sylph_gtdb_r226_combined_reports.tsv", "Sylph merged profiles", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/motus/motus_motus_db_combined_reports.txt", "mOTUs native merged counts", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/kraken2/kraken2_k2_standard.tsv", "Kraken2 TAXPASTA counts", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/krakenuniq/krakenuniq_ku_standard.tsv", "KrakenUniq TAXPASTA counts", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/centrifuge/centrifuge_centrifuge_phv.tsv", "Centrifuge TAXPASTA counts", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/kaiju/kaiju_kaiju_refseq.tsv", "Kaiju TAXPASTA counts", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/diamond/diamond_nr.tsv", "DIAMOND TAXPASTA counts", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/motus/motus_motus_db.tsv", "mOTUs TAXPASTA counts", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/metadata.tsv", "Metadata", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/taxonomy.tsv", "Offline NCBI taxonomy map", download = NA), br(),
        a(href = "example_data/taxprofiler/GSE113540/manifest.tsv", "File provenance and checksums", download = NA)))))

source("scripts/ecology_pages_ui.R", local = TRUE)

md_session_ui <- function() tabItem(tabName = "sessioninfo", md_page_header("Session Info", "circle-info"),
  fluidRow(box(width = 12, title = "R session", status = "primary", solidHeader = TRUE,
    shinyWidgets::downloadBttn("download_sess", "Download session-info.txt", style = "unite", color = "primary"),
    verbatimTextOutput("sess"))))

md_bulk_ui <- function() tabItem(tabName = "bulk", md_page_header("Bulk Downloads", "download"),
  fluidRow(
    box(id = "bulk_settings_box", width = 4, title = "Bulk Results Download", status = "primary", solidHeader = TRUE,
      selectInput("bulk_image_type", "Image format", choices = c("JPG" = ".jpg", "PNG" = ".png", "TIFF" = ".tiff", "PDF" = ".pdf", "SVG" = ".svg", "BMP" = ".bmp", "EPS" = ".eps", "PS" = ".ps"), selected = ".jpg"),
      numericInput("bulk_image_dpi", "Image resolution (dpi)", value = 300, min = 72, max = 600, step = 50),
      helpText("Includes every available figure view and page from completed analyses, including unselected plot types in dropdowns and radio buttons. Submit each analysis method you want to include first."),
      helpText("Each figure keeps its export dimensions. Raster formats use the selected dpi; PDF, SVG, EPS and PS are vector. Tables are written as CSV."),
      shinyWidgets::actionBttn("prepare_bulk", "Download completed results ZIP", style = "unite", color = "primary", icon = icon("download"), block = TRUE),
      shinyjs::hidden(div(id = "download_bulk_wrap", style = "margin-top: 8px;",
        shinyWidgets::downloadBttn("download_bulk_results", "Download the ZIP again", style = "unite", color = "success", size = "sm", block = TRUE)))),
    box(id = "bulk_progress_box", width = 8, title = "Progress", status = "primary", solidHeader = TRUE,
      div(class = "progress md-bulk-track", div(id = "md_bulk_bar", class = "progress-bar progress-bar-info", role = "progressbar",
        `aria-valuenow` = "0", `aria-valuemin` = "0", `aria-valuemax` = "100", style = "width: 0%; min-width: 3em;", "0%")),
      tags$b("Status"), tags$pre(id = "md_bulk_status", class = "md-bulk-status", "Idle\nNo bulk download has started."),
      tags$b("Available completed outputs"), verbatimTextOutput("bulk_download_summary"),
      p(class = "help-block", "The ZIP holds every completed figure and table, bulkExportLog.txt, MetaDAVis2_run_log.txt and sessionInfo.txt."))),
  fluidRow(box(id = "bulk_sections_box", width = 12, title = "Included Analysis Sections", status = "success", solidHeader = TRUE, collapsible = TRUE,
    shinyWidgets::actionBttn("refresh_bulk_download_table", "Refresh table", style = "unite", color = "primary", icon = icon("refresh"), size = "sm"), br(), br(),
    withSpinner(DTOutput("bulk_download_table")))),
  fluidRow(
    box(id = "bulk_object_box", width = 4, title = "Processed microbiome object", status = "primary", solidHeader = TRUE,
      selectInput("bulk_object_stage", "Analysis step", choices = c("Active data" = "active", "Loaded raw data" = "raw")),
      helpText("Prepare a TreeSummarizedExperiment RDS with taxonomy, sample metadata and correctly labelled count/relative-abundance assays."),
      shinyWidgets::actionBttn("prepare_object", "Prepare and download .rds object", style = "unite", color = "primary", icon = icon("box-archive"), block = TRUE),
      shinyjs::hidden(div(id = "download_object_wrap", style = "margin-top: 8px;",
        shinyWidgets::downloadBttn("download_bulk_object", "Download the object again", style = "unite", color = "success", size = "sm", block = TRUE)))),
    box(id = "bulk_inventory_box", width = 8, title = "Export inventory", status = "primary", solidHeader = TRUE, collapsible = TRUE, collapsed = TRUE,
      helpText("Every figure and table each completed page adds to the ZIP."), verbatimTextOutput("export_inventory"))))

md_guide_ui <- function() tabItem(tabName = "guide", md_page_header("Guide", "book-open"),
  fluidRow(box(width = 12, title = "Loading whole-metagenome data", status = "primary", solidHeader = TRUE,
    p("Choose Whole Metagenome Taxonomic Profiling, then Load taxprofiler / MEGAN results. Pick the bundled GSE113540 or MEGAN example, or upload a merged table with metadata. Click Load profile after changing the profiler, rank or grouping column."),
    p("TAXPASTA taxon IDs need a taxonomy map to aggregate direct assignments into their selected ancestor. Without a map choose Feature. MetaPhlAn and Sylph import exactly one terminal rank, so parent and child clades are never counted together. Native mOTUs supports Species or Feature."),
    p("Metadata sample IDs must be unique. Exact IDs are preferred; profiler and database suffixes are matched to the longest known sample ID. Additional metadata columns are kept for ecological and multivariable models."),
    p("Relative-abundance profiles support distributions, Shannon/Simpson diversity, ordination, core microbiome and abundance-compatible comparisons. Count-only methods, count richness estimates and DMM require sequencing counts."),
    p("Community ecology follows Effect size & multivariable and has a separate submenu for each method. Each page uses the active dataset and shows whether QC filters are applied, retains its own results, and provides multiple figures, tables and figure-size settings. Core and ecology tools also accept loaded 16S data."),
    p("Community typing is exploratory. Read community membership alongside posterior assignment probabilities and the selected model criterion."),
    p("The upload Table format selector lists every bundled profiler/database and automatically selects its parser and measurement scale. Custom formats remain available for other databases."),
    p("Taxon presence / Pangenome works with both 16S and whole-metagenome profiles. By default it generates a taxon-by-sample matrix at the active rank: abundance above zero is 1, and zero is 0. Active QC filters apply. Download the generated CSV, accumulation and occupancy results directly or through Bulk Download. These taxon summaries do not infer gene content. Choose Upload gene matrix for gene-cluster pangenomics; a gene-level Heaps model additionally needs the optional micropan package."),
    p("The whole-metagenome menu omits phylogenetic diversity and PICRUSt2 predictions because taxonomic profiles do not supply the required trees or 16S predictions. Count-only marker discovery and DMM are hidden for relative-abundance profiles."),
    p("SIMPER describes taxon contributions to Bray-Curtis dissimilarity; it is not a differential-abundance test. Profiler agreement compares matching samples using Mantel and PROTEST without assuming matching taxa across GTDB and NCBI taxonomies. Agreement does not establish accuracy."),
    p("Bulk Download prepares the completed-results ZIP with live progress and starts the download automatically. The same file can be downloaded again. You can also prepare an annotated TreeSummarizedExperiment object from active or raw data. Session Info provides the R session report."))),
  fluidRow(box(width = 12, title = "Downstream analysis packages", status = "success", solidHeader = TRUE,
    DTOutput("package_status"))))

md_run_log_ui <- function()       tabItem(
        tabName = "runlog",
        md_page_header("Run Log", "clock-rotate-left"),
        fluidRow(column(width = 12,
          tags$style(HTML("
              .metadavis-console-note { color: #555555; margin-bottom: 8px; }
              .metadavis-console-toolbar {
                display: flex; flex-wrap: wrap; align-items: center; gap: 8px 16px;
                margin-bottom: 8px;
              }
              .metadavis-console-toolbar label { font-weight: normal; margin: 0; cursor: pointer; }
              .metadavis-console-toolbar input[type='checkbox'] { margin: 0 4px 0 0; vertical-align: -1px; }
              .metadavis-console-toolbar select { width: auto; display: inline-block; }
              .metadavis-console-toolbar .metadavis-console-count { color: #6e7781; font-size: 12px; margin-left: auto; }
              .metadavis-console-legend { font-size: 12px; color: #555555; margin-bottom: 6px; }
              .metadavis-console-legend span { margin-right: 14px; white-space: nowrap; }
              .metadavis-console-legend span::before {
                content: ''; display: inline-block; width: 9px; height: 9px; border-radius: 2px;
                margin-right: 5px; vertical-align: 0; background: currentColor;
              }
              .metadavis-console {
                height: 520px; overflow: auto; margin: 0;
                background: #fbfbfb; color: #1f1f1f;
                border: 1px solid #d0d7de; border-radius: 4px; padding: 8px 12px;
                font-family: Consolas, 'Lucida Console', Menlo, Monaco, 'Courier New', monospace;
                font-size: 12.5px; line-height: 1.45;
                white-space: pre-wrap; word-break: break-word; overflow-wrap: anywhere;
              }
              .metadavis-console.nowrap { white-space: pre; word-break: normal; overflow-wrap: normal; }
              .metadavis-console:focus { outline: 2px solid #2fa4e7; outline-offset: 1px; }
              .metadavis-console .cl { min-height: 1.45em; }
              .cl-cmd { color: #0451a5; }
              .cl-out { color: #1f1f1f; }
              .cl-message { color: #a3420b; }
              .cl-warning { color: #8a5a00; }
              .cl-error { color: #c62828; font-weight: 600; background: #fdecea; }
              .cl-success { color: #1a7f37; }
              .cl-click { color: #1a7f37; font-weight: 600; }
              .cl-nav { color: #6f42c1; }
              .cl-event { color: #57606a; }
              .cl-info { color: #6e7781; font-style: italic; }
              .metadavis-console.filter-actions .cl:not(.cl-click):not(.cl-nav):not(.cl-event):not(.cl-success):not(.cl-error) { display: none; }
              .metadavis-console.filter-commands .cl:not(.cl-cmd):not(.cl-click) { display: none; }
              .metadavis-console.filter-issues .cl:not(.cl-warning):not(.cl-error) { display: none; }
            ")),
          tags$script(HTML("
              (function() {
                var MAX_LINES = 20000;
                function box() { return document.getElementById('metadavis-console'); }
                function autoScrollOn() {
                  var el = document.querySelector('.metadavis-console-autoscroll');
                  return !el || el.checked;
                }
                function nearBottom(el) {
                  return el.clientHeight === 0 || el.scrollHeight - el.scrollTop - el.clientHeight < 40;
                }
                function scrollToEnd() {
                  var el = box();
                  if (el && autoScrollOn()) { el.scrollTop = el.scrollHeight; }
                }
                function updateCount() {
                  var el = box();
                  var counter = document.querySelector('.metadavis-console-count');
                  if (el && counter) { counter.textContent = el.childElementCount.toLocaleString() + ' lines'; }
                }
                function append(msg) {
                  var el = box();
                  if (!el || !msg || !msg.entries) { return; }
                  var follow = nearBottom(el);
                  var frag = document.createDocumentFragment();
                  for (var i = 0; i < msg.entries.length; i++) {
                    var entry = msg.entries[i];
                    var line = document.createElement('div');
                    line.className = 'cl cl-' + (entry.t || 'out');
                    line.textContent = entry.x;
                    frag.appendChild(line);
                  }
                  el.appendChild(frag);
                  var extra = el.childElementCount - MAX_LINES;
                  while (extra-- > 0) { el.removeChild(el.firstChild); }
                  updateCount();
                  if (follow) { scrollToEnd(); }
                }
                function register() { Shiny.addCustomMessageHandler('metadavis_console_append', append); }
                if (window.Shiny && Shiny.addCustomMessageHandler) { register(); }
                else { $(document).one('shiny:connected', register); }
          
                $(document).on('change', '.metadavis-console-autoscroll', scrollToEnd);
                $(document).on('change', '.metadavis-console-wrap', function() {
                  $('#metadavis-console').toggleClass('nowrap', !this.checked);
                });
                $(document).on('change', '.metadavis-console-filter', function() {
                  var el = $('#metadavis-console');
                  el.removeClass('filter-actions filter-commands filter-issues');
                  if (this.value !== 'all') { el.addClass('filter-' + this.value); }
                  scrollToEnd();
                });
                $(document).on('click', '.metadavis-console-clear', function() {
                  var el = box();
                  if (el) { el.innerHTML = ''; updateCount(); }
                });
                $(document).on('shown.bs.tab', scrollToEnd);
              })();
            ")),
          fluidRow(
              box(width = 4,
                  h4("Current Run"),
                  shiny::tags$b("Section"),
                  verbatimTextOutput("run_log_current_section"),
                  shiny::tags$b("Action"),
                  verbatimTextOutput("run_log_current_action"),
                  shiny::tags$b("Status"),
                  verbatimTextOutput("run_log_current_status"),
                  shiny::tags$b("Started"),
                  verbatimTextOutput("run_log_current_started"),
                  shiny::tags$b("Finished"),
                  verbatimTextOutput("run_log_current_finished")
              ),
              box(width = 8,
                  h4("Progress"),
                  uiOutput("run_log_progress_ui"),
                  div(class = "md-cancel-row",
                    shinyjs::disabled(shinyWidgets::actionBttn("cancel_job", "Cancel running analysis", style = "bordered", color = "danger", icon = icon("stop"), size = "sm")),
                    span(class = "help-block", textOutput("background_status", inline = TRUE))),
                  shiny::tags$b("Running status"),
                  verbatimTextOutput("run_log_current_detail"),
                  shiny::tags$b("Latest selected parameters"),
                  verbatimTextOutput("run_log_latest_params")
              )
            ),
          fluidRow(
              box(width = 12,
                  h4("Live Console"),
                  tags$p(
                    class = "metadavis-console-note",
                    "Everything this session does, as it happens: menu and sub-tab changes, button clicks with the selected parameters, the R commands each analysis runs, and the output, messages, warnings and errors shown in the R/RStudio console. The full log is included as MetaDAVis2_run_log.txt in the Bulk Download ZIP."
                  ),
                  tags$div(
                    class = "metadavis-console-toolbar",
                    tags$label(tags$input(type = "checkbox", class = "metadavis-console-autoscroll", checked = NA), "Auto-scroll"),
                    tags$label(tags$input(type = "checkbox", class = "metadavis-console-wrap", checked = NA), "Wrap long lines"),
                    tags$select(
                      class = "form-control input-sm metadavis-console-filter",
                      `aria-label` = "Show lines",
                      tags$option(value = "all", "Show everything"),
                      tags$option(value = "actions", "Clicks, navigation and status"),
                      tags$option(value = "commands", "Commands only"),
                      tags$option(value = "issues", "Warnings and errors")
                    ),
                    tags$button(
                      type = "button",
                      class = "btn btn-default btn-sm metadavis-console-clear",
                      title = "Clears the screen only; the downloaded log keeps every line.",
                      icon("eraser"), "Clear screen"
                    ),
                    downloadButton("run_console_download", "Download log (.txt)", class = "btn-sm"),
                    tags$span(class = "metadavis-console-count", "0 lines")
                  ),
                  tags$div(
                    class = "metadavis-console-legend",
                    tags$span(class = "cl-cmd", "Command"),
                    tags$span(class = "cl-out", "Output"),
                    tags$span(class = "cl-message", "Message"),
                    tags$span(class = "cl-warning", "Warning"),
                    tags$span(class = "cl-error", style = "background: none;", "Error"),
                    tags$span(class = "cl-click", "Button click"),
                    tags$span(class = "cl-nav", "Navigation"),
                    tags$span(class = "cl-event", "Run status")
                  ),
                  tags$div(id = "metadavis-console", class = "metadavis-console", role = "log", tabindex = "0")
              )
            ),
          fluidRow(
              box(width = 12,
                  h4("Run History"),
                  downloadButton("download_run_log", "Download run-log.csv"),
                  withSpinner(dataTableOutput("run_log_table"))
              )
            ),
          fluidRow(
              box(width = 6,
                  h4("Selected Run Parameters"),
                  verbatimTextOutput("run_log_selected_params")
              ),
              box(width = 6,
                  h4("Selected Run Messages"),
                  verbatimTextOutput("run_log_selected_message")
              )
            )
        ))
      )

