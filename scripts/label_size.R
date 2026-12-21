## Font size control for figures
## ------------------------------------------------------------------------------
## Every figure panel has a "Font size (%)" box next to its height / width / dpi
## boxes. 100 keeps the figure exactly as drawn. Other values scale every piece of
## text in a ggplot figure: axis text and titles, legend text and titles, facet
## strips, plot titles and captions, and in-plot labels (geom_text / geom_label,
## ggrepel labels, p-value annotations). The scaling is applied when the figure is
## shown and when it is saved (single download and Bulk Download), so changing it
## never re-runs an analysis. Works with ggplot2 3.x and 4.x and with patchwork.

md_font_size_default <- 100

# UI box placed beside "Figure height / width / resolution".
md_font_size_input <- function(id, value = md_font_size_default, width = "300px",
                               label = shiny::h5("Font size (% of default)")) {
  shiny::numericInput(id, label = label, value = md_font_pct(value),
                      min = 25, max = 400, step = 10, width = width)
}

# Sanitise the box value: blank or invalid -> 100; limited to 25-400 %.
md_font_pct <- function(x, default = md_font_size_default) {
  x <- suppressWarnings(as.numeric(x))
  if (!length(x) || is.na(x[1]) || !is.finite(x[1]) || x[1] <= 0) return(default)
  min(400, max(25, x[1]))
}

# Main entry point: returns the figure with all text scaled by pct / 100.
# Figures that are not ggplot objects (base graphics, grobs, plotly) are returned
# unchanged, and any failure falls back to the unscaled figure.
md_scale_plot_text <- function(plot, pct) {
  f <- md_font_pct(pct) / 100
  if (abs(f - 1) < 1e-9) return(plot)
  tryCatch(md_scale_text_object(plot, f), error = function(e) plot)
}

# Base-graphics figures (e.g. the phylogenetic tree) take a cex value instead.
md_scale_cex <- function(cex, pct) {
  if (is.null(cex)) return(cex)
  v <- suppressWarnings(as.numeric(cex))
  if (!length(v) || is.na(v[1])) return(cex)
  v[1] * md_font_pct(pct) / 100
}

md_scale_text_object <- function(x, f) {
  if (is.null(x)) return(x)
  if (inherits(x, "patchwork")) return(md_scale_patchwork(x, f))
  if (inherits(x, "ggplot")) return(md_scale_ggplot(x, f))
  # a plain list of figures (e.g. paged differential plots)
  if (is.list(x) && !is.data.frame(x) &&
      !inherits(x, c("gg", "grob", "gtable", "gTree", "recordedplot", "htmlwidget", "S7_object"))) {
    out <- lapply(x, md_scale_text_object, f = f)
    attributes(out) <- attributes(x)
    return(out)
  }
  x
}

## --- property access that works for ggplot2 3.x (S3 lists) and 4.x (S7) ---------
md_gg_get <- function(p, name) {
  if (inherits(p, "S7_object")) {
    v <- tryCatch(S7::prop(p, name), error = function(e) NULL)
    if (!is.null(v)) return(v)
  }
  tryCatch(p[[name]], error = function(e) NULL)
}

md_gg_set <- function(p, name, value) {
  if (inherits(p, "S7_object")) {
    ok <- tryCatch({ S7::prop(p, name) <- value; TRUE }, error = function(e) FALSE)
    if (ok) return(p)
  }
  p[[name]] <- value
  p
}

md_el_prop <- function(el, name) {
  if (inherits(el, "S7_object")) {
    v <- tryCatch(S7::prop(el, name), error = function(e) NULL)
    if (!is.null(v)) return(v)
  }
  tryCatch(el[[name]], error = function(e) NULL)
}

md_is_element_text <- function(el) inherits(el, c("element_text", "ggplot2::element_text"))
md_is_element_geom <- function(el) inherits(el, c("element_geom", "ggplot2::element_geom"))

md_abs_size <- function(s) is.numeric(s) && length(s) == 1 && is.finite(s) && !inherits(s, "rel")

# The plot's complete theme (the plot's own theme on top of the session default).
md_complete_theme <- function(p) {
  pt <- tryCatch(utils::getFromNamespace("plot_theme", "ggplot2"), error = function(e) NULL)
  th <- if (is.function(pt)) tryCatch(pt(p), error = function(e) NULL) else NULL
  if (is.null(th)) {
    own <- md_gg_get(p, "theme")
    th <- tryCatch(if (length(own)) ggplot2::theme_get() + own else ggplot2::theme_get(),
                   error = function(e) ggplot2::theme_get())
  }
  th
}

## --- ggplot ----------------------------------------------------------------------
md_scale_ggplot <- function(p, f) {
  th <- md_complete_theme(p)
  els <- list()
  for (nm in names(th)) {
    el <- th[[nm]]
    if (md_is_element_text(el)) {
      s <- md_el_prop(el, "size")
      if (md_abs_size(s)) els[[nm]] <- ggplot2::element_text(size = s * f)
    } else if (identical(nm, "geom") && md_is_element_geom(el)) {
      # ggplot2 >= 4.0: default size of text geoms follows theme(geom = element_geom(fontsize))
      # element_geom() stores fontsize in mm but takes it in pt
      fs <- md_el_prop(el, "fontsize")
      if (md_abs_size(fs)) els[["geom"]] <- ggplot2::element_geom(fontsize = fs * f * ggplot2::.pt)
    }
  }
  if (length(els)) p <- p + do.call(ggplot2::theme, els)
  md_scale_text_layers(p, f)
}

# In-plot text layers. Layers are copied before they are changed, so the cached
# figure is never modified (re-rendering never compounds the scaling).
md_text_geom_classes <- c("GeomText", "GeomLabel", "GeomTextRepel", "GeomLabelRepel",
                          "GeomTextpath", "GeomLabelpath", "GeomRichText", "GeomTextBox")

md_scale_text_layers <- function(p, f) {
  layers <- md_gg_get(p, "layers")
  if (!length(layers)) return(p)
  plot_mapping <- names(md_gg_get(p, "mapping"))
  changed <- FALSE
  for (i in seq_along(layers)) {
    ly <- layers[[i]]
    geom_cls <- class(ly$geom)
    aes_upd <- NULL
    geom_upd <- NULL
    if (any(geom_cls %in% md_text_geom_classes)) {
      size_mapped <- "size" %in% c(names(ly$mapping), if (isTRUE(ly$inherit.aes)) plot_mapping)
      if (!size_mapped) {
        s <- ly$aes_params$size
        if (is.null(s)) s <- ly$geom$default_aes$size   # numeric in ggplot2 3.x; theme-driven in 4.x
        if (md_abs_size(s)) aes_upd <- list(size = s * f)
      }
    }
    # ggsignif / ggpubr significance brackets (stat_compare_means(comparisons = ),
    # geom_signif, geom_bracket) keep their label size in "textsize" / "label.size",
    # set either as a fixed aesthetic, a geom parameter or the geom default.
    bracket_key <- if ("GeomSignif" %in% geom_cls) "textsize" else if ("GeomBracket" %in% geom_cls) "label.size" else NULL
    if (!is.null(bracket_key) && !bracket_key %in% c(names(ly$mapping), if (isTRUE(ly$inherit.aes)) plot_mapping)) {
      if (md_abs_size(ly$aes_params[[bracket_key]])) {
        aes_upd <- c(aes_upd, stats::setNames(list(ly$aes_params[[bracket_key]] * f), bracket_key))
      } else if (md_abs_size(ly$geom_params[[bracket_key]])) {
        geom_upd <- stats::setNames(list(ly$geom_params[[bracket_key]] * f), bracket_key)
      } else if (md_abs_size(ly$geom$default_aes[[bracket_key]])) {
        aes_upd <- c(aes_upd, stats::setNames(list(ly$geom$default_aes[[bracket_key]] * f), bracket_key))
      }
    }
    if (!is.null(aes_upd) || !is.null(geom_upd)) {
      new_ly <- ggplot2::ggproto(NULL, ly)
      if (!is.null(aes_upd))  new_ly$aes_params  <- utils::modifyList(as.list(ly$aes_params), aes_upd)
      if (!is.null(geom_upd)) new_ly$geom_params <- utils::modifyList(as.list(ly$geom_params), geom_upd)
      layers[[i]] <- new_ly
      changed <- TRUE
    }
  }
  if (changed) p <- md_gg_set(p, "layers", layers)
  p
}

## --- patchwork ---------------------------------------------------------------------
md_scale_patchwork <- function(p, f) {
  patches <- tryCatch(p$patches, error = function(e) NULL)
  if (is.null(patches)) patches <- attr(p, "patches")
  if (!is.null(patches) && length(patches$plots)) {
    patches$plots <- lapply(patches$plots, md_scale_text_object, f = f)
    ann_theme <- patches$annotation$theme
    if (length(ann_theme)) {
      for (nm in names(ann_theme)) {
        el <- ann_theme[[nm]]
        if (md_is_element_text(el) && md_abs_size(md_el_prop(el, "size")))
          ann_theme[[nm]] <- tryCatch(
            ggplot2::merge_element(ggplot2::element_text(size = md_el_prop(el, "size") * f), el),
            error = function(e) el)
      }
      patches$annotation$theme <- ann_theme
    }
    if (!is.null(attr(p, "patches"))) attr(p, "patches") <- patches else p$patches <- patches
  }
  # the patchwork object itself is the last panel
  md_scale_ggplot(p, f)
}
