# =============================================================================
# scripts/ui_restyle.R  (MetaDAVis2) - one box style for every page
#
# ui.R builds the pages with plain shinydashboard boxes (many inherited from
# VST-DAVis). md_restyle_ui() rewrites them once, when the UI is built:
#
#   parameter / menu boxes   blue   (status "primary")
#   figure and image boxes   orange (#FFA500, status "warning")
#   table and text results   green  (#008000, status "success")
#
# * every figure and every table gets its own box with a title bar and a
#   show/hide (collapse) button; a box that held several figures and tables
#   is split into one box per figure or table;
# * the first heading of a box becomes its title;
# * input controls that were not inside any box are put into a blue
#   "Parameters" box;
# * "complete the earlier step first" notices become a slim notice bar;
# * the id of each original box is kept on a wrapper around its new box(es),
#   so shinyjs::show()/hide() in server.R keep working unchanged.
# Boxes that already have a title (Home, Data upload, Manual, About, ...)
# are left as they are.
# =============================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

md_rs_is_tag <- function(x) inherits(x, "shiny.tag")

# (base:: everywhere: Bioconductor packages turn paste/unlist into slow S4 generics)
md_rs_classes <- function(x) {
  if (!md_rs_is_tag(x)) return(character(0))
  a <- x$attribs
  v <- a[names(a) == "class"]
  if (!length(v)) return(character(0))
  v <- base::strsplit(base::paste(base::unlist(v, use.names = FALSE), collapse = " "), " ", fixed = TRUE)[[1]]
  v[nzchar(v)]
}

md_rs_attr <- function(x, name) {
  if (!md_rs_is_tag(x)) return(NULL)
  a <- x$attribs
  v <- a[names(a) == name]
  if (!length(v)) return(NULL)
  v[[1]]
}

# children with tagLists / plain lists / NULLs flattened away
md_rs_flat <- function(children) {
  out <- list()
  add <- function(x) {
    if (is.null(x)) return(invisible())
    if (md_rs_is_tag(x) || is.character(x) || inherits(x, "html")) {
      out[[length(out) + 1]] <<- x
    } else if (is.list(x) && is.null(attr(x, "html_dependencies"))) {
      for (y in x) add(y)
    } else {
      out[[length(out) + 1]] <<- x
    }
  }
  add(children)
  out
}

md_rs_kids <- function(x) if (md_rs_is_tag(x)) md_rs_flat(x$children) else list()

md_rs_text <- function(x) {
  if (is.null(x)) return("")
  if (is.character(x)) return(base::paste(x, collapse = " "))
  if (md_rs_is_tag(x)) return(base::paste(vapply(md_rs_kids(x), md_rs_text, character(1)), collapse = " "))
  if (is.list(x)) return(base::paste(vapply(x, md_rs_text, character(1)), collapse = " "))
  ""
}

md_rs_clean <- function(s) trimws(gsub("\\s+", " ", s))

# --- what a tag is ---------------------------------------------------------
md_rs_self_kind <- function(x) {
  if (!md_rs_is_tag(x)) return("")
  cl <- md_rs_classes(x)
  id <- md_rs_attr(x, "id") %||% ""
  if ("shiny-plot-output" %in% cl || "shiny-image-output" %in% cl) return("plot")
  if ("datatables" %in% cl || "shiny-datatable-output" %in% cl) return("table")
  if ("html-widget-output" %in% cl) return("plot")
  if ("shiny-text-output" %in% cl) return("text")
  if ("shiny-input-container" %in% cl) return("input")
  if ("action-button" %in% cl && !grepl("^info_btn|^download_", id)) return("input")
  if ("box" %in% cl || "md-box-group" %in% cl || "md-notice" %in% cl) return("box")
  ""
}

# counts of plots, tables, text outputs, inputs and boxes below (and at) x
md_rs_count <- function(x) {
  n <- c(plot = 0, table = 0, text = 0, input = 0, box = 0, next_step = 0)
  walk <- function(y) {
    if (md_rs_is_tag(y)) {
      k <- md_rs_self_kind(y)
      if (nzchar(k)) n[[k]] <<- n[[k]] + 1
      id <- md_rs_attr(y, "id") %||% ""
      if (grepl("NextButton|_next_step|NEXT", id)) n[["next_step"]] <<- n[["next_step"]] + 1
      if (k %in% c("plot", "table", "text")) return(invisible())
      for (z in md_rs_kids(y)) walk(z)
    } else if (is.list(y)) {
      for (z in y) walk(z)
    } else if (is.character(y) && any(grepl("NEXT STEP", y, fixed = TRUE))) {
      n[["next_step"]] <<- n[["next_step"]] + 1
    }
  }
  walk(x)
  n
}

md_rs_outputs <- function(n) n[["plot"]] + n[["table"]] + n[["text"]]
# figures and tables: each gets its own box (text outputs stay with their panel)
md_rs_major <- function(n) n[["plot"]] + n[["table"]]

md_rs_is_heading <- function(x) {
  md_rs_is_tag(x) && x$name %in% c("h1", "h2", "h3", "h4") && is.null(md_rs_attr(x, "id"))
}

md_rs_is_spacer <- function(x) {
  (md_rs_is_tag(x) && x$name %in% c("br", "hr")) || (is.character(x) && !nzchar(trimws(paste(x, collapse = ""))))
}

md_rs_col_width <- function(x) {
  cl <- md_rs_classes(x)
  w <- sub("^col-sm-", "", grep("^col-sm-[0-9]+$", cl, value = TRUE))
  if (length(w)) as.integer(w[[1]]) else NA_integer_
}

md_rs_is_container <- function(x) {
  if (!md_rs_is_tag(x) || x$name != "div") return(FALSE)
  cl <- md_rs_classes(x)
  if (any(grepl("^col-sm-[0-9]+$", cl)) || "row" %in% cl) return(TRUE)
  !length(cl) && is.null(md_rs_attr(x, "id"))
}

# --- box builders ------------------------------------------------------------
md_rs_status <- c(plot = "warning", table = "success", menu = "primary", info = "primary")

md_rs_box <- function(title, kind, body, collapsible = TRUE) {
  status <- md_rs_status[[kind]]
  tools <- if (collapsible) {
    shiny::tags$div(
      class = "box-tools pull-right",
      shiny::tags$button(class = "btn btn-box-tool", `data-widget` = "collapse", type = "button",
                         title = "Show / hide", shiny::icon("minus"))
    )
  }
  shiny::tags$div(
    class = paste("box box-solid md-box", paste0("box-", status), paste0("md-box-", kind)),
    shiny::tags$div(class = "box-header", shiny::tags$h3(class = "box-title", title), tools),
    do.call(shiny::tags$div, c(list(class = "box-body"), body))
  )
}

md_rs_default_title <- c(plot = "Result figure", table = "Result table", menu = "Parameters", info = "Information")

# --- one shinydashboard box -> wrapper with one or more styled boxes ----------
md_rs_restyle_box <- function(box_tag) {
  kids <- md_rs_kids(box_tag)
  if ("md-box" %in% md_rs_classes(box_tag)) return(NULL)
  header <- Filter(function(k) "box-header" %in% md_rs_classes(k), kids)
  original_title <- if (length(header)) md_rs_clean(md_rs_text(Filter(function(k) "box-title" %in% md_rs_classes(k), md_rs_kids(header[[1]])))) else ""
  body <- NULL
  for (k in kids) if ("box-body" %in% md_rs_classes(k)) body <- k
  if (is.null(body)) return(NULL)
  box_id <- md_rs_attr(body, "id")
  items <- md_rs_kids(body)
  if (nzchar(original_title)) items <- c(list(shiny::tags$h3(original_title)), items)
  n_all <- md_rs_count(items)

  # 'complete the earlier step first' notice
  if (md_rs_outputs(n_all) == 0 && n_all[["input"]] == 0 && n_all[["next_step"]] == 0) {
    txt <- md_rs_clean(md_rs_text(items))
    is_notice <- grepl("^To begin|please complete", txt, ignore.case = TRUE)
    if (is_notice) {
      return(shiny::tags$div(id = box_id, class = "md-box-group",
                             shiny::tags$div(class = "md-notice", shiny::icon("circle-info"), shiny::tags$span(txt))))
    }
  }

  # next-step / save boxes: a slim action bar without a title
  if (n_all[["next_step"]] > 0 && md_rs_outputs(n_all) == 0) {
    items <- Filter(function(z) !md_rs_is_spacer(z), items)
    return(shiny::tags$div(id = box_id, class = "md-box-group",
                           do.call(shiny::tags$div, c(list(class = "box md-box md-box-next"),
                                                      list(do.call(shiny::tags$div, c(list(class = "box-body"), items)))))))
  }

  # units: open up layout containers that hold headings and outputs, so each
  # figure or table can become its own box (keeping the column width)
  units <- list()
  add_units <- function(xs, colw) {
    for (x in xs) {
      if (md_rs_is_container(x)) {
        n <- md_rs_count(x)
        heads <- sum(vapply(md_rs_kids(x), md_rs_is_heading, logical(1)))
        if (md_rs_major(n) >= 2 || (md_rs_major(n) >= 1 && heads >= 1)) {
          w <- md_rs_col_width(x)
          add_units(md_rs_kids(x), if (is.na(w)) colw else w)
          next
        }
      }
      units[[length(units) + 1]] <<- list(tag = x, colw = colw)
    }
  }
  add_units(items, NA_integer_)

  # segments: one per figure / table; headings stay where they are
  new_seg <- function() list(items = list(), is_head = logical(0), is_out = logical(0),
                             n = c(plot = 0, table = 0, text = 0, input = 0), colw = NA_integer_)
  push_item <- function(seg, x, head, n) {
    seg$items[[length(seg$items) + 1]] <- x
    seg$is_head <- c(seg$is_head, head)
    seg$is_out <- c(seg$is_out, md_rs_major(n) > 0)
    seg$n <- seg$n + n[c("plot", "table", "text", "input")]
    seg
  }
  zero <- c(plot = 0, table = 0, text = 0, input = 0, box = 0, next_step = 0)
  segs <- list()
  cur <- new_seg()
  for (u in units) {
    x <- u$tag
    if (md_rs_is_heading(x)) {
      if (md_rs_major(cur$n) > 0) {
        segs[[length(segs) + 1]] <- cur
        cur <- new_seg()
      }
      cur <- push_item(cur, x, TRUE, zero)
      next
    }
    n <- md_rs_count(x)
    if (md_rs_major(n) > 0 && md_rs_major(cur$n) > 0) {
      # a second figure/table without its own heading starts a new box
      segs[[length(segs) + 1]] <- cur
      cur <- new_seg()
    }
    cur <- push_item(cur, x, FALSE, n)
    if (md_rs_major(n) > 0 && !is.na(u$colw)) cur$colw <- u$colw
  }
  segs[[length(segs) + 1]] <- cur

  join <- function(a, b) {
    a$items <- c(a$items, b$items); a$is_head <- c(a$is_head, b$is_head); a$is_out <- c(a$is_out, b$is_out)
    a$n <- a$n + b$n
    if (is.na(a$colw)) a$colw <- b$colw
    a
  }
  # segments without outputs, inputs or headings (helpText, br, hr) join the previous one
  merged <- list()
  for (sg in segs) {
    empty <- md_rs_major(sg$n) == 0 && sg$n[["input"]] == 0
    if (empty && length(merged) && !any(sg$is_head)) {
      merged[[length(merged)]] <- join(merged[[length(merged)]], sg)
    } else {
      merged[[length(merged) + 1]] <- sg
    }
  }
  # a first segment of headings only titles the next one
  if (length(merged) > 1) {
    first <- merged[[1]]
    only_heads <- all(first$is_head | vapply(first$items, md_rs_is_spacer, logical(1)))
    if (md_rs_major(first$n) == 0 && first$n[["input"]] == 0 && only_heads) {
      merged[[2]] <- join(first, merged[[2]])
      merged <- merged[-1]
    }
  }
  multi <- length(merged) > 1

  # group title: the first of two or more headings above the first figure/table
  group_title <- NULL
  if (multi) {
    f <- merged[[1]]
    first_out <- which(f$is_out)[1]
    heads_before <- which(f$is_head & (is.na(first_out) | seq_along(f$is_head) < first_out))
    if (length(heads_before) >= 2) {
      group_title <- md_rs_clean(md_rs_text(f$items[[heads_before[1]]]))
      keep <- setdiff(seq_along(f$items), heads_before[1])
      f$items <- f$items[keep]; f$is_head <- f$is_head[keep]; f$is_out <- f$is_out[keep]
      merged[[1]] <- f
    }
  }

  boxes <- lapply(merged, function(sg) {
    kind <- if (sg$n[["plot"]] > 0) "plot" else if (sg$n[["table"]] > 0) "table" else if (sg$n[["input"]] > 0) "menu" else if (sg$n[["text"]] > 0) "table" else "info"
    if (nzchar(original_title) && md_rs_major(sg$n) == 0 && sg$n[["input"]] == 0 && "box-primary" %in% md_rs_classes(box_tag)) kind <- "info"
    if (nzchar(original_title) && md_rs_major(sg$n) == 0 && sg$n[["input"]] == 0 && "box-success" %in% md_rs_classes(box_tag)) kind <- "table"
    first_out <- which(sg$is_out)[1]
    cand <- if (!is.na(first_out)) which(sg$is_head & seq_along(sg$is_head) < first_out) else which(sg$is_head)
    title_i <- if (!length(cand)) NA_integer_ else if (!is.na(first_out)) max(cand) else min(cand)
    title <- if (!is.na(title_i)) md_rs_clean(md_rs_text(sg$items[[title_i]])) else if (!is.null(group_title) && !multi) group_title else md_rs_default_title[[kind]]
    if (is.na(title_i) && kind == "menu" && !md_rs_find_class(sg$items, "shiny-input-container") && !md_rs_find_class(sg$items, "shiny-html-output")) title <- "Run analysis"
    its <- if (!is.na(title_i)) sg$items[-title_i] else sg$items
    while (length(its) && md_rs_is_spacer(its[[1]])) its <- its[-1]
    while (length(its) && md_rs_is_spacer(its[[length(its)]])) its <- its[-length(its)]
    w <- if (multi && !is.na(sg$colw)) sg$colw else 12L
    card <- md_rs_box(title, kind, its)
    if ("collapsed-box" %in% md_rs_classes(box_tag)) {
      card$attribs$class <- paste(card$attribs$class, "collapsed-box")
      card$children[[2]]$attribs$style <- "display: none;"
    }
    shiny::tags$div(class = paste0("col-sm-", w), card)
  })
  shiny::tags$div(
    id = box_id, class = "md-box-group",
    if (!is.null(group_title)) shiny::tags$div(class = "md-group-title", group_title),
    do.call(shiny::tags$div, c(list(class = "row"), boxes))
  )
}

# --- walk the page tree ------------------------------------------------------
md_rs_lapply <- function(x, f) {
  y <- lapply(x, f)
  attributes(y) <- attributes(x)   # keeps tagList class and html dependencies
  y
}

# TRUE as soon as a tag with class cls is found below x
md_rs_find_class <- function(x, cls) {
  if (md_rs_is_tag(x)) {
    if (cls %in% md_rs_classes(x)) return(TRUE)
    for (z in x$children) if (md_rs_find_class(z, cls)) return(TRUE)
    return(FALSE)
  }
  if (is.list(x) && !inherits(x, "html")) for (z in x) if (md_rs_find_class(z, cls)) return(TRUE)
  FALSE
}

# a figure with a fixed width of 700 px or more needs the full page width
md_rs_wide <- function(x) {
  if (md_rs_is_tag(x)) {
    k <- md_rs_self_kind(x)
    if (k == "plot") {
      st <- md_rs_attr(x, "style") %||% ""
      w <- suppressWarnings(as.numeric(sub(".*(^|;)\\s*width:\\s*([0-9.]+)px.*", "\\2", st)))
      return(grepl("width:\\s*[0-9.]+px", st) && isTRUE(w >= 700))
    }
    for (z in x$children) if (md_rs_wide(z)) return(TRUE)
    return(FALSE)
  }
  if (is.list(x) && !inherits(x, "html")) for (z in x) if (md_rs_wide(z)) return(TRUE)
  FALSE
}

md_rs_walk <- function(x) {
  if (!md_rs_is_tag(x)) {
    if (is.list(x) && !inherits(x, "html")) return(md_rs_lapply(x, md_rs_walk))
    return(x)
  }
  cl <- md_rs_classes(x)
  # column holding one box: restyle the box, widen the column for wide figures
  if (any(grepl("^col-sm-[0-9]+$", cl))) {
    kids <- md_rs_kids(x)
    if (length(kids) == 1 && "box" %in% md_rs_classes(kids[[1]])) {
      new <- md_rs_restyle_box(kids[[1]])
      if (!is.null(new)) {
        if (md_rs_wide(kids[[1]])) {
          x$attribs <- x$attribs[names(x$attribs) != "class"]
          x$attribs$class <- base::paste(sub("^col-sm-[0-9]+$", "col-sm-12", cl), collapse = " ")
        }
        x$children <- list(new)
        return(x)
      }
    }
  }
  if ("box" %in% cl) {
    new <- md_rs_restyle_box(x)
    return(if (is.null(new)) x else new)
  }
  x$children <- md_rs_lapply(x$children, md_rs_walk)
  x
}

# TRUE as soon as one box is found below x
md_rs_contains_box <- function(x) {
  if (md_rs_is_tag(x)) {
    if (identical(md_rs_self_kind(x), "box")) return(TRUE)
    for (z in x$children) if (md_rs_contains_box(z)) return(TRUE)
    return(FALSE)
  }
  if (is.list(x) && !inherits(x, "html")) {
    for (z in x) if (md_rs_contains_box(z)) return(TRUE)
  }
  FALSE
}

md_rs_menu_box <- function(run) {
  items <- run
  title <- NULL
  # a heading at the start of the run titles the box
  idx <- which(vapply(items, function(z) !md_rs_is_spacer(z) && !(md_rs_is_tag(z) && grepl("^info_btn", md_rs_attr(z, "id") %||% "")), logical(1)))
  if (length(idx) && md_rs_is_heading(items[[idx[1]]])) {
    title <- md_rs_clean(md_rs_text(items[[idx[1]]]))
    items <- items[-idx[1]]
  }
  while (length(items) && md_rs_is_spacer(items[[length(items)]])) items <- items[-length(items)]
  if (is.null(title)) title <- if (md_rs_find_class(items, "shiny-input-container")) "Parameters" else "Run analysis"
  shiny::tags$div(class = "row", shiny::tags$div(class = "col-sm-12", md_rs_box(title, "menu", items)))
}

# inputs that sit outside any box go into a blue Parameters box
md_rs_wrap_loose <- function(x) {
  if (!md_rs_is_tag(x)) return(x)
  kids <- md_rs_kids(x)
  new <- list()
  run <- list()
  flush <- function() {
    if (length(run)) {
      n <- md_rs_count(run)
      if (n[["input"]] > 0) new[[length(new) + 1]] <<- md_rs_menu_box(run) else new <<- c(new, run)
      run <<- list()
    }
  }
  for (k in kids) {
    if (md_rs_is_tag(k) && "md-page-header" %in% md_rs_classes(k)) {
      flush(); new[[length(new) + 1]] <- k
    } else if (md_rs_is_tag(k) && identical(md_rs_self_kind(k), "box")) {
      flush(); new[[length(new) + 1]] <- k   # a (restyled) box: nothing loose inside
    } else if (md_rs_is_tag(k) && md_rs_contains_box(k)) {
      flush(); new[[length(new) + 1]] <- md_rs_wrap_loose(k)
    } else if (md_rs_is_tag(k) && k$name %in% c("style", "script")) {
      flush(); new[[length(new) + 1]] <- k
    } else {
      run[[length(run) + 1]] <- k
    }
  }
  flush()
  x$children <- new
  x
}

# --- settings on the left, results on the right -----------------------------
# The layout of the lab's other apps (XS-DAVis, Teton-DAVis, GDSP-DAVis): on
# each analysis page the parameter (menu) boxes sit in a column on the left
# (3/12) and the figure and table boxes on the right (9/12). A page is cut
# into sections, each starting where parameter boxes follow results, so a
# page with several steps (e.g. Trajectory) keeps each step's settings next
# to its own results. Notices ("please complete ... first") and the Help
# button stay across the top.
MD_RS_NO_LAYOUT <- c("home", "m_stats", "s_stats", "runlog", "bulk_download", "manual", "sessioninfo", "about")

# inputs or run buttons (not download / help buttons) below x
md_rs_has_controls <- function(x) {
  if (md_rs_is_tag(x)) {
    cl <- md_rs_classes(x)
    if ("shiny-input-container" %in% cl || "shiny-html-output" %in% cl) return(TRUE)
    if ("action-button" %in% cl && !grepl("^info_btn|^download_", md_rs_attr(x, "id") %||% "")) return(TRUE)
    for (z in x$children) if (md_rs_has_controls(z)) return(TRUE)
    return(FALSE)
  }
  if (is.list(x) && !inherits(x, "html")) for (z in x) if (md_rs_has_controls(z)) return(TRUE)
  FALSE
}

md_rs_item_kind <- function(x) {
  if (!md_rs_is_tag(x)) return(if (md_rs_is_spacer(x)) "spacer" else "loose")
  if (md_rs_is_spacer(x)) return("spacer")
  if ("md-page-header" %in% md_rs_classes(x)) return("header")
  res <- md_rs_find_class(x, "md-box-plot") || md_rs_find_class(x, "md-box-table") ||
    md_rs_find_class(x, "shiny-plot-output") || md_rs_find_class(x, "datatables")
  if (res) return("results")
  # a box with only download buttons (e.g. "Download Seurat Object") stays
  # with the results
  if (md_rs_find_class(x, "md-box-menu")) return(if (md_rs_has_controls(x)) "settings" else "next")
  if (md_rs_find_class(x, "md-box-next")) return("next")
  if (md_rs_find_class(x, "md-notice")) return("notice")
  if (x$name %in% c("style", "script")) return("asset")
  if (md_rs_find_class(x, "shiny-input-container") || md_rs_find_class(x, "shiny-html-output")) return("settings")
  if (grepl("^info_btn", md_rs_attr(x, "id") %||% "")) return("help")
  "loose"
}

# the blocks of a page in reading order: rows and full-width columns are
# opened up; a column narrower than the page or a row holding several
# columns stays one block (a row mixing settings and results is split)
md_rs_page_items <- function(x) {
  out <- list()
  add <- function(y) {
    if (!md_rs_is_tag(y)) {
      if (is.list(y) && !inherits(y, "html")) for (z in y) add(z) else out[[length(out) + 1]] <<- y
      return(invisible())
    }
    cl <- md_rs_classes(y)
    kids <- md_rs_kids(y)
    if ("md-box-group" %in% cl || !length(kids)) { out[[length(out) + 1]] <<- y; return(invisible()) }
    if ("col-sm-12" %in% cl) { for (z in kids) add(z); return(invisible()) }
    if ("row" %in% cl) {
      tags_k <- Filter(md_rs_is_tag, kids)
      if (length(tags_k) == 1) { add(tags_k[[1]]); return(invisible()) }
      kinds <- vapply(tags_k, md_rs_item_kind, character(1))
      if (any(kinds == "settings") && any(kinds == "results")) { for (z in tags_k) add(z); return(invisible()) }
      out[[length(out) + 1]] <<- y
      return(invisible())
    }
    out[[length(out) + 1]] <<- y
  }
  for (z in md_rs_kids(x)) add(z)
  out
}

# every column inside a settings block takes the full width of the narrow
# left column (controls are stacked one under the other)
md_rs_full_cols <- function(x) {
  if (!md_rs_is_tag(x)) {
    if (is.list(x) && !inherits(x, "html")) return(md_rs_lapply(x, md_rs_full_cols))
    return(x)
  }
  cl <- md_rs_classes(x)
  if (any(grepl("^col-sm-[0-9]+$", cl))) {
    x$attribs <- x$attribs[names(x$attribs) != "class"]
    x$attribs$class <- base::paste(unique(sub("^col-sm-[0-9]+$", "col-sm-12", cl)), collapse = " ")
  }
  x$children <- md_rs_lapply(x$children, md_rs_full_cols)
  x
}

# a bare column block on the right goes into a row of its own
md_rs_as_row <- function(x) {
  if (md_rs_is_tag(x) && any(grepl("^col-sm-[0-9]+$", md_rs_classes(x)))) return(shiny::tags$div(class = "row", x))
  x
}

md_rs_page_layout <- function(pane) {
  items <- md_rs_page_items(pane)
  top <- list(); assets <- list(); secs <- list()
  cur <- list(left = list(), right = list())
  for (it in items) {
    k <- md_rs_item_kind(it)
    if (k == "spacer") next
    if (k == "asset") { assets[[length(assets) + 1]] <- it; next }
    if (k %in% c("header", "help") || (k == "notice" && !length(cur$left) && !length(cur$right) && !length(secs))) {
      top[[length(top) + 1]] <- it; next
    }
    if (k == "settings") {
      if (length(cur$right)) { secs[[length(secs) + 1]] <- cur; cur <- list(left = list(), right = list()) }
      cur$left[[length(cur$left) + 1]] <- md_rs_full_cols(it)
    } else if (k %in% c("loose", "notice") && length(cur$left) && !length(cur$right)) {
      cur$left[[length(cur$left) + 1]] <- md_rs_full_cols(it)
    } else {
      cur$right[[length(cur$right) + 1]] <- md_rs_as_row(it)
    }
  }
  secs[[length(secs) + 1]] <- cur
  # settings left over at the end with no results after them: under the
  # previous section's results
  if (length(secs) > 1 && !length(secs[[length(secs)]]$right)) {
    last <- secs[[length(secs)]]
    secs <- secs[-length(secs)]
    secs[[length(secs)]]$right <- c(secs[[length(secs)]]$right, lapply(last$left, md_rs_as_row))
  }
  body <- lapply(secs, function(sc) {
    if (!length(sc$left) && !length(sc$right)) return(NULL)
    if (!length(sc$left)) return(shiny::tagList(sc$right))
    shiny::tags$div(class = "row md-section",
      do.call(shiny::tags$div, c(list(class = "col-sm-3 md-settings-col"), sc$left)),
      do.call(shiny::tags$div, c(list(class = "col-sm-9 md-results-col"), sc$right)))
  })
  pane$children <- c(top, body, assets)
  pane
}

md_rs_tab_panes <- function(x) {
  if (!md_rs_is_tag(x)) {
    if (is.list(x) && !inherits(x, "html")) return(md_rs_lapply(x, md_rs_tab_panes))
    return(x)
  }
  if ("tab-pane" %in% md_rs_classes(x)) {
    tab <- sub("^shiny-tab-", "", md_rs_attr(x, "id") %||% "")
    if (identical(tab, "home")) return(x)
    x <- md_rs_wrap_loose(md_rs_walk(x))
    if (!tab %in% MD_RS_NO_LAYOUT && !isFALSE(getOption("metadavis.settings_left"))) x <- md_rs_page_layout(x)
    return(x)
  }
  x$children <- md_rs_lapply(x$children, md_rs_tab_panes)
  x
}

md_restyle_css <- "
/* ---- MetaDAVis2 box colours: menus blue, figures orange, tables green ---- */
.box.box-primary { border-top-color: #3c8dbc; }
.box.box-solid.box-primary { border: 1px solid #3c8dbc; }
.box.box-solid.box-primary > .box-header { background: #3c8dbc; color: #fff; }
.box.box-warning { border-top-color: #FFA500; }
.box.box-solid.box-warning { border: 1px solid #FFA500; }
.box.box-solid.box-warning > .box-header { background: #FFA500; color: #fff; }
.box.box-success { border-top-color: #008000; }
.box.box-solid.box-success { border: 1px solid #008000; }
.box.box-solid.box-success > .box-header { background: #008000; color: #fff; }
.box.box-solid > .box-header .btn-box-tool { color: #fff; opacity: .9; }
.box.box-solid > .box-header .btn-box-tool:hover { color: #fff; opacity: 1; }
.md-box > .box-header .box-title { font-size: 16px; font-weight: 600; line-height: 1.3; white-space: normal; padding-right: 30px; }
/* visible overflow: drop-down menus (selectize) must not be clipped by the box */
.md-box > .box-body { overflow: visible; }
.md-box .selectize-dropdown, .md-box .dropdown-menu { z-index: 1050; }
.md-box .dataTables_wrapper { overflow-x: auto; }
.md-box > .box-body .row > :not([class*='col-']) { padding-left: 15px; padding-right: 15px; }
.md-box > .box-body h2 { font-size: 18px; font-weight: 600; margin-top: 6px; }
.md-box > .box-body h3 { font-size: 16px; font-weight: 600; margin: 12px 0 8px; color: #2c3e50; }
.md-box > .box-body h4 { font-size: 15px; font-weight: 600; margin: 10px 0 8px; color: #2c3e50; }
.md-box > .box-body .bttn { margin: 2px 6px 8px 0; }
.md-box.collapsed-box > .box-header { border-radius: 3px; }
.md-box-next { border-top: 0; border-left: 4px solid #3c8dbc; background: #fff; }
.md-box-next > .box-body { display: flex; flex-wrap: wrap; align-items: center; gap: 10px; }
.md-box-next > .box-body .bttn, .md-box-next > .box-body a { margin: 0; }
.md-group-title { font-size: 18px; font-weight: 600; color: #2c3e50; margin: 4px 2px 10px; }
.md-notice { background: #fcf8e3; border: 1px solid #faebcc; border-left: 4px solid #f0ad4e; color: #8a6d3b; border-radius: 4px; padding: 10px 14px; margin-bottom: 15px; font-size: 14px; }
.md-notice .fa, .md-notice svg { margin-right: 8px; }
/* analysis pages: settings on the left, results on the right; the settings
   column stays in view while the results scroll when it fits the window */
.wrapper { overflow: clip; }
.md-settings-col.md-sticky { position: sticky; top: 62px; z-index: 5; }
.md-settings-col .md-box > .box-body .form-group { margin-bottom: 10px; }
.md-settings-col .md-box > .box-body .bttn { display: block; width: 100%; margin: 4px 0 8px 0; white-space: normal; }
.md-settings-col .md-box > .box-body .row > [class*='col-'] { float: none; }
/* blocks wrapped in a column (e.g. the UMAP / t-SNE parameter boxes) stack in
   the settings column; floated, the next box's header covered them */
.md-settings-col > [class*='col-'] { float: none; width: 100%; padding-left: 0; padding-right: 0; }
.md-settings-col .md-box > .box-body > [class*='col-'] { float: none; width: 100%; padding-left: 0; padding-right: 0; }
.md-settings-col .md-box > .box-body .col-sm-12 > br:first-child { display: none; }
.md-settings-col .md-group-title { font-size: 16px; }
.md-section { margin-bottom: 4px; }
"

md_restyle_ui <- function(ui) {
  if (isFALSE(getOption("metadavis.restyle"))) return(ui)   # options(metadavis.restyle = FALSE): original boxes
  md_rs_dashboard(ui)
}

# MetaDAVis2 uses sidebarLayout and nested result tabsets. Flatten only those
# inner tabsets; the dashboard's sidebar pages and all input/output IDs stay.
md_rs_flatten_tabs <- function(x) {
  if (!md_rs_is_tag(x)) {
    if (is.list(x) && !inherits(x, "html")) return(md_rs_lapply(x, md_rs_flatten_tabs))
    return(x)
  }
  if ("tabbable" %in% md_rs_classes(x)) {
    contents <- Filter(function(k) "tab-content" %in% md_rs_classes(k), md_rs_kids(x))
    if (length(contents)) {
      panes <- Filter(function(k) "tab-pane" %in% md_rs_classes(k), md_rs_kids(contents[[1]]))
      ids <- unlist(lapply(md_rs_kids(x), function(k) {
        if ("nav" %in% md_rs_classes(k)) md_rs_attr(k, "id") else NULL
      }))
      sections <- lapply(panes, function(pane) shiny::tagList(
        shiny::tags$h3(md_rs_attr(pane, "data-value") %||% "Results"),
        md_rs_lapply(pane$children, md_rs_flatten_tabs)))
      return(shiny::tagList(if (length(ids)) shiny::tags$div(id = ids[1]), sections))
    }
  }
  x$children <- md_rs_lapply(x$children, md_rs_flatten_tabs)
  x
}

md_rs_pack <- function(children) {
  result <- list(); run <- list()
  flush <- function() {
    if (!length(run)) return(invisible(NULL))
    fake <- shiny::tags$div(class = "box", do.call(shiny::tags$div, c(list(class = "box-body"), run)))
    result[[length(result) + 1]] <<- md_rs_restyle_box(fake)
    run <<- list()
  }
  for (child in md_rs_flat(children)) {
    if (md_rs_contains_box(child) || md_rs_find_class(child, "md-result-placeholder") ||
        (md_rs_is_tag(child) && child$name %in% c("script", "style"))) {
      flush(); result[[length(result) + 1]] <- child
    } else run[[length(run) + 1]] <- child
  }
  flush()
  result
}

md_rs_dashboard <- function(x) {
  if (!md_rs_is_tag(x)) {
    if (is.list(x) && !inherits(x, "html")) return(md_rs_lapply(x, md_rs_dashboard))
    return(x)
  }
  cl <- md_rs_classes(x)
  id <- md_rs_attr(x, "id") %||% ""
  if ("tab-pane" %in% cl && startsWith(id, "shiny-tab-")) x <- md_rs_flatten_tabs(x)
  if ("box" %in% cl) {
    converted <- md_rs_restyle_box(x)
    return(if (is.null(converted)) x else converted)
  }
  x$children <- md_rs_lapply(x$children, md_rs_dashboard)
  if ("well" %in% cl) {
    x$children <- md_rs_pack(x$children)
    x$attribs$class <- paste(c(setdiff(cl, "well"), "md-control-panel"), collapse = " ")
  }
  # A Shiny sidebarLayout row has a .well form in its settings column.
  if ("row" %in% cl) {
    kids <- md_rs_kids(x)
    left <- which(vapply(kids, function(k) md_rs_find_class(k, "md-control-panel"), logical(1)))
    if (length(left) == 1 && length(kids) == 2 && all(vapply(kids, function(k) !is.na(md_rs_col_width(k)), logical(1)))) {
      for (i in seq_along(kids)) {
        classes <- md_rs_classes(kids[[i]])
        classes <- classes[!grepl("^col-sm-[0-9]+$", classes)]
        kids[[i]]$attribs <- kids[[i]]$attribs[names(kids[[i]]$attribs) != "class"]
        kids[[i]]$attribs$class <- paste(c(classes, if (i == left) c("col-sm-3", "md-settings-col") else c("col-sm-9", "md-results-col")), collapse = " ")
        if (i != left) kids[[i]]$children <- md_rs_pack(kids[[i]]$children)
        else kids[[i]]$children <- md_rs_lapply(kids[[i]]$children, md_rs_full_cols)
      }
      x$children <- kids
    }
  }
  x
}
