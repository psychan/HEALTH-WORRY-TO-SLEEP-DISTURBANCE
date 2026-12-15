## =============================================================================
## 06_figures.R -- Figures 1-2 and the shared layout used by Figure 3.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 12. FIGURES =================================
# ROOT CAUSE OF THE REVERSED ARROWS IN THE SUBMITTED FIGURE 1:
#   qgraph documents its input as "the element at row i and column j indicates
#   the connection from node i to node j" (?qgraph, Details), so row = from
#   and column = to. A directed edge table must therefore be written as
#   M[from, to]. The submitted figure was built the other way round -- stored
#   as [to, from] and then plotted t(w_filtered) -- which reverses every
#   arrow: Alcohol -> COVID-19 instead of COVID-19 -> Alcohol,
#   Sleep -> Exercise instead of Exercise -> Sleep, and every red arrow
#   pointing OUT of QoL instead of into it.
#   v6: the same mistake was present in the matrix builder, which looked up
#   ed$weight for a table whose column is `b` and so emitted an all-zero
#   matrix, reported as "the retained network has no non-zero edge". Column
#   names are now detected, and the orientation is verified against qgraph's
#   OWN Edgelist before anything is written, so a flipped figure cannot be
#   produced silently.
#
# v4 FIX -- the plotting block must never abort the run:
#   (a) an orientation that cannot be verified produces a note and a flagged
#       figure, not stop() (this is what killed section 12 before;
#       qgraph sometimes returns no Edgelist for a sparse graph, and the old
#       code then refused to write anything at all);
#   (b) edges whose node code is not in LABELS are dropped from the figure
#       instead of being passed to a matrix subscript as NA;
#   (c) each device is opened and closed inside tryCatch/finally, so a failed
#       plot cannot leave a half-written PDF or a dangling device that breaks
#       the next plot ("cannot shut down device 1");
#   (d) qgraph is retried with a degraded argument set, because title / mar /
#       edge.labels do not exist in every qgraph version and surface as
#       "unused argument";
#   (e) an empty network writes a note rather than an empty file.
# Every message is appended to output/Figure_notes.txt.
# v4 FIX -- the plotting block must never abort the run:
#   (a) an orientation that cannot be verified produces a note and a flagged
#       figure, not stop() (this is what killed section 12 before;
#       qgraph sometimes returns no Edgelist for a sparse graph, and the old
#       code then refused to write anything at all);
#   (b) edges whose node code is not in LABELS are dropped from the figure
#       instead of being passed to a matrix subscript as NA;
#   (c) each device is opened and closed inside tryCatch/finally, so a failed
#       plot cannot leave a half-written PDF or a dangling device that breaks
#       the next plot ("cannot shut down device 1");
#   (d) qgraph is retried with a degraded argument set, because title / mar /
#       edge.labels do not exist in every qgraph version and surface as
#       "unused argument";
#   (e) an empty network writes a note rather than an empty file.
# Every message is appended to output/Figure_notes.txt.

FIG_NOTES <- character()
fig_note <- function(...) {
  msg <- paste0(...)
  FIG_NOTES <<- c(FIG_NOTES, msg)
  cat("  [fig] ", msg, "\n", sep = "")
}

build_plot_matrix <- function(ed, labels, orientation = c("to_from", "from_to")) {
  orientation <- match.arg(orientation)
  M <- matrix(0, length(labels), length(labels), dimnames = list(labels, labels))
  if (is.null(ed) || !nrow(ed)) return(M)
  
  # the weight is stored under a DIFFERENT column name depending on which
  # table is being plotted -- get_edges() returns `weight`, temporal_retained
  # carries `b`, contemp_export carries `r`. The old code indexed ed$weight
  # unconditionally: for Figure 1 that is NULL, so `ok` became logical(0), the
  # edge table was emptied and the matrix stayed all-zero. The figure was then
  # reported as "the retained network has no non-zero edge ... that is a
  # result, not an error", hiding the fact that edges existed and only the
  # column name was wrong. The weight column is now detected.
  wcol <- intersect(c("weight", "b", "r", "estimate", "coef"), names(ed))
  if (!length(wcol)) {
    fig_note("plot matrix: no weight column found (looked for ",
             paste(c("weight", "b", "r", "estimate", "coef"), collapse = ", "),
             "; found ", paste(names(ed), collapse = ", "),
             "); figure will be empty.")
    return(M)
  }
  w <- suppressWarnings(as.numeric(ed[[wcol[1]]]))
  ok <- !is.na(ed$from_label) & !is.na(ed$to_label) & !is.na(w)
  ed <- ed[ok, , drop = FALSE]; w <- w[ok]
  if (!nrow(ed)) return(M)
  
  if (orientation == "to_from") M[cbind(ed$to_label, ed$from_label)] <- w
  else                          M[cbind(ed$from_label, ed$to_label)] <- w
  M
}

verify_orientation <- function(M, ed, labels, directed = TRUE) {
  if (!nrow(ed)) return(NA)
  
  # qgraph's return value is NOT stable across versions. Depending on
  # version and on whether the graph has any edge, `Edgelist` can be a
  # data.frame, an empty list, a list with $from/$to, or absent. Calling
  # !nrow() on a non-data-frame is what produced
  #   Error in !nrow(g$Edgelist) : invalid argument type
  # and aborted the whole plotting block. Every shape is now normalised to a
  # zero-row data.frame first, and an unreadable edge list yields NA
  # ("could not verify") instead of an error.
  as_edge_df <- function(el) {
    if (is.null(el)) return(NULL)
    if (is.data.frame(el)) return(el)
    if (is.list(el) && all(c("from", "to") %in% names(el)))
      return(as.data.frame(el, stringsAsFactors = FALSE))
    if (is.matrix(el) && ncol(el) >= 2)
      return(as.data.frame(el[, 1:2, drop = FALSE], stringsAsFactors = FALSE))
    NULL
  }
  
  g <- tryCatch(qgraph::qgraph(M, DoNotPlot = TRUE, labels = labels,
                               directed = directed),
                error = function(e) NULL)
  if (is.null(g)) return(NA)
  el <- as_edge_df(g$Edgelist)
  if (is.null(el) || !nrow(el) || !all(c("from", "to") %in% names(el)))
    return(NA)
  el$from <- as.character(el$from); el$to <- as.character(el$to)
  
  # qgraph may report integer node indices rather than node names when labels
  # are passed as a character vector. Convert only if EVERY entry parses as an
  # integer within range, so a genuine node name is never mistaken for an index.
  num_from <- suppressWarnings(as.numeric(el$from))
  num_to   <- suppressWarnings(as.numeric(el$to))
  if (!anyNA(num_from) && !anyNA(num_to) &&
      max(c(num_from, num_to)) <= length(labels)) {
    el$from <- labels[num_from]
    el$to   <- labels[num_to]
  }
  
  all(paste(ed$from_label, ed$to_label) %in% paste(el$from, el$to))
}

qgraph_arg_sets <- function(M, directed, labels, title, layout) {
  # the matrix is passed POSITIONALLY. qgraph renamed its first formal
  # from `object` to `input`; a named `object = M` therefore matched nothing,
  # `input` was left without a default, and every call died with
  #   "argument \"input\" is missing, with no default"
  # (eight times: four argument sets x pdf/png). Positional passing is
  # version-proof and needs no name at all.
  common <- list(directed = directed, labels = labels,
                 posCol = "#2166ac", negCol = "#b2182b",
                 fade = FALSE, normalize = FALSE, vsize = 11)
  list(
    c(list(M), common, list(layout = layout %||% "spring", curve = 0.6,
                            edge.labels = FALSE, title = title,
                            title.cex = 1.2, mar = c(5, 5, 5, 5))),
    c(list(M), common, list(layout = layout %||% "spring", curve = 0.6)),
    c(list(M), common, list(layout = "circle")),
    c(list(M), list(directed = directed, labels = labels))
  )
}

write_graph <- function(M, directed, labels, file, title, layout = NULL) {
  stem <- sub("\\.pdf$", "", file)
  if (!any(abs(M) > 0, na.rm = TRUE)) {
    fig_note(basename(file), ": the retained network has no non-zero edge; ",
             "no figure written (that is a result, not an error).")
    return(invisible(FALSE))
  }
  ok <- FALSE
  for (dev in c("pdf", "png")) {
    f <- paste0(stem, ".", dev)
    for (a in qgraph_arg_sets(M, directed, labels, title, layout)) {
      done <- tryCatch({
        if (dev == "pdf") grDevices::pdf(f, width = 11, height = 9)
        else grDevices::png(f, width = 2200, height = 1800, res = 200)
        do.call(qgraph::qgraph, a)
        TRUE
      },
      error = function(e) { fig_note(basename(f), ": ", conditionMessage(e)); FALSE },
      finally = {
        while (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE)
      })
      if (isTRUE(done) && file.exists(f) && file.size(f) > 2000) {
        ok <- TRUE
        fig_note(basename(f), ": written (", round(file.size(f) / 1024), " KB).")
        break
      }
      if (file.exists(f) && file.size(f) <= 2000) try(unlink(f), silent = TRUE)
    }
    if (ok) break
  }
  if (!ok)
    fig_note("could not write ", basename(file), " with any argument set; ",
             "see the messages above.")
  invisible(ok)
}

plot_directed <- function(ed, labels, file, title, layout = NULL) {
  ed$from_label <- LABELS[match(ed$from, NODES)]
  ed$to_label   <- LABELS[match(ed$to, NODES)]
  bad <- is.na(ed$from_label) | is.na(ed$to_label)
  if (any(bad))
    fig_note(basename(file), ": ", sum(bad),
             " edge(s) reference a node code absent from LABELS; dropped.")
  # Row = from, column = to (?qgraph: "the element at row i and column j
  # indicates the connection from node i to node j"). This is the correct
  # orientation for a directed edge table and is tried FIRST; the previous
  # order produced a misleading "[to, from] indexing was wrong" note on every
  # run and invited someone to "fix" it back into a flipped figure.
  M  <- build_plot_matrix(ed, labels, "from_to")
  ok <- verify_orientation(M, ed, labels, directed = TRUE)
  if (isTRUE(ok)) {
    fig_note(basename(file), ": orientation verified ([from, to] matrix; ",
             "arrows run from 'from' to 'to' as in the edge table).")
  } else if (isFALSE(ok)) {
    M2 <- build_plot_matrix(ed, labels, "to_from")
    if (isTRUE(verify_orientation(M2, ed, labels, directed = TRUE))) {
      M <- M2
      fig_note(basename(file), ": this qgraph build inverts the matrix ",
               "convention; plotted as [to, from] and re-verified. Arrows ",
               "still run from 'from' to 'to'.")
    } else {
      fig_note(basename(file), ": orientation could NOT be verified in either ",
               "direction; drawn as [from, to] and FLAGGED. Check one known ",
               "asymmetric pair by eye before using this figure.")
    }
  } else {
    fig_note(basename(file), ": qgraph returned no edge list to verify; ",
             "drawn as [from, to], orientation unverified.")
  }
  write_graph(M, TRUE, labels, file, title, layout)
}

plot_undirected <- function(M, labels, file, title, layout = NULL) {
  M <- (M + t(M)) / 2
  write_graph(M, FALSE, labels, file, title, layout)
}

if (CFG$run_figure) {
  # every plotting call is guarded. The orientation check used to raise
  # "Error in !nrow(g$Edgelist) : invalid argument type", which killed this
  # whole block before Figure_notes.txt was written. A figure that cannot be
  # drawn is now a note, never an abort.
  safe_plot <- function(expr, label) {
    tryCatch(expr, error = function(e) {
      fig_note(label, ": plot aborted (", conditionMessage(e),
               "); continuing with the remaining figures.")
      invisible(NULL)
    })
  }
  
  set.seed(CFG$seed)                     # fixed layout, so node positions are reproducible
  lay <- tryCatch({
    tmp <- qgraph::qgraph(W_sym, layout = "spring", DoNotPlot = TRUE, labels = LABELS)
    tmp$layout
  }, error = function(e) { fig_note("spring layout unavailable; using circle."); NULL })
  
  ## One coordinate system shared by Figures 1-3; rows are labelled for subsetting
  SHARED_LAYOUT <- lay
  if (!is.null(SHARED_LAYOUT)) rownames(SHARED_LAYOUT) <- LABELS
  
  if (nrow(temporal_retained)) {
    safe_plot(plot_directed(temporal_retained, LABELS,
                            file.path(CFG$out_dir, "Figure1_temporal.pdf"),
                            "Directed temporal network (lag 1, weekly blocks)",
                            layout = lay),
              "Figure1_temporal")
  } else {
    fig_note("Figure1_temporal: skipped, no temporal edge survived screening.")
  }
  
  if (any(W_sym != 0)) {
    ## plot the SAME matrix Table 4 was written from
    W_lab <- W_sym
    rownames(W_lab) <- LABELS[match(rownames(W_lab), NODES)]
    colnames(W_lab) <- LABELS[match(colnames(W_lab), NODES)]
    safe_plot(plot_undirected(W_lab, rownames(W_lab),
                              file.path(CFG$out_dir, "Figure2_contemporaneous.pdf"),
                              paste0("Contemporaneous partial-correlation network (",
                                     nrow(contemp_export), " edges)"),
                              layout = lay),
              "Figure2_contemporaneous")
  } else {
    fig_note("Figure2_contemporaneous: skipped, no contemporaneous edge survived.")
  }
  
  writeLines(c(paste("figure notes:", format(Sys.time())),
               if (length(FIG_NOTES)) FIG_NOTES else "none -- every figure verified"),
             file.path(CFG$out_dir, "Figure_notes.txt"))
  cat("\nFigure notes -> ", file.path(CFG$out_dir, "Figure_notes.txt"), "\n", sep = "")
}
