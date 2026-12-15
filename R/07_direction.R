## =============================================================================
## 07_direction.R -- Direction-difference bootstrap.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 13. DIRECTION DIFFERENCES ===================
# "Bidirectional" so far means "both directions cleared the threshold in two
# separately estimated equations", which is not a test. This block bootstraps
# persons and returns the sampling interval for b(A->B) - b(B->A).
#
# the pair table is built by KEY LOOKUP, not by a self-join.
#   The self-join  inner_join(ed, ed, by = c("from"="to", "to"="from"))  is
#   many-to-many as soon as one ordered pair occurs twice, and dplyr now says
#   so ("Detected an unexpected many-to-many relationship"). A duplicated
#   (from, to) row vectorises to FOUR rows for that pair, so the direction
#   table silently counted the same contrast twice and the bootstrap drew it
#   twice, which understates the interval's width for exactly those edges.
#   Duplicates are now collapsed with an explicit report, the reverse edge is
#   matched by a single key lookup (one row per ordered pair by construction),
#   and the point estimates are taken from the UNROUNDED weights rather than
#   from the rounded `b` column of the printed table.

pairs <- data.frame(node_a = character(), node_b = character(),
                    b_fwd = numeric(), b_rev = numeric(), delta = numeric(),
                    stringsAsFactors = FALSE)

if (!is.null(temporal_annot) && any(temporal_annot$keep)) {
  ed <- temporal_annot[!temporal_annot$is_self, c("from", "to", "weight")]
  ed <- ed[!is.na(ed$weight), , drop = FALSE]
  
  key <- paste(ed$from, ed$to, sep = "->")
  dup <- duplicated(key) | duplicated(key, fromLast = TRUE)
  if (any(dup)) {
    message("  note: ", sum(dup), " row(s) of the temporal edge table are ",
            "duplicated (", length(unique(key[dup])), " ordered pair(s) appear ",
            "more than once). Collapsed to one row per pair; the duplicate ",
            "usually means the fitted object exposes the same network as both ",
            "a table and a matrix, so get_edges() saw it twice.")
    ed  <- ed[!duplicated(key), , drop = FALSE]
    key <- paste(ed$from, ed$to, sep = "->")
  }
  
  rev_idx <- match(paste(ed$to, ed$from, sep = "->"), key)
  keep    <- ed$from < ed$to                       # one row per unordered pair
  both    <- !is.na(rev_idx[keep])
  
  pairs <- data.frame(
    node_a = ed$from[keep],
    node_b = ed$to[keep],
    b_fwd  = ed$weight[keep],
    b_rev  = ed$weight[rev_idx[keep]],
    delta  = ed$weight[keep] - ed$weight[rev_idx[keep]],
    row.names = NULL, stringsAsFactors = FALSE)
  
  one_way <- sum(!both)
  if (one_way)
    message("  note: ", one_way, " unordered pair(s) have only one direction ",
            "above the retention threshold, so b(A->B) - b(B->A) is undefined ",
            "for them; they are dropped from the direction-difference test ",
            "(they are still in Table 3).")
  pairs <- pairs[both, , drop = FALSE]
}

if (CFG$run_direction && nrow(pairs)) {
  B <- if (CFG$FAST) 30 else 200
  cat("\ndirection-difference bootstrap: B =", B, "(slow block)\n")
  
  set.seed(CFG$seed)
  ids <- unique(dat_mod$user_id)
  draws <- matrix(NA_real_, nrow = B, ncol = nrow(pairs))
  for (b in seq_len(B)) {
    # person-level cluster bootstrap: a person sampled twice contributes two
    # distinct clusters, so each draw is rebuilt from scratch instead of
    # merging duplicate ids (which would silently shrink the sample).
    picked <- sample(seq_along(ids), length(ids), replace = TRUE)
    subs <- vector("list", length(picked))
    for (k in seq_along(picked)) {
      d_k <- dat_mod[dat_mod$user_id == ids[picked[k]], ]
      d_k$user_id <- k
      subs[[k]] <- d_k
    }
    sub <- do.call(rbind, subs)
    f_b <- tryCatch(call_supported(idiographic::fit_mlvar,
                                   list(data = sub, vars = NODES, id = "user_id",
                                        beep = "beep_index", estimator = "lmer")),
                    error = function(e) NULL)
    if (is.null(f_b)) next
    ed <- get_edges(f_b, "temporal", include_self = TRUE)
    key <- paste(ed$from, ed$to)
    for (i in seq_len(nrow(pairs))) {
      e1 <- ed$weight[match(paste(pairs$node_a[i], pairs$node_b[i]), key)]
      e2 <- ed$weight[match(paste(pairs$node_b[i], pairs$node_a[i]), key)]
      if (length(e1) && length(e2)) draws[b, i] <- e1 - e2
    }
  }
  
  qq <- function(x, p) if (all(is.na(x))) NA_real_ else
    as.numeric(stats::quantile(x, p, na.rm = TRUE))
  
  dd <- data.frame(
    edge_pair   = paste(pairs$node_a, "<->", pairs$node_b),
    delta_point = round(pairs$delta, 3),
    boot_q05    = round(apply(draws, 2, qq, p = .05), 3),
    boot_q95    = round(apply(draws, 2, qq, p = .95), 3),
    n_valid     = colSums(!is.na(draws)),
    row.names = NULL
  )
  dd$pi_excludes_zero <- with(dd, boot_q05 > 0 | boot_q95 < 0)
  write.csv(dd, file.path(CFG$out_dir, "TableS8_direction_difference.csv"),
            row.names = FALSE)
  print(dd)
}
