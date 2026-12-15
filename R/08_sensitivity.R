## =============================================================================
## 08_sensitivity.R -- Six sensitivity analyses.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 14. SENSITIVITY =============================

fit_screen <- function(dat, vars, threshold = CFG$min_abs_b, use_pi = FALSE) {
  d <- if (CFG$within_center) center_within(dat, vars) else dat
  f <- tryCatch(call_supported(idiographic::fit_mlvar,
                               list(data = d, vars = vars, id = "user_id",
                                    beep = "beep_index", estimator = "lmer")),
                error = function(e) { message("  fit failed: ", conditionMessage(e)); NULL })
  if (is.null(f)) return(NULL)
  
  ed <- get_edges(f, "temporal", include_self = TRUE)
  ed$q05 <- NA_real_; ed$q95 <- NA_real_
  
  # Percentile bands are only meaningful for the exact model they were
  # computed on. Every sensitivity variant is therefore screened on the
  # magnitude rule alone unless use_pi = TRUE (the main replicate).
  screened_with_pi <- FALSE
  if (use_pi && !is.null(st_temporal) && nrow(st_temporal)) {
    idx <- match(paste(ed$from, ed$to), paste(st_temporal$from, st_temporal$to))
    ed$q05 <- st_temporal$q05[idx]; ed$q95 <- st_temporal$q95[idx]
    screened_with_pi <- any(!is.na(ed$q05))
  }
  
  if (screened_with_pi) {
    stable_vec <- !is.na(ed$q05) & !is.na(ed$q95) &
      ((ed$q05 > 0 & ed$q95 > 0) | (ed$q05 < 0 & ed$q95 < 0))
    keep_vec <- (ed$from == ed$to) | (stable_vec & abs(ed$weight) >= threshold)
  } else {
    keep_vec <- (ed$from == ed$to) | (abs(ed$weight) >= threshold)
  }
  ed$keep <- keep_vec
  
  list(fit = f, edges = ed,
       retained = ed[ed$keep & ed$from != ed$to, ],
       screened_with_pi = screened_with_pi)
}

sens <- list()
if (CFG$run_sensitivity) {
  
  ## 14.1 alternative items: the three overlapping nodes are swapped one at a
  ## time, because qol17 ("satisfaction with ability to perform daily living
  ## activities"), phq9_d ("tired / little energy") and schlaf_5 ("interfere
  ## with daily functioning") all measure the same functional domain.
  variants <- list(
    "main (published items)"              = NODES,
    "QoL = qol1"                          = replace(NODES, NODES == "qol17", "qol1"),
    "QoL = qol19"                         = replace(NODES, NODES == "qol17", "qol19"),
    "Depression = phq9_b"                 = replace(NODES, NODES == "phq9_d", "phq9_b"),
    "Depression = phq9_f"                 = replace(NODES, NODES == "phq9_d", "phq9_f"),
    "Sleep = schlaf_3"                    = replace(NODES, NODES == "schlaf_5", "schlaf_3"),
    "Sleep = schlaf_4"                    = replace(NODES, NODES == "schlaf_5", "schlaf_4")
  )
  
  for (nm in names(variants)) {
    res <- fit_screen(dat_main, variants[[nm]],
                      use_pi = identical(sort(variants[[nm]]), sort(NODES)))
    if (is.null(res)) next
    sens[[nm]] <- res$retained
    cat(sprintf("  [sens] %-40s edges = %d\n", nm, nrow(res$retained)))
  }
  
  ## 14.2 factor scores: removes item-selection bias and shrinks item-specific
  ## error, at the cost of including the overlapping items inside the factors.
  if (is.null(fs) && grepl("substantive", CFA_FLAG))
    cat("\n  [sens] factor scores: SKIPPED. The latent covariance matrix is not ",
        "positive definite (TableS2b), so lavPredict() scores do not represent ",
        "the constructs.\n", sep = "")
  if (!is.null(fs)) {
    d_fs <- dat_main
    d_fs$stress_fs  <- fs$stress[match(d_fs$row_id, fs$row_id)]
    d_fs$depress_fs <- fs$depress[match(d_fs$row_id, fs$row_id)]
    d_fs$anxiety_fs <- fs$anxiety[match(d_fs$row_id, fs$row_id)]
    d_fs$quality_fs <- fs$quality[match(d_fs$row_id, fs$row_id)]
    d_fs$sleep_fs   <- fs$sleep[match(d_fs$row_id, fs$row_id)]
    
    fs_vars <- c("covid1", "mhem1", "stress_fs", "depress_fs", "phq9_i",
                 "anxiety_fs", "quality_fs", "sleep_fs", "sport2", "alk_1")
    res <- fit_screen(d_fs[stats::complete.cases(d_fs[fs_vars]), ], fs_vars)
    if (!is.null(res)) {
      sens[["factor scores"]] <- res$retained
      cat(sprintf("  [sens] %-40s edges = %d\n", "factor scores", nrow(res$retained)))
    }
  }
  
  ## 14.3 drop Sleep: if the anxiety-depression loop is unchanged without the
  ## sleep node, the two "channels" are closer to independent than the
  ## manuscript claims (or closer, if the edges shrink).
  res <- fit_screen(dat_main, setdiff(NODES, "schlaf_5"))
  if (!is.null(res)) {
    sens[["without Sleep node"]] <- res$retained
    ad <- res$edges[res$edges$from %in% c("gad7_c", "phq9_d") &
                      res$edges$to   %in% c("gad7_c", "phq9_d"), ]
    cat("\n  [sens] anxiety <-> depression without the Sleep node:\n")
    print(ad[, c("from", "to", "weight")])
  }
  
  ## 14.4 lag window: only pairs plausibly reflecting a one-week dynamic
  for (lim in list(c(1, 13), c(5, 9))) {
    dd <- dat_main[dat_main$lag_days >= lim[1] & dat_main$lag_days <= lim[2], ]
    if (nrow(dd) < 200) next
    res <- fit_screen(dd, NODES)
    if (!is.null(res)) {
      sens[[sprintf("lag %d-%d days only", lim[1], lim[2])]] <- res$retained
      cat(sprintf("  [sens] lag %d-%d days: edges = %d (n = %d)\n",
                  lim[1], lim[2], nrow(res$retained), nrow(dd)))
    }
  }
  
  ## 14.5 available-case vs common sample
  res <- fit_screen(dat_avail, NODES)
  if (!is.null(res)) {
    sens[["available-case per equation"]] <- res$retained
    cat(sprintf("  [sens] %-40s edges = %d\n", "available-case", nrow(res$retained)))
  }
  
  ## 14.6 scale-free threshold: b is on the original metric and the ten scales
  ## differ (0-1 to 1-5), so a fixed |b| >= 0.02 is not comparable across rows.
  ed_all <- temporal_annot
  ed_all$b_std <- ed_all$weight *
    setNames(desc$sd_within, desc$node_code)[ed_all$from] /
    setNames(desc$sd_within, desc$node_code)[ed_all$to]
  ed_all$keep_std <- ed_all$is_self | (ed_all$ci_excl0 & abs(ed_all$b_std) >= CFG$min_abs_std)
  sens[["scale-free threshold |b_std| >= 0.05"]] <- ed_all[ed_all$keep_std & !ed_all$is_self, ]
  write.csv(ed_all, file.path(CFG$out_dir, "TableS9_standardized_edges.csv"),
            row.names = FALSE)
}

if (length(sens)) {
  get_b <- function(x, from_v, to_v) {
    v <- x$weight[x$from == from_v & x$to == to_v]
    if (!length(v)) NA_real_ else round(v[1], 3)
  }
  summ <- data.frame(
    variant = names(sens),
    n_edges = sapply(sens, nrow),
    jaccard_vs_main = sapply(sens, function(x) round(jaccard(temporal_retained, x), 3)),
    sleep_dep = sapply(sens, get_b, from_v = "schlaf_5", to_v = "phq9_d"),
    sleep_anx = sapply(sens, get_b, from_v = "schlaf_5", to_v = "gad7_c"),
    anx_dep   = sapply(sens, get_b, from_v = "gad7_c",  to_v = "phq9_d"),
    row.names = NULL, stringsAsFactors = FALSE
  )
  write.csv(summ, file.path(CFG$out_dir, "TableS10_sensitivity_summary.csv"),
            row.names = FALSE)
  cat("\n--- sensitivity summary ---\n"); print(summ)
}
