## =============================================================================
## 02_descriptives_cfa.R -- Descriptives/ICC table and the confirmatory measurement model.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 5. DESCRIPTIVES + ICC ========================

desc_one <- function(v, dat) {
  y  <- dat[[v]]; id <- dat$user_id; ok <- !is.na(y)
  pm <- tapply(y[ok], id[ok], mean)
  icc <- NA_real_
  m <- tryCatch(lme4::lmer(y ~ 1 + (1 | id), data = data.frame(y = y[ok], id = id[ok])),
                error = function(e) NULL)
  if (!is.null(m)) {
    vc  <- as.data.frame(lme4::VarCorr(m))
    icc <- vc$vcov[1] / sum(vc$vcov)
  }
  w <- y[ok] - pm[as.character(id[ok])]
  data.frame(node_code = v, n = sum(ok), pct_missing = round(100 * mean(!ok), 2),
             mean = round(mean(y[ok]), 3),
             sd_total = round(stats::sd(y[ok]), 3),
             sd_within = round(stats::sd(w), 3),
             sd_between = round(stats::sd(pm), 3),
             icc = round(icc, 3),
             min = min(y[ok]), max = max(y[ok]),
             pct_at_floor = round(100 * mean(y[ok] == min(y[ok])), 2),
             row.names = NULL)
}

desc <- do.call(rbind, lapply(ALL_NODES, desc_one, dat = dat_main))
desc$node <- ALL_LABELS[match(desc$node_code, ALL_NODES)]
write.csv(desc, file.path(CFG$out_dir, "Table2_descriptives.csv"), row.names = FALSE)
cat("\n--- descriptives (main sample) ---\n"); print(desc)

cat("\nCOVID-19 positive weekly observations: ",
    sum(dat_main$covid1 == 1, na.rm = TRUE), "of",
    sum(!is.na(dat_main$covid1)),
    sprintf("(%.1f%%)\n", 100 * mean(dat_main$covid1 == 1, na.rm = TRUE)))

## ============================ 6. CFA ========================================
# Selecting each node by its own highest standardised loading and then reusing
# that item inflates the item's reliability (winner's curse). The CFA is kept
# for Table S1, but the network is re-estimated from factor scores and from
# a priori alternative items in section 14.

model_cfa <- '
    stress  =~ phqd_a + phqd_a1 + phqd_a2 + phqd_a3 + phqd_a4 + phqd_b + phqd_c +
               phqd_d + phqd_e + phqd_f + phqd_g + phqd_h + phqd_i + phqd_j + phqd_k
    depress =~ phq9_a + phq9_b + phq9_c + phq9_d + phq9_e + phq9_f + phq9_g + phq9_h
    anxiety =~ gad7_a + gad7_b + gad7_c + gad7_d + gad7_e + gad7_f + gad7_g
    quality =~ qol1 + qol2 + qol10 + qol12 + qol17 + qol19 + qol20 + qol23
    sleep   =~ schlaf_1 + schlaf_2 + schlaf_3 + schlaf_4 + schlaf_5 + schlaf_6 + schlaf_7
'

fit_cfa <- tryCatch(
  lavaan::cfa(model_cfa, data = dat_main, cluster = "user_id", missing = "listwise"),
  error = function(e) {
    message("  clustered CFA failed (", conditionMessage(e),
            "); falling back to a non-clustered CFA. Loadings are unchanged, ",
            "only standard errors/CFI differ.")
    lavaan::cfa(model_cfa, data = dat_main, missing = "listwise")
  })
cfa_fit <- lavaan::fitMeasures(fit_cfa, c("chisq", "df", "cfi", "tli", "rmsea",
                                          "srmr", "aic", "bic"))
write.csv(as.data.frame(cfa_fit), file.path(CFG$out_dir, "TableS2_cfa_fit.csv"))

std <- lavaan::standardizedSolution(fit_cfa)
loadings <- std[std$op == "=~", c("lhs", "rhs", "est.std", "se", "pvalue")]
names(loadings) <- c("construct", "item", "std_all", "se", "p")
loadings$selected_item <- ave(loadings$std_all, loadings$construct,
                              FUN = function(x) seq_along(x) == which.max(x))
write.csv(loadings, file.path(CFG$out_dir, "TableS3_cfa_loadings.csv"), row.names = FALSE)

## --- v5: inspect the latent covariance matrix instead of assuming it --------
# lavaan warns "covariance matrix of latent variables is not positive
# definite" when two construct correlations reach 1 or a factor variance
# collapses (Heywood). Fit indices from such a model are not interpretable
# (CFI can exceed 1, RMSEA can reach 0), and lavPredict() falls back on a
# generalised inverse, so factor scores stop representing the construct.
# None of this touches the VAR, whose nodes are single items. Everything is
# written out so the warning is resolved in the supplement rather than left
# in the console, and the factor-score sensitivity is gated on it.

lv_cov   <- tryCatch(lavaan::lavInspect(fit_cfa, "cov.lv"), error = function(e) NULL)
lv_cor   <- tryCatch(lavaan::lavInspect(fit_cfa, "cor.lv"), error = function(e) NULL)
lv_theta <- tryCatch(lavaan::lavInspect(fit_cfa, "theta"),  error = function(e) NULL)
lv_eig   <- if (!is.null(lv_cov))
  eigen(lv_cov, symmetric = TRUE, only.values = TRUE)$values else NULL

CFA_MAX_R <- if (!is.null(lv_cor)) max(abs(lv_cor[upper.tri(lv_cor)]), na.rm = TRUE) else NA_real_
CFA_MIN_EIG <- if (!is.null(lv_eig)) min(lv_eig, na.rm = TRUE) else NA_real_
CFA_MIN_RESID <- if (!is.null(lv_theta)) min(diag(lv_theta), na.rm = TRUE) else NA_real_

# Decision rule, stated in advance so the verdict is not read off the output:
#   boundary      max |r| < 1.02 and min eigenvalue > -0.01  -> report only
#   substantive   max |r| >= 1.05 or min eigenvalue <= -0.05 -> do not
#                 interpret fit indices, do not use factor scores
#   intermediate  anything in between -> report both, keep factor scores but
#                 print them with a caveat
CFA_FLAG <- if (is.na(CFA_MAX_R))
  "not available" else if (CFA_MIN_RESID < 0)
    "substantive (negative residual variance)" else if (CFA_MAX_R >= 1.05 || CFA_MIN_EIG <= -0.05)
      "substantive" else if (CFA_MAX_R < 1.02 && CFA_MIN_EIG > -0.01)
        "boundary (report only)" else "intermediate"

lv_checks <- data.frame(
  check = c("converged", "post.check", "max |latent correlation|",
            "min eigenvalue of cov.lv", "min residual variance",
            "number of negative residual variances", "verdict"),
  value = c(
    as.character(tryCatch(lavaan::lavInspect(fit_cfa, "converged"), error = function(e) NA)),
    as.character(tryCatch(lavaan::lavInspect(fit_cfa, "post.check"), error = function(e) NA)),
    round(CFA_MAX_R, 4), round(CFA_MIN_EIG, 4), round(CFA_MIN_RESID, 4),
    if (is.null(lv_theta)) NA else sum(diag(lv_theta) < 0, na.rm = TRUE),
    CFA_FLAG), stringsAsFactors = FALSE)
write.csv(lv_checks, file.path(CFG$out_dir, "TableS2b_lv_checks.csv"), row.names = FALSE)

if (!is.null(lv_cor)) {
  ut <- upper.tri(lv_cor)
  pairs <- data.frame(factor_a = rownames(lv_cor)[row(lv_cor)[ut]],
                      factor_b = colnames(lv_cor)[col(lv_cor)[ut]],
                      r = round(lv_cor[ut], 3), stringsAsFactors = FALSE)
  pairs <- pairs[order(-abs(pairs$r)), ]
  write.csv(pairs, file.path(CFG$out_dir, "TableS2c_lv_correlations.csv"),
            row.names = FALSE)
  cat("\n--- latent correlations (top 3) ---\n")
  print(utils::head(pairs, 3), row.names = FALSE)
}

cat("\n--- latent covariance check: ", CFA_FLAG, " ---\n", sep = "")
cat("  max |r| = ", round(CFA_MAX_R, 3), " | min eigenvalue = ",
    round(CFA_MIN_EIG, 4), " | min residual variance = ",
    round(CFA_MIN_RESID, 4), "\n", sep = "")
if (grepl("substantive", CFA_FLAG))
  cat("  Fit indices in TableS2 are written but are NOT interpreted: a ",
      "non-positive-definite latent covariance invalidates them. See ",
      "TableS2b/S2c and the supplement note.\n", sep = "")

# --- item selection, cross-checked with single-construct models -------------
# The manuscript selects each node's item by the highest standardised loading
# in the JOINT model. That selection is kept unchanged (changing it would
# change the whole network), but the same rule is applied to five
# single-construct models so a reviewer can see whether the joint model's
# near-boundary correlations moved anything.
cfa_items <- local({
  pt <- tryCatch(lavaan::lavaanify(model_cfa), error = function(e) NULL)
  if (is.null(pt)) return(NULL)
  split(pt$rhs[pt$op == "=~"], pt$lhs[pt$op == "=~"])
})
sel_single <- NULL
if (!is.null(cfa_items)) {
  sel_single <- do.call(rbind, lapply(names(cfa_items), function(f) {
    items <- cfa_items[[f]]
    m <- tryCatch(lavaan::cfa(paste0("f =~ ", paste(items, collapse = " + ")),
                              data = dat_main, missing = "listwise"),
                  error = function(e) NULL)
    if (is.null(m)) return(NULL)
    st <- tryCatch(lavaan::standardizedSolution(m), error = function(e) NULL)
    if (is.null(st)) return(NULL)
    ld <- st[st$op == "=~", ]
    data.frame(construct = f, item_single = ld$rhs[which.max(ld$est.std)],
               load_single = round(max(ld$est.std, na.rm = TRUE), 3),
               stringsAsFactors = FALSE)
  }))
}
if (!is.null(sel_single)) {
  sel_joint <- loadings[loadings$selected_item, c("construct", "item", "std_all")]
  names(sel_joint) <- c("construct", "item_joint", "load_joint")
  sel_cmp <- merge(sel_joint, sel_single, by = "construct", all = TRUE)
  sel_cmp$same_item <- sel_cmp$item_joint == sel_cmp$item_single
  write.csv(sel_cmp, file.path(CFG$out_dir, "TableS3b_item_selection.csv"),
            row.names = FALSE)
  cat("\n--- item selection: joint vs single-construct model ---\n")
  print(sel_cmp, row.names = FALSE)
  if (any(!sel_cmp$same_item, na.rm = TRUE))
    cat("  note: the two rules disagree for ",
        sum(!sel_cmp$same_item, na.rm = TRUE),
        " construct(s). The joint selection is kept for comparability with the ",
        "manuscript; the alternative is in TableS3b.\n", sep = "")
}

# Factor scores for section 14.2: fitted separately without clustering and
# with FIML, so that scores exist for every MAIN row (clustered listwise CFA
# returns fewer rows than the data frame and would silently misalign).
fs <- NULL
fs_fit <- tryCatch(lavaan::cfa(model_cfa, data = dat_main, missing = "fiml"),
                   error = function(e) NULL)
if (!is.null(fs_fit) && grepl("substantive", CFA_FLAG)) {
  message("  note: latent covariance is not positive definite; factor scores ",
          "are not interpretable and section 14.2 is skipped (TableS2b)")
  fs_fit <- NULL
}
if (!is.null(fs_fit)) {
  scores <- tryCatch(lavaan::lavPredict(fs_fit, type = "lv"), error = function(e) NULL)
  if (!is.null(scores) && nrow(scores) == nrow(dat_main)) {
    fs <- as.data.frame(scores)
    fs$row_id <- dat_main$row_id
  } else {
    message("  note: factor scores could not be aligned to the main sample; ",
            "section 14.2 will be skipped")
  }
}
