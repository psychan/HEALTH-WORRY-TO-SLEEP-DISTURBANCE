## =============================================================================
## 03_mlvar.R -- Multilevel VAR, singular-fit diagnostics, dropped-node covariates and stability.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 7. ML-VAR =====================================
# Centering is done EXPLICITLY rather than left to the estimator, so the
# within-person reading does not depend on package defaults. If fit_mlvar()
# centres internally as well, the slopes are unchanged; only intercepts move.

# the random intercept is the within-person decomposition, so the series
# enter the model uncentred by default (CFG$within_center = FALSE).
# two DIFFERENT causes produce "boundary (singular) fit", and only the
# first is avoided by this choice:
#   (a) pre-centring every series removes the person means exactly, so the
#       intercept has zero variance left to estimate -> singular in EVERY
#       equation. That is why within_center stays FALSE.
#   (b) a node whose values barely differ BETWEEN persons (covid1) has no
#       random-intercept variance to estimate whatever the centring is.
#       Optimiser settings cannot fix that; the node leaves the node set in
#       section 3b and returns as a lagged covariate in section 7c.
dat_mod <- dat_main
if (CFG$within_center) dat_mod <- center_within(dat_mod, NODES)

cat("  note: 'boundary (singular) fit' warnings are expected for the ",
    "near-constant nodes (infection, worry; see TableS11). They concern the ",
    "intercept variance, not the lagged slopes.\n", sep = "")
fit <- call_supported(idiographic::fit_mlvar,
                      list(data = dat_mod, vars = NODES, id = "user_id",
                           beep = "beep_index", estimator = "lmer"))

cat("\n--- mlVAR fit ---\n")
print(tryCatch(summary(fit), error = function(e) "summary() unavailable"))

cat("\n--- idiographic API diagnostic ---\n")
cat("version            : ",
    as.character(tryCatch(utils::packageVersion("idiographic"),
                          error = function(e) "unknown")), "\n", sep = "")
cat("edge-related exports: ",
    paste(grep("edge", getNamespaceExports("idiographic"), value = TRUE,
               ignore.case = TRUE), collapse = ", "), "\n", sep = "")
ef_msg <- idiographic_edge_fun(fit)
cat("selected helper    : ",
    if (is.null(ef_msg)) "none (matrix extraction will be used)" else ef_msg$name,
    "\n", sep = "")
cat("fit class          : ", paste(class(fit), collapse = ", "), "\n", sep = "")
cat("fit elements       : ", paste(names(fit), collapse = ", "), "\n", sep = "")

## where the singular fits came from, and what is reported --------
# mlVAR obtains the within-person slope by adding a random intercept per person.
# Pre-centering each series (CFG$within_center = TRUE) removes the same
# between-person mean a second time, so the intercept has no variance left to
# estimate: lme4 puts it at 0 and flags "boundary (singular) fit" in every
# equation, and the between-subjects network becomes non-estimable (it is the
# covariance of those intercepts). The slopes themselves are unaffected, but a
# model whose intercept variance is zero everywhere is over-specified as
# written in the Methods.
# The main model therefore runs on the raw series and lets the random
# intercept do the within-person separation. Whatever singular fits remain
# (near-constant nodes: a rare binary infection, a low-prevalence worry item)
# are tabulated here instead of left in the console.

ri_sd_table <- function(vars, dat) {
  do.call(rbind, lapply(vars, function(v) {
    y <- dat[[v]]
    m <- tryCatch(lme4::lmer(y ~ 1 + (1 | user_id),
                             data = data.frame(y = y, user_id = dat$user_id)),
                  error = function(e) NULL)
    if (is.null(m))
      return(data.frame(node_code = v, sd_ri = NA_real_, icc = NA_real_,
                        singular = NA))
    vc <- as.data.frame(lme4::VarCorr(m))
    data.frame(node_code = v,
               sd_ri = round(sqrt(max(vc$vcov[1], 0)), 4),
               icc = round(vc$vcov[1] / sum(vc$vcov), 3),
               singular = lme4::isSingular(m))
  }))
}

ri_tab <- ri_sd_table(ALL_NODES, dat_mod)
ri_tab$node <- ALL_LABELS[match(ri_tab$node_code, ALL_NODES)]
ri_tab$spec <- if (CFG$within_center) "person-mean centred" else "raw series"
ri_tab <- ri_tab[, c("node_code", "node", "spec", "sd_ri", "icc", "singular")]
write.csv(ri_tab, file.path(CFG$out_dir, "TableS11_ri_sd.csv"), row.names = FALSE)
cat("\n--- random-intercept SD in the fitted model ---\n")
print(ri_tab, row.names = FALSE)
if (any(ri_tab$singular, na.rm = TRUE))
  cat("  ", sum(ri_tab$singular, na.rm = TRUE), "/", nrow(ri_tab),
      " equations sit at the boundary. This is expected for near-constant ",
      "nodes and is reported in TableS11 rather than hidden.\n", sep = "")

eq_n <- data.frame(node_code = NODES,
                   n_complete = sapply(NODES, function(v) sum(!is.na(dat_mod[[v]]))))
eq_n$node <- LABELS[match(eq_n$node_code, NODES)]
write.csv(eq_n, file.path(CFG$out_dir, "TableS4_per_node_n.csv"), row.names = FALSE)

## ======================= 7c. DROPPED NODES AS LAGGED COVARIATES ============
# A node that cannot support a random intercept can still act as a PREDICTOR:
# entering it as a level-1 fixed covariate costs no random-effect parameter for
# it. Each retained outcome is therefore regressed on its own lag plus the
# lagged non-estimable node(s), with a random intercept for the OUTCOME only.
# If the paper's claim is "COVID-19 predicts later mental health", this is the
# equation to read it from once covid1 has left the node set; it keeps the
# same persons and the same weekly occasions as the main model.
# Set between_within = TRUE to add the person mean of the covariate, which
# separates its stable between-person level from its within-person deviation
# (the standard between-within decomposition; the random intercept alone does
# not do this for a level-1 binary predictor).

fit_lagged_covariate <- function(dat, outcomes, covariates,
                                 id = "user_id", beep = "beep_index",
                                 between_within = FALSE) {
  lag_vars <- unique(c(outcomes, covariates))
  d <- dat %>%
    arrange(.data[[id]], .data[[beep]]) %>%
    group_by(.data[[id]]) %>%
    mutate(across(all_of(lag_vars), ~ dplyr::lag(.x), .names = "{.col}_lag")) %>%
    ungroup()
  need <- c(paste0(outcomes, "_lag"), paste0(covariates, "_lag"), outcomes)
  d <- d[stats::complete.cases(d[, need, drop = FALSE]), , drop = FALSE]
  
  if (between_within)
    for (cv in covariates)
      d[[paste0(cv, "_pm")]] <- ave(d[[cv]], d[[id]], FUN = mean, na.rm = TRUE)
  
  do.call(rbind, lapply(outcomes, function(v) {
    rhs <- c(paste0(v, "_lag"), paste0(covariates, "_lag"),
             if (between_within) paste0(covariates, "_pm"))
    fml <- stats::as.formula(sprintf("%s ~ %s + (1 | %s)", v,
                                     paste(rhs, collapse = " + "), id))
    m <- tryCatch(lme4::lmer(fml, data = d, REML = TRUE), error = function(e) NULL)
    if (is.null(m)) {
      message(" 7c: model for ", v, " failed; skipped")
      return(NULL)
    }
    cf  <- summary(m)$coefficients
    rows <- grep(paste0("^(", paste(covariates, collapse = "|"), ")(_lag|_pm)$"),
                 rownames(cf))
    data.frame(outcome = v,
               predictor = sub("_lag$", "_t-1", rownames(cf)[rows]),
               b  = round(cf[rows, "Estimate"], 4),
               se = round(cf[rows, "Std. Error"], 4),
               t  = round(cf[rows, "t value"], 3),
               n_obs = stats::nobs(m),
               singular = lme4::isSingular(m),
               stringsAsFactors = FALSE)
  }))
}

if (length(dropped_nodes)) {
  cov_tab <- fit_lagged_covariate(dat_main, NODES, dropped_nodes,
                                  between_within = FALSE)
  if (!is.null(cov_tab) && nrow(cov_tab)) {
    write.csv(cov_tab, file.path(CFG$out_dir, "TableS13_lagged_covariates.csv"),
              row.names = FALSE)
    cat("\n--- dropped node(s) as lagged covariates ---\n")
    print(cov_tab, row.names = FALSE)
    cat("  a level-1 predictor does not need a random intercept, so no ",
        "singular fit is expected in these rows; a remaining singular flag ",
        "means the OUTCOME is still flat and belongs in the same screen.\n",
        sep = "")
  }
}

## ============================ 8. STABILITY ================================
# WARNING about a trap in the API: the `estimator` argument of
# estimate_stability() is NOT the fitting engine used by fit_mlvar(). It selects
# the network type and only accepts "var", "graphical_var", "mlvar", "usem",
# "gimme"; passing fit_mlvar()'s engine ("lmer") fails with
#   "'arg' should be one of "var", "graphical_var", "mlvar", "usem", "gimme"
# The value is therefore validated against the installed version's own allowed
# set at run time, not hard-coded.

st  <- NULL
STAB <- NULL

stability_choices <- local({
  f <- formals(idiographic::estimate_stability)$estimator
  v <- tryCatch(eval(f), error = function(e) NULL)
  if (is.character(v)) v else NULL
})

pick_stability_estimator <- function(preferred = CFG$stability_estimator) {
  if (is.null(stability_choices)) return(preferred)
  if (preferred %in% stability_choices) return(preferred)
  cand <- intersect(c("mlvar", "var", "graphical_var", "usem", "gimme"),
                    stability_choices)
  if (!length(cand)) return(preferred)
  message("  note: '", preferred, "' is not accepted by estimate_stability(); ",
          "using '", cand[1], "'")
  cand[1]
}

# Pull the percentile table out of whatever slot/shape this version returns.
stability_frame <- function(st) {
  if (is.null(st) || !is.list(st)) return(NULL)
  raw <- NULL
  for (nm in c("stability", "stability_edges", "edges", "percentiles")) {
    if (!is.null(st[[nm]])) { raw <- st[[nm]]; break }
  }
  if (is.null(raw)) {
    for (nm in names(st)) {
      x <- st[[nm]]
      if (is.data.frame(x) && "from" %in% names(x)) { raw <- x; break }
      if (is.list(x) && !is.data.frame(x) && !is.null(names(x))) { raw <- x; break }
    }
  }
  if (is.null(raw)) return(NULL)
  if (is.data.frame(raw)) return(as.data.frame(raw))
  if (is.list(raw)) {
    out <- do.call(rbind, lapply(names(raw), function(nm) {
      d <- tryCatch(as.data.frame(raw[[nm]]), error = function(e) NULL)
      if (is.null(d) || !nrow(d)) return(NULL)
      if (!"network" %in% names(d)) d$network <- nm
      d
    }))
    return(as.data.frame(out))
  }
  NULL
}

if (CFG$run_stability) {
  st_est <- pick_stability_estimator()
  cat("\nstability screening: estimator =", st_est,
      "| resamples =", CFG$n_resamples, "\n")
  
  st_args <- list(data = dat_mod, vars = NODES, estimator = st_est,
                  id = "user_id", beep = "beep_index",
                  n_resamples = CFG$n_resamples, seed = CFG$seed)
  
  st <- tryCatch(
    call_supported(idiographic::estimate_stability, st_args),
    error = function(e) { message("stability screening failed: ",
                                  conditionMessage(e)); NULL })
  
  # one conservative retry, so a missing optional dependency does not silently
  # drop the whole screening step (a different network type is reported)
  if (is.null(st) && "var" %in% (stability_choices %||% "var")) {
    message("  retrying with estimator = 'var'")
    st_args$estimator <- "var"
    st <- tryCatch(call_supported(idiographic::estimate_stability, st_args),
                   error = function(e) { message("  retry failed: ",
                                                 conditionMessage(e)); NULL })
  }
  
  if (!is.null(st)) saveRDS(st, file.path(CFG$out_dir, "stability_object.rds"))
  
  STAB <- stability_frame(st)
  if (!is.null(STAB)) {
    need <- c("from", "to", "q05", "q95")
    if (!all(need %in% names(STAB))) {
      message("  note: percentile table lacks ",
              paste(setdiff(need, names(STAB)), collapse = ", "),
              " (columns found: ", paste(names(STAB), collapse = ", "),
              "); screening falls back to the magnitude rule.")
      STAB <- NULL
    } else if (!"network" %in% names(STAB)) {
      message("  note: no 'network' column in the percentile table; ",
              "treating all rows as temporal.")
      STAB$network <- "temporal"
    } else {
      STAB$from <- as.character(STAB$from)
      STAB$to   <- as.character(STAB$to)
    }
  }
  cat("percentile rows returned:", if (is.null(STAB)) 0 else nrow(STAB), "\n")
}
