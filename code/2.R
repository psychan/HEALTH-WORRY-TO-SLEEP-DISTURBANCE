###############################################################################
#  Reproducible analysis code for
#  "From Health Worry to Sleep Disturbance: Uncovering the Temporal Pathways
#   of Mental Health During the Pandemic"
#
#  What this script does
#  ---------------------
#  1. Rebuilds the analysis sample from the raw app export, with an explicit
#     sample-flow table and one single sample shared by all ten equations.
#  2. Reports descriptives, ICCs, floor effects and the REALISED lag spacing
#     (none of which appear in the manuscript).
#  3. Fits the ten-node multilevel VAR with explicit person-mean centering,
#     then screens edges with the published rule and AUDITS every percentile
#     band against its point estimate.
#  4. Produces Table 1-4 / S1-S10 equivalents and Figures 1-2 with a verified
#     arrow orientation.
#  5. Adds the analyses needed to support the within-person, bidirectional and
#     "bridging hub" claims: bridge strength, direction-difference bootstrap,
#     and six sensitivity analyses (item overlap, factor scores, dropped node,
#     lag window, available-case sample, scale-free threshold).
#
#  Run:      Rscript 01_reproduce_main.R
#  Input:    ./data/EMA1.csv   (see README.md for the required columns)
#  Output:   ./output/
#
#  Tested with R 4.3.3; package versions are written to output/package_versions.csv.
###############################################################################

## ============================ 0. CONFIG =====================================

CFG <- list(
  data_file     = file.path("D:/data/app", "EMA1.csv"),
  out_dir       = "output1",
  min_waves     = 3,        # manuscript: "at least three waves"
  min_abs_b     = 0.02,     # |b| retention threshold, ORIGINAL metric
  min_abs_std   = 0.05,     # |b_std| threshold, scale-free sensitivity
  min_abs_r     = 0.05,     # |r| retention threshold, contemporaneous
  n_resamples   = 1000,      # published run used 100; use 1000 for the final paper
  # v6: estimability screen (section 3b). A node whose between-person SD falls
  # below min_sd_between, or a binary node with fewer than min_pos_persons
  # positive persons, cannot carry a random intercept and is handled as a
  # lagged covariate instead. force_drop removes nodes regardless of the
  # screen, for the case where lme4 still collapses their RI variance.
  min_sd_between  = 1e-3,
  min_pos_persons = 10,
  force_drop      = character(0),   # e.g. c("covid1")
  stability_estimator = "mlvar",  # network type for estimate_stability(), validated below
  seed          = 1,
  # v4: FALSE. mlVAR already separates within- from between-person variance
  # through the random intercept; pre-centering removes it a second time and
  # makes every intercept singular (see section 7). Set TRUE only to run the
  # centering check, which is reported separately (TableS11b).
  within_center = FALSE,
  run_center_check = TRUE,  # compare centred vs raw slopes once (TableS11b)
  run_stability = TRUE,
  run_bridge    = TRUE,
  run_figure    = TRUE,
  run_sensitivity = TRUE,
  run_direction = TRUE,
  FAST          = FALSE     # TRUE = quick smoke test (skips slow blocks)
)

if (CFG$FAST) {
  CFG$run_sensitivity <- FALSE
  CFG$run_direction   <- FALSE
  CFG$run_center_check <- FALSE
}

if (!file.exists(CFG$data_file)) {
  alt <- file.path("data", "EMA1.csv")
  if (file.exists(alt)) {
    message("  input not found at the author path; using ", alt)
    CFG$data_file <- alt
  }
}

dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(CFG$seed)
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE)

## ============================ 1. PACKAGES ===================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(lavaan)
  library(lme4)
  library(idiographic)
  library(qgraph)
})

optional <- function(pkg, why) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok) message(sprintf("[skip] '%s' not installed: %s", pkg, why))
  ok
}
HAS_NETWORKTOOLS <- optional("networktools", "bridge centrality (section 11)")

## ============================ 2. HELPERS ====================================

`%||%` <- function(a, b) if (is.null(a)) b else a

# Call a function with only the arguments it declares. Supplements otherwise
# break whenever fit_mlvar()/estimate_stability() change their signature.
call_supported <- function(fun, args) {
  fml <- names(formals(fun))
  if ("..." %in% fml) return(do.call(fun, args))
  keep    <- intersect(names(args), fml)
  dropped <- setdiff(names(args), keep)
  if (length(dropped))
    message("  note: an idiographic function ignores arg(s): ",
            paste(dropped, collapse = ", "))
  do.call(fun, args[keep])
}

FLOW <- data.frame(step = character(), n_rows = integer(),
                   n_persons = integer(), note = character(), stringsAsFactors = FALSE)
flow_add <- function(step, dat, note = "") {
  FLOW <<- rbind(FLOW, data.frame(step = step, n_rows = nrow(dat),
                                  n_persons = dplyr::n_distinct(dat$user_id),
                                  note = note, stringsAsFactors = FALSE))
  invisible(NULL)
}

center_within <- function(dat, vars, id = "user_id") {
  for (v in vars) {
    m <- ave(dat[[v]], dat[[id]], FUN = function(x) mean(x, na.rm = TRUE))
    dat[[v]] <- dat[[v]] - m
  }
  dat
}

# --- network extraction that does not assume idiographic::edges() exists ----
# Failure mode this replaces: `idiographic::edges` fails outright when the
# package does not export an `edges` function (and `edges(fit, ...)` after
# library(idiographic) then resolves to igraph's generic, which errors on a
# non-graph object). Resolution order: exported helper -> S3 method ->
# matrix stored on the fitted object.

ns_get <- function(name, pkg = "idiographic") {
  ns <- tryCatch(asNamespace(pkg), error = function(e) NULL)
  if (is.null(ns) || !exists(name, envir = ns, inherits = FALSE)) return(NULL)
  get(name, envir = ns, inherits = FALSE)
}

idiographic_edge_fun <- function(fit = NULL) {
  for (nm in c("edges", "edge_table", "get_edges", "network_edges", "extract_edges")) {
    f <- ns_get(nm)
    if (!is.null(f) && is.function(f)) return(list(name = nm, fun = f))
  }
  if (!is.null(fit)) {
    for (cl in class(fit)) {
      f <- tryCatch(utils::getS3method("edges", cl, optional = TRUE),
                    error = function(e) NULL)
      if (!is.null(f) && is.function(f))
        return(list(name = paste0("edges.", cl), fun = f))
    }
  }
  NULL
}

normalise_edges <- function(out) {
  if (!is.data.frame(out)) return(NULL)
  nm <- tolower(names(out))
  if (!all(c("from", "to") %in% nm)) return(NULL)
  names(out)[match(c("from", "to"), nm)] <- c("from", "to")
  wcol <- intersect(c("weight", "b", "estimate", "coef", "value", "strength"), nm)
  if (length(wcol)) names(out)[match(wcol[1], nm)] <- "weight"
  out$from <- as.character(out$from)
  out$to   <- as.character(out$to)
  out
}

matrix_edges <- function(fit, network) {
  cands <- if (network == "temporal")
    c("temporal", "temporal_network", "lagged", "temporal_net")
  else c("contemporaneous", "contemp", "contemporaneous_network", "contemp_network")
  # v6: the fitted node set can be SMALLER than the header NODES after the
  # estimability gate (section 3b), so the square-matrix fallback compares
  # against the number of variables actually fitted, not against a constant.
  nv <- tryCatch(length(fit$vars), error = function(e) NA_integer_)
  if (is.na(nv) || nv < 3) nv <- length(NODES)
  M <- NULL
  for (nm in cands) {
    x <- fit[[nm]]
    if (!is.null(x) && (is.matrix(x) || is.data.frame(x))) { M <- x; break }
  }
  if (is.null(M)) {
    for (nm in names(fit)) {
      x <- fit[[nm]]
      if (is.matrix(x) && nrow(x) == ncol(x) && nrow(x) == nv) { M <- x; break }
    }
  }
  if (is.null(M)) return(NULL)
  if (is.data.frame(M)) {
    d <- normalise_edges(M)
    if (!is.null(d)) return(d)
  }
  d <- as.data.frame(as.table(M))
  names(d) <- c("to", "from", "weight")     # mlVAR convention: rows = outcome
  d$to <- as.character(d$to); d$from <- as.character(d$from)
  d$weight <- as.numeric(d$weight)
  attr(d, "orientation") <- "assumed rows=to (outcome), columns=from (predictor)"
  d
}

get_edges <- function(fit, network = "temporal", include_self = FALSE) {
  ef  <- idiographic_edge_fun(fit)
  out <- NULL
  
  if (!is.null(ef)) {
    fml   <- names(formals(ef$fun))
    first <- intersect(c("object", "fit", "x", "model", "mlvar", "results", "res"),
                       fml)
    a <- list()
    if (length(first)) a[[first[1]]] <- fit
    if ("network" %in% fml)      a$network      <- network
    if ("include_self" %in% fml) a$include_self <- include_self
    if (!length(a)) a <- list(fit)                       # positional fallback
    out <- tryCatch(do.call(ef$fun, a), error = function(e) NULL)
    if (is.list(out) && !is.data.frame(out)) {           # one table per network
      cand <- intersect(c(network, paste0(network, "_network"), "edges"), names(out))
      if (length(cand)) out <- out[[cand[1]]]
    }
    out <- normalise_edges(out)
    if (!is.null(out)) attr(out, "source") <- paste0("idiographic::", ef$name)
  }
  
  if (is.null(out)) {
    out <- matrix_edges(fit, network)
    if (!is.null(out)) attr(out, "source") <- "matrix stored on the fitted object"
  }
  
  if (is.null(out))
    stop("Could not extract the ", network, " network. The diagnostic printed ",
         "above lists the fitted object's elements; paste it into the issue ",
         "report. Nothing is guessed, because a wrong orientation would ",
         "reverse every arrow.")
  
  # v6: one row per ordered pair. A duplicated (from, to) means the extractor
  # handed back the same pair twice, which double-counts it everywhere
  # downstream (retention counts, Table S6, Figure 1, and the direction
  # self-join, which is what raised dplyr's many-to-many warning). Identical
  # weights -> harmless duplication, collapsed. DIFFERENT weights -> the
  # extractor returned more than one network under the same key, which is a
  # real problem and is reported rather than silently averaged.
  if (nrow(out)) {
    k <- paste(out$from, out$to, sep = "->")
    if (anyDuplicated(k)) {
      d <- out[k %in% k[duplicated(k)], , drop = FALSE]
      same_w <- all(tapply(d$weight, paste(d$from, d$to),
                           function(x) length(unique(round(x, 6))) == 1))
      message("  note: ", sum(duplicated(k)), " duplicate (from, to) row(s) in ",
              "the ", network, " table (",
              paste(unique(k[duplicated(k)]), collapse = ", "), "). ",
              if (same_w) "Weights are identical, so they are collapsed."
              else paste0("WEIGHTS DIFFER for the same pair -- the extractor ",
                          "returned more than one weight per edge. The first ",
                          "row is kept, but verify Table S6 and Figure 1 ",
                          "before interpreting."))
      out <- out[!duplicated(k), , drop = FALSE]
    }
  }
  out
}

# Print the largest cross-node weights (and both directions of one known
# asymmetric pair) so that a matrix-extraction orientation can be eyeballed
# against the published tables before anything is interpreted.
report_edge_sanity <- function(ed, top = 4) {
  cross <- ed[ed$from != ed$to, , drop = FALSE]
  if (!nrow(cross)) return(invisible(NULL))
  cross <- cross[order(-abs(cross$weight)), , drop = FALSE]
  src <- attr(ed, "source")
  ori <- attr(ed, "orientation")
  cat("  source:", src, if (!is.null(ori)) paste0(" | ", ori) else "", "\n")
  print(utils::head(cross[, c("from", "to", "weight")], top), row.names = FALSE)
  if (all(c("covid1", "alk_1") %in% c(ed$from, ed$to))) {
    f <- ed$weight[ed$from == "covid1" & ed$to == "alk_1"]
    r <- ed$weight[ed$from == "alk_1" & ed$to == "covid1"]
    cat("  orientation check  COVID-19 -> Alcohol:",
        if (length(f)) round(f[1], 3) else NA, "| Alcohol -> COVID-19:",
        if (length(r)) round(r[1], 3) else NA, "\n")
  }
  invisible(NULL)
}


edge_key <- function(d) paste(d$from, d$to, sep = "->")
jaccard  <- function(a, b) {
  A <- edge_key(a); B <- edge_key(b)
  if (!length(A) && !length(B)) return(1)
  length(intersect(A, B)) / length(union(A, B))
}

## ============================ 3. DATA PREPARATION ===========================
# One documented pipeline. The original script built the analysis frame twice
# (ema_clean and df) and wrote missing values as 999 into EMA2.csv; both are
# removed here, because 999 would be read as a valid response by any estimator.

if (!file.exists(CFG$data_file))
  stop("Input not found: ", CFG$data_file,
       "\nPlace the app export at data/EMA1.csv (see README, section 2).")
raw <- read.csv(CFG$data_file, stringsAsFactors = FALSE, na.strings = c("NA", ""))
flow_add("raw export", raw)

dat <- raw %>%
  mutate(collected_at = lubridate::dmy_hm(collected_at),
         user_id      = as.integer(user_id)) %>%
  filter(!is.na(collected_at))
flow_add("valid timestamp", dat)

# (1) one entry per person-day: earliest entry wins
dat <- dat %>%
  mutate(date_only = as.Date(collected_at)) %>%
  arrange(user_id, collected_at) %>%
  group_by(user_id, date_only) %>%
  slice_min(order_by = collected_at, n = 1, with_ties = FALSE) %>%
  ungroup()
flow_add("one entry per calendar day", dat)

# (2) elapsed days since the person's first retained entry
dat <- dat %>%
  arrange(user_id, collected_at) %>%
  group_by(user_id) %>%
  mutate(days_diff = as.numeric(difftime(collected_at, first(collected_at),
                                         units = "days"))) %>%
  ungroup()

# (3) consecutive 7-day blocks anchored on that first entry
dat <- dat %>%
  mutate(beep_index = floor(days_diff / 7) + 1) %>%
  group_by(user_id) %>%
  filter(n_distinct(beep_index) >= CFG$min_waves) %>%
  ungroup()
flow_add(sprintf(">= %d weekly blocks per person", CFG$min_waves), dat)

# (4) one observation per person-block: earliest entry wins
dat <- dat %>%
  arrange(user_id, days_diff) %>%
  group_by(user_id, beep_index) %>%
  slice_min(order_by = days_diff, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(row_id = row_number())
flow_add("one observation per weekly block", dat)

# (5) the spacing of the lag the model actually uses. fit_mlvar() lags by
#     row order inside a person, NOT by beep_index arithmetic, so a lag can
#     span two days or two months. That has to be quantified, not assumed.
dat <- dat %>%
  arrange(user_id, beep_index) %>%
  group_by(user_id) %>%
  mutate(prev_exists = !is.na(lag(beep_index)),
         gap_blocks  = beep_index - lag(beep_index),
         lag_days    = days_diff - lag(days_diff)) %>%
  ungroup()

NODES <- c("covid1",   # current COVID-19 infection (0/1)
           "mhem1",    # general self-rated health (1 very good - 5 very bad)
           "phqd_a",   # health worry / pandemic stressor (0-2)
           "phq9_d",   # depressive symptoms (0-3)
           "phq9_i",   # suicidal / self-harm ideation (0-3)
           "gad7_c",   # anxiety symptoms (0-3)
           "qol17",    # quality of life (1-5, higher = better)
           "schlaf_5", # sleep-related functional interference (0-4)
           "sport2",   # physical activity (1-5)
           "alk_1")    # alcohol use days (0-4)

LABELS <- c("COVID-19", "Health", "Stressor", "Depression", "Self-Harm",
            "Anxiety", "QoL", "Sleep", "Exercise", "Alcohol")

dat$covid1[dat$covid1 == 2] <- 0    # "already recovered" collapsed to 0
dat[NODES] <- lapply(dat[NODES], as.numeric)

# Printed so that no reader (and no future co-author) mis-reads the sign of
# the Health and QoL weights.
SIGN_LEGEND <- data.frame(
  node_code = NODES,
  node = LABELS,
  higher_value_means = c("currently infected", "POORER self-rated health",
                         "more health worry", "more depressive symptoms",
                         "more suicidal ideation", "more anxiety symptoms",
                         "BETTER quality of life", "more sleep interference",
                         "more frequent exercise", "more drinking days"),
  stringsAsFactors = FALSE
)
write.csv(SIGN_LEGEND, file.path(CFG$out_dir, "Table1_node_coding.csv"),
          row.names = FALSE)

## ---------- two sample definitions where the manuscript had one ----------
complete_all <- stats::complete.cases(dat[, NODES])

# MAIN: every occasion with complete data on all ten nodes AND a preceding
# occasion. All ten equations are fitted on exactly these rows, so the two
# directions of a pair rest on the same information.
dat_main <- dat %>% filter(prev_exists, complete_all) %>% arrange(user_id, beep_index)
flow_add("complete on 10 nodes + lag available (MAIN)", dat_main)

# AVAILABLE: all weekly occasions; lmer handles the NAs per equation.
dat_avail <- dat %>% filter(prev_exists) %>% arrange(user_id, beep_index)
flow_add("all weekly occasions (available-case sensitivity)", dat_avail)

write.csv(FLOW, file.path(CFG$out_dir, "TableS0_sample_flow.csv"), row.names = FALSE)
cat("\n--- sample flow ---\n"); print(FLOW)

## ======================= 3b. NODE ESTIMABILITY GATE ========================
# WHY THIS BLOCK EXISTS
#   fit_mlvar() fits each equation as
#       y_t ~ lagged slopes + (1 | user_id)                [lmer]
#   Two things must then be non-degenerate for the model to be identified:
#     (i)  the random-intercept variance of the OUTCOME, otherwise lme4 lands
#          on the boundary and reports "boundary (singular) fit"; and
#     (ii) the covariance matrix of ALL random intercepts, which IS the
#          between-subjects network (a zero SD makes it non-invertible, and
#          mlVAR then returns NA / a zero matrix).
#   A node with no between-person variance breaks both at once. That is a
#   property of the data, not of the code: no optimiser setting, no centring
#   choice and no rescaling can create between-person variance that is not
#   there. In this sample the node is covid1 -- after the 2 -> 0 recoding it
#   is 0 for nearly every person at nearly every wave, so its random
#   intercept SD is estimated as exactly 0 and every equation with covid1 as
#   the OUTCOME sits on the boundary. The between-subjects network therefore
#   cannot be estimated for the ten-node set, and the warnings are the model
#   saying so rather than a bug.
#   The gate screens the node set BEFORE anything is fitted, writes the
#   decision to TableS12, and lets the remaining analyses run on whatever
#   survives. If every node passes, nothing about the model changes.

node_estimability <- function(dat, vars, id = "user_id",
                              min_sd_between = 1e-3,
                              min_positive_persons = 10) {
  do.call(rbind, lapply(vars, function(v) {
    y   <- dat[[v]]; ok <- !is.na(y); idv <- dat[[id]][ok]
    pm  <- tapply(y[ok], idv, mean)            # person means
    wv  <- tapply(y[ok], idv, stats::var)      # within-person variance
    is01 <- all(y[ok] %in% c(0, 1))
    n_pos <- if (is01) sum(pm > 0) else NA_integer_
    sd_b  <- stats::sd(pm)
    data.frame(
      node_code = v,
      n_persons = length(pm),
      sd_between = round(sd_b, 5),
      n_within_varying = sum(wv > 0, na.rm = TRUE),
      binary = is01,
      n_persons_positive = n_pos,
      between_network_zero = sd_b < min_sd_between,
      estimable = sd_b >= min_sd_between &&
        (is.na(n_pos) || n_pos >= min_positive_persons) &&
        sum(wv > 0, na.rm = TRUE) >= 2,
      stringsAsFactors = FALSE)
  }))
}

ALL_NODES  <- NODES
ALL_LABELS <- LABELS

est_tab <- node_estimability(dat_main, ALL_NODES,
                             min_sd_between = CFG$min_sd_between,
                             min_positive_persons = CFG$min_pos_persons)
est_tab$forced <- est_tab$node_code %in% CFG$force_drop
est_tab$estimable <- est_tab$estimable & !est_tab$forced
est_tab$node <- ALL_LABELS[match(est_tab$node_code, ALL_NODES)]
est_tab$role <- ifelse(
  est_tab$estimable, "VAR node",
  ifelse(est_tab$between_network_zero,
         "zero between-person variance -> lagged covariate",
         "too few positive persons -> lagged covariate"))
write.csv(est_tab, file.path(CFG$out_dir, "TableS12_node_estimability.csv"),
          row.names = FALSE)

NODES  <- est_tab$node_code[est_tab$estimable]
LABELS <- ALL_LABELS[match(NODES, ALL_NODES)]
dropped_nodes <- setdiff(ALL_NODES, NODES)

if (!length(NODES))
  stop("The estimability screen removed every node. Read TableS12, then either ",
       "relax CFG$min_sd_between / CFG$min_pos_persons or fix the data ",
       "coding; a network cannot be fitted on zero varying nodes.")

cat("\n--- node estimability (pre-fit gate) ---\n")
print(est_tab, row.names = FALSE)
cat("VAR node set:", length(NODES), "of", length(ALL_NODES),
    "|", paste(NODES, collapse = ", "), "\n")
if (length(dropped_nodes)) {
  cat("Removed from the node set:", paste(dropped_nodes, collapse = ", "), "\n")
  cat("  Their equations cannot carry a random intercept, so they are analysed ",
      "as LAGGED COVARIATES instead (section 7c). The between-subjects ",
      "network is reported for the remaining nodes only.\n", sep = "")
} else {
  cat("All nodes pass the screen; the model is the published ten-node VAR.\n")
}

## ============================ 4. LAG SPACING ================================
# The manuscript reads lag-1 weights as "approximately one week". This section
# shows what the lag actually is.

lag_days_v <- dat_main$lag_days[!is.na(dat_main$lag_days)]

spacing_bins <- cut(lag_days_v,
                    breaks = c(-Inf, 0, 7, 9, 13, 21, 42, Inf),
                    labels = c("<=0", "(0,7]", "(7,9]", "(9,13]", "(13,21]",
                               "(21,42]", ">42"))
spacing <- as.data.frame(table(bin = spacing_bins))
names(spacing) <- c("lag_window_days", "n_occasions")
spacing$pct <- round(100 * spacing$n_occasions / sum(spacing$n_occasions), 2)

spacing_summary <- data.frame(
  statistic = c("n lagged occasions", "median lag (days)", "IQR low", "IQR high",
                "pct lag <= 7 days", "pct lag <= 13 days", "pct lag > 13 days",
                "pct lag > 21 days", "pct of pairs with gap_blocks > 1"),
  value = c(length(lag_days_v),
            round(stats::median(lag_days_v), 2),
            round(stats::quantile(lag_days_v, .25), 2),
            round(stats::quantile(lag_days_v, .75), 2),
            round(100 * mean(lag_days_v <= 7), 2),
            round(100 * mean(lag_days_v <= 13), 2),
            round(100 * mean(lag_days_v > 13), 2),
            round(100 * mean(lag_days_v > 21), 2),
            round(100 * mean(dat_main$gap_blocks > 1, na.rm = TRUE), 2)),
  stringsAsFactors = FALSE
)

write.csv(spacing, file.path(CFG$out_dir, "TableS1_lag_spacing_bins.csv"), row.names = FALSE)
write.csv(spacing_summary, file.path(CFG$out_dir, "TableS1_lag_spacing_summary.csv"),
          row.names = FALSE)
cat("\n--- realised lag spacing ---\n"); print(spacing_summary)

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

## ============================ 7. ML-VAR =====================================
# Centering is done EXPLICITLY rather than left to the estimator, so the
# within-person reading does not depend on package defaults. If fit_mlvar()
# centres internally as well, the slopes are unchanged; only intercepts move.

# v4: the random intercept is the within-person decomposition, so the series
# enter the model uncentred by default (CFG$within_center = FALSE).
# v6: two DIFFERENT causes produce "boundary (singular) fit", and only the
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

## --- v4 FIX: where the singular fits came from, and what is reported --------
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

## ============================ 9. TEMPORAL EDGES ============================

temporal_all <- get_edges(fit, "temporal", include_self = TRUE)
report_edge_sanity(temporal_all)
has_self <- any(temporal_all$from == temporal_all$to)
if (!has_self)
  message("  note: this idiographic version returns no self-loops; ",
          "Table S6 will contain cross-node edges only.")

## --- v4: one explicit check that pre-centering does not move the slopes -----
if (CFG$run_center_check) {
  cat("\n--- centering check: raw (random intercept) vs person-mean centred ---\n")
  dat_c <- center_within(dat_main, NODES)
  fit_c <- tryCatch(
    suppressWarnings(call_supported(idiographic::fit_mlvar,
                                    list(data = dat_c, vars = NODES, id = "user_id",
                                         beep = "beep_index", estimator = "lmer"))),
    error = function(e) { message("  centred refit failed: ",
                                  conditionMessage(e)); NULL })
  if (!is.null(fit_c)) {
    e_c <- tryCatch(get_edges(fit_c, "temporal", include_self = TRUE),
                    error = function(e) NULL)
    if (!is.null(e_c)) {
      a <- temporal_all[, c("from", "to", "weight")]
      b <- e_c[, c("from", "to", "weight")]
      names(b)[3] <- "weight_centred"
      cmp <- merge(a, b, by = c("from", "to"), all = TRUE)
      cmp$delta <- round(cmp$weight_centred - cmp$weight, 4)
      cmp <- cmp[cmp$from != cmp$to, ]
      cmp <- cmp[order(-abs(cmp$delta)), ]
      write.csv(cmp, file.path(CFG$out_dir, "TableS11b_centering_check.csv"),
                row.names = FALSE)
      cat("  max |delta b| across cross-node edges : ",
          max(abs(cmp$delta), na.rm = TRUE), "\n", sep = "")
      cat("  edges with |delta b| > 0.01           : ",
          sum(abs(cmp$delta) > 0.01, na.rm = TRUE), " of ", nrow(cmp), "\n",
          sep = "")
      cat("  small delta = the centring choice is cosmetic; a large one means ",
          "the published tables came from a different specification.\n", sep = "")
    }
  }
}

temporal_annot <- temporal_all
temporal_annot$q05 <- NA_real_
temporal_annot$q95 <- NA_real_

st_temporal <- NULL
if (!is.null(STAB) && nrow(STAB)) {
  d <- STAB
  st_temporal <- if ("network" %in% names(d)) d[d$network == "temporal", , drop = FALSE] else d
  if (!nrow(st_temporal)) st_temporal <- NULL
}

if (!is.null(st_temporal) && nrow(st_temporal)) {
  idx <- match(paste(temporal_annot$from, temporal_annot$to),
               paste(st_temporal$from, st_temporal$to))
  temporal_annot$q05 <- st_temporal$q05[idx]
  temporal_annot$q95 <- st_temporal$q95[idx]
}

st_available <- !is.null(st_temporal) && nrow(st_temporal) > 0
if (!st_available)
  cat("\nNOTE: no percentile bands available; edges are retained on |b| only ",
      "(Table 3/S6 are then NOT comparable to the published screening).\n")

temporal_annot <- temporal_annot %>%
  mutate(
    is_self   = from == to,
    ci_excl0  = !is.na(q05) & !is.na(q95) &
      ((q05 > 0 & q95 > 0) | (q05 < 0 & q95 < 0)),
    # AUDIT: a point estimate must lie inside its own percentile band.
    inside_pi = !is.na(q05) & !is.na(q95) & weight >= q05 & weight <= q95,
    keep = if (st_available) {
      is_self | (ci_excl0 & abs(weight) >= CFG$min_abs_b)
    } else {
      is_self | (abs(weight) >= CFG$min_abs_b)   # documented fallback
    }
  ) %>%
  arrange(desc(abs(weight)))

audit <- temporal_annot %>%
  transmute(from, to,
            b = round(weight, 4), q05 = round(q05, 4), q95 = round(q95, 4),
            inside_pi, self_loop = is_self,
            flag = dplyr::case_when(
              is.na(q05) | is.na(q95) ~ "no percentile band returned",
              !inside_pi ~ "POINT ESTIMATE OUTSIDE ITS OWN 90% PI",
              TRUE ~ "ok"))
write.csv(audit, file.path(CFG$out_dir, "TableS5_stability_audit.csv"), row.names = FALSE)

cat("\n--- stability audit ---\n")
cat("edges with a percentile band        :", sum(!is.na(audit$q05)), "\n")
cat("self-loops with a percentile band   :", sum(audit$self_loop & !is.na(audit$q05)), "\n")
cat("point estimates outside their band  :",
    sum(audit$flag == "POINT ESTIMATE OUTSIDE ITS OWN 90% PI", na.rm = TRUE), "\n")

temporal_retained <- temporal_annot %>%
  filter(keep, !is_self) %>%
  transmute(from, to, from_label = LABELS[match(from, NODES)],
            to_label = LABELS[match(to, NODES)],
            b = round(weight, 3), q05 = round(q05, 3), q95 = round(q95, 3))
write.csv(temporal_retained, file.path(CFG$out_dir, "Table3_temporal_retained.csv"),
          row.names = FALSE)
cat("\nretained cross-node temporal edges:", nrow(temporal_retained),
    "of", sum(!temporal_annot$is_self), "\n")

temporal_S6 <- temporal_annot %>%
  filter(keep) %>%
  transmute(from, to, from_label = LABELS[match(from, NODES)],
            to_label = LABELS[match(to, NODES)],
            weight = round(weight, 4), q05 = round(q05, 4), q95 = round(q95, 4),
            self_loop = is_self)
write.csv(temporal_S6, file.path(CFG$out_dir, "TableS6_temporal_full.csv"),
          row.names = FALSE)

## ============================ 10. CONTEMPORANEOUS NETWORK ==================
## ---- P0: helpers for the contemporaneous network ---------------------------
CFG$sym_tol             <- CFG$sym_tol %||% 1e-6
CFG$n_contemp_resamples <- CFG$n_contemp_resamples %||% 200
CFG$run_contemp_boot    <- CFG$run_contemp_boot %||% TRUE

# long edge table -> K x K matrix (rows = from, cols = to)
edges_to_matrix <- function(ed, codes) {
  if (is.null(ed) || !nrow(ed)) return(NULL)
  nm <- tolower(names(ed))
  if (!all(c("from", "to") %in% nm)) return(NULL)
  names(ed)[match(c("from", "to"), nm)] <- c("from", "to")
  wc <- intersect(c("weight", "r", "estimate", "value", "strength"), nm)
  if (!length(wc)) return(NULL)
  names(ed)[match(wc[1], nm)] <- "weight"
  M <- matrix(0, length(codes), length(codes), dimnames = list(codes, codes))
  f <- as.character(ed$from); t <- as.character(ed$to)
  ok <- f %in% codes & t %in% codes
  if (!all(ok)) {
    message("  note: ", sum(!ok), " contemporaneous edge(s) reference codes ",
            "absent from NODES; dropped.")
    ed <- ed[ok, , drop = FALSE]; f <- f[ok]; t <- t[ok]
  }
  if (!nrow(ed)) return(NULL)
  M[cbind(f, t)] <- as.numeric(ed$weight)
  M
}

# matrix / data.frame / list slot -> symmetric K x K matrix of partial r
as_contemp_matrix <- function(x, codes) {
  if (is.data.frame(x)) return(edges_to_matrix(x, codes))
  if (is.list(x) && !is.data.frame(x)) {
    hit <- Filter(function(z) is.matrix(z) &&
                    nrow(z) == length(codes) && ncol(z) == length(codes), x)
    if (length(hit)) x <- hit[[1]] else return(NULL)
  }
  M <- tryCatch(as.matrix(x), error = function(e) NULL)
  if (is.null(M) || nrow(M) != length(codes) || ncol(M) != length(codes)) return(NULL)
  rn <- rownames(M); cn <- colnames(M)
  if (is.null(rn) || is.null(cn)) {
    message("  note: contemporaneous matrix had no dimnames; assuming order = NODES.")
    dimnames(M) <- list(codes, codes)
  } else if (all(rn %in% codes) && all(cn %in% codes)) {
    M <- M[codes, codes, drop = FALSE]
  } else if (all(rn %in% LABELS) && all(cn %in% LABELS)) {
    message("  note: contemporaneous matrix labelled with node labels; mapped to codes.")
    dimnames(M) <- list(codes[match(rn, LABELS)], codes[match(cn, LABELS)])
    M <- M[codes, codes, drop = FALSE]
  } else {
    stop("Contemporaneous matrix dimnames are neither codes nor labels: ",
         paste(rn, collapse = ", "))
  }
  storage.mode(M) <- "double"
  if (anyNA(M)) stop("Contemporaneous matrix contains NA; refusing to guess.")
  diag(M) <- 0
  M
}

# read the contemporaneous network from the fitted object, with hard checks
contemp_from_fit <- function(fit, codes, strict = TRUE, tol = CFG$sym_tol) {
  cand <- c("contemporaneous", "contemp", "contemporaneous_network", "contemp_network")
  M <- NULL; src <- NA_character_
  for (nm in cand) {
    x <- fit[[nm]]
    if (is.null(x)) next
    if (is.matrix(x) || is.data.frame(x) || is.list(x)) {
      M <- as_contemp_matrix(x, codes)
      if (!is.null(M)) { src <- paste0("fit$", nm); break }
    }
  }
  if (is.null(M)) {
    e <- tryCatch(get_edges(fit, "contemporaneous"), error = function(e) NULL)
    if (!is.null(e) && nrow(e)) {
      M <- edges_to_matrix(e, codes); src <- "get_edges(fit, 'contemporaneous')"
      message("  note: no contemporaneous slot found; used the extractor, which ",
              "is verified below like every other source.")
    }
  }
  if (is.null(M))
    stop("Cannot find a contemporaneous network on the fitted object. Slots: ",
         paste(names(fit), collapse = ", "),
         ". Do NOT fall back to the temporal matrix; fix the extraction instead.")
  
  asym <- max(abs(M - t(M)))
  if (asym > tol) {
    low0 <- all(abs(M[lower.tri(M)]) < tol)
    up0  <- all(abs(M[upper.tri(M)]) < tol)
    if (xor(low0, up0)) {
      M <- M + t(M)
      message("  note: one triangular half only; mirrored (max|asym| = ",
              signif(asym, 3), ").")
    } else if (strict) {
      stop("Contemporaneous matrix is NOT symmetric (max|r - t(r)| = ",
           signif(asym, 3), "). An asymmetric K x K slot is almost always the ",
           "TEMPORAL network. Refusing to write Table 4.")
    } else {
      M <- (M + t(M)) / 2
      message("  note: non-symmetric contemporaneous matrix averaged.")
    }
  }
  diag(M) <- 0
  attr(M, "source") <- src
  M
}

# decisive guard: the contemporaneous matrix must not reproduce temporal b
guard_not_temporal <- function(M, temporal_annot, codes,
                               frac_exact = 0.50, r_cut = 0.90) {
  Tm <- matrix(0, length(codes), length(codes), dimnames = list(codes, codes))
  idx <- temporal_annot$from != temporal_annot$to
  Tm[cbind(temporal_annot$from[idx], temporal_annot$to[idx])] <-
    temporal_annot$weight[idx]
  off <- row(M) != col(M)
  cv <- M[off]; tv <- Tm[off]
  ok <- is.finite(cv) & is.finite(tv)
  fe <- mean(abs(cv[ok] - tv[ok]) < 5e-3)
  cr <- suppressWarnings(stats::cor(cv[ok], tv[ok]))
  cat("  contemporaneous vs temporal: identical at 3 dp =",
      sprintf("%.1f%%", 100 * fe), "| r =",
      ifelse(is.na(cr), "NA", sprintf("%.2f", cr)), "\n")
  if (fe > frac_exact || (!is.na(cr) && cr > r_cut))
    stop("The extracted 'contemporaneous' matrix reproduces the temporal network (",
         sprintf("%.0f%% of cells equal b at 3 dp; r = %.2f", 100 * fe, cr),
         "). This is the v6 failure. Table 4 NOT written.")
  invisible(list(frac_exact = fe, cor = cr))
}

# stability bands for one network only; unlabelled rows are NOT treated as temporal
stab_matrix <- function(STAB, network, codes) {
  if (is.null(STAB) || !nrow(STAB) || !"network" %in% names(STAB)) return(NULL)
  d <- STAB[STAB$network == network, , drop = FALSE]
  if (!nrow(d) || !all(c("from", "to", "q05", "q95") %in% names(d))) return(NULL)
  mk <- function(col) {
    A <- matrix(NA_real_, length(codes), length(codes), dimnames = list(codes, codes))
    A[cbind(as.character(d$from), as.character(d$to))] <- as.numeric(d[[col]])
    for (i in seq_along(codes)) for (j in seq_along(codes))
      if (is.na(A[i, j]) && !is.na(A[j, i])) A[i, j] <- A[j, i]
    A
  }
  list(q05 = mk("q05"), q95 = mk("q95"), n_rows = nrow(d))
}

# person-level bootstrap for the contemporaneous network (only if bands absent)
boot_contemp_bands <- function(dat, codes, R, seed,
                               id = "user_id", beep = "beep_index") {
  ids <- unique(dat[[id]])
  arr <- array(NA_real_, c(length(codes), length(codes), R),
               dimnames = list(codes, codes, NULL))
  n_ok <- 0L
  for (b in seq_len(R)) {
    set.seed(seed + b)
    pick <- sample(ids, length(ids), replace = TRUE)
    d <- do.call(rbind, lapply(seq_along(pick), function(k) {
      x <- dat[dat[[id]] == pick[k], , drop = FALSE]
      if (!nrow(x)) return(NULL)
      x[[id]] <- sprintf("boot%05d", k)
      x
    }))
    fb <- tryCatch(call_supported(idiographic::fit_mlvar,
                                  list(data = d, vars = codes, id = id,
                                       beep = beep, estimator = "lmer")),
                   error = function(e) NULL)
    if (is.null(fb)) next
    Mb <- tryCatch(suppressMessages(contemp_from_fit(fb, codes, strict = FALSE)),
                   error = function(e) NULL)
    if (is.null(Mb)) next
    arr[, , b] <- Mb
    n_ok <- n_ok + 1L
  }
  if (!n_ok) return(NULL)
  q <- function(p) apply(arr, c(1, 2), stats::quantile, probs = p, na.rm = TRUE)
  list(q05 = q(0.05), q95 = q(0.95), n_ok = n_ok)
}
## contermporaneous network
contemp_M <- contemp_from_fit(fit, NODES)
cat("\ncontemporaneous source:", attr(contemp_M, "source"), "\n")
cat("  max |r - t(r)| after extraction:",
    signif(max(abs(contemp_M - t(contemp_M))), 3), "\n")
guard_not_temporal(contemp_M, temporal_annot, NODES)

r <- contemp_M; diag(r) <- 0

## retention: contemporaneous bands only; bootstrap only if absent
bands <- stab_matrix(STAB, "contemporaneous", NODES)
bands_source <- "estimate_stability (network = contemporaneous)"
if (is.null(bands) && isTRUE(CFG$run_contemp_boot)) {
  message("  note: no contemporaneous bands; running person bootstrap (R = ",
          CFG$n_contemp_resamples, ").")
  bb <- boot_contemp_bands(dat_mod, NODES, CFG$n_contemp_resamples, CFG$seed)
  if (!is.null(bb)) {
    bands <- list(q05 = bb$q05, q95 = bb$q95, n_rows = bb$n_ok)
    bands_source <- sprintf("person bootstrap (R = %d valid draws)", bb$n_ok)
  }
}
if (is.null(bands)) {
  warning("No contemporaneous stability bands and bootstrap failed; Table 4 is ",
          "screened on |r| >= ", CFG$min_abs_r, " ONLY.")
  bands_source <- "NONE (magnitude rule only)"
}

q05m <- if (is.null(bands)) NULL else bands$q05
q95m <- if (is.null(bands)) NULL else bands$q95

## a pair with no band cannot be judged on stability: keep on |r| and flag it
if (is.null(bands)) {
  has_band <- matrix(FALSE, length(NODES), length(NODES),
                     dimnames = list(NODES, NODES))
  stable   <- matrix(NA, length(NODES), length(NODES),
                     dimnames = list(NODES, NODES))
} else {
  has_band <- !is.na(q05m) & !is.na(q95m)
  stable   <- ((q05m > 0 & q95m > 0) | (q05m < 0 & q95m < 0))
  stable[!has_band] <- NA
}
keep <- (abs(r) >= CFG$min_abs_r) & (!has_band | (!is.na(stable) & stable))
diag(keep) <- FALSE

W_sym <- r * keep
diag(W_sym) <- 0
stopifnot(max(abs(W_sym - t(W_sym))) < 1e-9)

contemp_export <- as.data.frame(as.table(W_sym))
names(contemp_export) <- c("from", "to", "r")
contemp_export <- contemp_export[contemp_export$from != contemp_export$to &
                                   contemp_export$r != 0, , drop = FALSE]
contemp_export$from <- as.character(contemp_export$from)
contemp_export$to   <- as.character(contemp_export$to)
contemp_export$from_label <- LABELS[match(contemp_export$from, NODES)]
contemp_export$to_label   <- LABELS[match(contemp_export$to, NODES)]
contemp_export$q05 <- if (is.null(q05m)) NA_real_ else
  q05m[cbind(contemp_export$from, contemp_export$to)]
contemp_export$q95 <- if (is.null(q95m)) NA_real_ else
  q95m[cbind(contemp_export$from, contemp_export$to)]
contemp_export$band_available <- !is.na(contemp_export$q05) &
  !is.na(contemp_export$q95)
contemp_export$stable <- ifelse(
  contemp_export$band_available,
  (contemp_export$q05 > 0 & contemp_export$q95 > 0) |
    (contemp_export$q05 < 0 & contemp_export$q95 < 0),
  NA)
contemp_export <- contemp_export[order(-abs(contemp_export$r)), ]

write.csv(contemp_export, file.path(CFG$out_dir, "Table4_contemporaneous.csv"),
          row.names = FALSE)
saveRDS(W_sym, file.path(CFG$out_dir, "Table4_W_sym.rds"))

cat("\nretained contemporaneous edges:", nrow(contemp_export),
    "of", sum(row(r) != col(r)), "possible directed rows\n")
cat("stability source:", bands_source, "\n")
cat("kept on magnitude only (no band):", sum(keep & !has_band), "\n")
cat("excluded by |r| <", CFG$min_abs_r, ":", sum(abs(r) >= CFG$min_abs_r & !keep), "\n")

## ============================ 11. BRIDGE CENTRALITY ========================
# The "bridging hub" claim is the paper's main contribution, yet no bridge
# statistic was computed. networktools::bridge() returns bridge strength per
# node relative to the remaining nodes.
#
# v6 -- WHY THIS BLOCK USED TO FAIL, AND WHAT REPLACES IT
#  (1) bridge() locates communities with igraph::cluster_spinglass(), and the
#      original spinglass implementation REFUSES NEGATIVE WEIGHTS:
#        "Weights must not be negative when using the original implementation
#         of spinglass communities ... community/spinglass/clustertool.cpp:244"
#      The contemporaneous network is SIGNED (posCol/negCol), so the internal
#      call aborts before any strength value is returned, and the old code then
#      reported "no strength values this version". The network is the object
#      being described, so it must not be edited (centring it, dropping the
#      negative edges or taking |W| everywhere would all answer a different
#      question). Instead the PARTITION is estimated on the absolute-value
#      graph, which spinglass accepts, and that partition is handed to
#      bridge(), so bridge() never runs spinglass itself.
#  (2) The returned object has changed shape across versions (bridgeStrength /
#      BridgeStrength / a list keyed by community), which is why the old
#      `br$bridgeStrength` test fell through even when bridge() succeeded.
#      Values are now pulled by name from several slots and unlisted.
#  (3) A guaranteed fallback computes bridge strength directly from W_sym and
#      the partition: by definition it is the sum of ABSOLUTE weights from a
#      node to nodes OUTSIDE its own community (networktools normalises only
#      on request, and this script does not). That needs no igraph call, so
#      TableS7 is always produced, and both columns are reported side by side.
#  (4) A signed, sparse network can also yield a single spinglass community,
#      in which case bridge strength is undefined for every node; an a priori
#      four-domain partition is then used instead, and it is labelled as such.

bridge_strength_manual <- function(W, comm) {
  nodes <- rownames(W)
  stopifnot(!is.null(nodes), all(nodes %in% names(comm)))
  bs <- vapply(nodes, function(i) {
    o <- setdiff(nodes, i); o <- o[comm[o] != comm[i]]
    if (!length(o)) 0 else sum(abs(W[i, o]))
  }, numeric(1))
  nb <- vapply(nodes, function(i) {
    o <- setdiff(nodes, i); o <- o[comm[o] != comm[i]]
    length(unique(comm[o]))
  }, integer(1))
  data.frame(node_code = nodes, bridge_strength = round(bs, 3),
             n_other_communities = nb, row.names = NULL,
             stringsAsFactors = FALSE)
}

# A priori partition: four content domains, fixed before seeing any bridge
# value, so a degenerate spinglass solution cannot quietly reshuffle it.
prior_communities <- function(codes) {
  map <- list(
    "infection & appraisal" = c("covid1", "mhem1", "phqd_a"),
    "internalising"         = c("phq9_d", "phq9_i", "gad7_c"),
    "functioning"           = c("qol17", "schlaf_5"),
    "behaviour"             = c("sport2", "alk_1"))
  comm <- stats::setNames(rep("other", length(codes)), codes)
  for (k in names(map)) comm[codes %in% map[[k]]] <- k
  comm
}

stopifnot(is.matrix(W_sym), identical(rownames(W_sym), NODES),
          max(abs(W_sym - t(W_sym))) < 1e-9)
cat("\nbridge input = contemporaneous W_sym (", nrow(contemp_export),
    " edges; max|W - t(W)| =", signif(max(abs(W_sym - t(W_sym))), 3), ")\n")

if (CFG$run_bridge && nrow(contemp_export)) {
  labs <- rownames(W_sym)
  if (!HAS_NETWORKTOOLS)
    message("  note: networktools is not installed; bridge strength is ",
            "computed directly from W_sym and the partition (same definition).")
  
  ## --- (1) partition on the ABSOLUTE-VALUE graph ----------------------------
  comm <- NULL
  comm_source <- "a priori four-domain partition"
  if (requireNamespace("igraph", quietly = TRUE)) {
    A <- abs(W_sym); diag(A) <- 0
    part <- tryCatch({
      ig <- igraph::graph_from_adjacency_matrix(A, mode = "undirected",
                                                weighted = TRUE, diag = FALSE)
      igraph::cluster_spinglass(ig)
    }, error = function(e) {
      message("  note: spinglass on |W| failed (", conditionMessage(e),
              "); using the a priori partition.")
      NULL
    })
    if (!is.null(part)) {
      m <- igraph::membership(part)
      if (length(unique(m)) >= 2) {
        comm <- stats::setNames(as.character(m), names(m))
        comm_source <- "spinglass on |W|"
      } else {
        message("  note: spinglass returned a single community; ",
                "using the a priori partition (bridge strength is undefined ",
                "for a one-community partition).")
      }
    }
  }
  if (is.null(comm)) comm <- prior_communities(labs)
  comm <- comm[labs]                       # align to the matrix, names = codes
  names(comm) <- labs
  write.csv(data.frame(node_code = labs,
                       node = LABELS[match(labs, NODES)],
                       community = unname(comm),
                       row.names = NULL),
            file.path(CFG$out_dir, "TableS7a_bridge_communities.csv"),
            row.names = FALSE)
  cat("\nbridge partition (", comm_source, "): ",
      paste(sprintf("%s=%s", labs, comm), collapse = " | "), "\n", sep = "")
  
  ## --- (2) networktools::bridge() on the SIGNED graph -----------------------
  g_b <- tryCatch(qgraph::qgraph(W_sym, layout = "circle", DoNotPlot = TRUE,
                                 labels = LABELS,
                                 posCol = "#2166ac", negCol = "#b2182b"),
                  error = function(e) {
                    message("  note: qgraph object for bridge() failed: ",
                            conditionMessage(e)); NULL })
  
  nt_tab <- NULL
  if (HAS_NETWORKTOOLS && !is.null(g_b)) {
    # communities must be supplied, or bridge() calls spinglass itself and
    # hits the negative-weight error again. A list of node-name vectors is the
    # documented shape; an igraph communities object is tried second.
    comm_objs <- list(split(labs, comm),
                      lapply(split(labs, comm), function(x) which(labs %in% x)))
    if (requireNamespace("igraph", quietly = TRUE)) {
      ig <- tryCatch(igraph::graph_from_adjacency_matrix(
        abs(W_sym), mode = "undirected", weighted = TRUE, diag = FALSE),
        error = function(e) NULL)
      if (!is.null(ig))
        comm_objs <- c(comm_objs,
                       list(tryCatch(igraph::cluster_spinglass(ig),
                                     error = function(e) NULL)))
    }
    br <- NULL
    for (co in comm_objs) {
      if (is.null(co)) next
      br <- tryCatch(networktools::bridge(g_b, communities = co),
                     error = function(e) { message("  note: bridge() rejected ",
                                                   "the supplied partition (",
                                                   conditionMessage(e), ")"); NULL })
      if (!is.null(br)) break
    }
    
    if (!is.null(br)) {
      val <- NULL
      for (nm in c("bridgeStrength", "BridgeStrength", "bridge_strength")) {
        if (!is.null(br[[nm]])) { val <- br[[nm]]; break }
      }
      if (is.null(val)) {
        hit <- grep("strength", names(br), ignore.case = TRUE)
        if (length(hit)) val <- br[[names(br)[hit[1]]]]
      }
      if (!is.null(val)) {
        if (is.list(val) && !is.numeric(val))
          val <- tryCatch(unlist(val, use.names = TRUE), error = function(e) NULL)
        if (!is.null(val)) {
          v  <- as.numeric(val); nmv <- names(val)
          if (is.null(nmv) || length(nmv) != length(v)) nmv <- LABELS[seq_along(v)]
          nt_tab <- data.frame(node_label = nmv,
                               bridge_strength_nt = round(v, 3),
                               stringsAsFactors = FALSE)
        }
      } else {
        message("  note: bridge() returned an object without a strength slot ",
                "(elements: ", paste(names(br), collapse = ", "), ")")
      }
    }
  }
  
  ## --- (3) direct computation, always available -----------------------------
  bs <- bridge_strength_manual(W_sym, comm)
  bs$node <- LABELS[match(bs$node_code, NODES)]
  bs$community <- unname(comm[bs$node_code])
  bs$source <- if (is.null(nt_tab)) "direct computation (bridge() unavailable)"
  else "direct computation; networktools values in next column"
  if (!is.null(nt_tab)) {
    nt_tab$node_code <- NODES[match(nt_tab$node_label, LABELS)]
    bs <- merge(bs, nt_tab[, c("node_code", "bridge_strength_nt")],
                by = "node_code", all.x = TRUE)
    bs$abs_diff <- round(abs(bs$bridge_strength - bs$bridge_strength_nt), 3)
  }
  bs <- bs[order(-bs$bridge_strength), ]
  write.csv(bs, file.path(CFG$out_dir, "TableS7_bridge_strength.csv"),
            row.names = FALSE)
  cat("\n--- bridge strength (", comm_source, ") ---\n", sep = "")
  print(bs, row.names = FALSE)
  if (!is.null(nt_tab) && "abs_diff" %in% names(bs) && any(bs$abs_diff > 0.05, na.rm = TRUE))
    message("  note: the two implementations disagree by up to ",
            max(bs$abs_diff, na.rm = TRUE),
            "; report the direct computation and say so, because bridge() ",
            "boundary/normalisation rules differ across versions.")
}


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
  
  # v6: the weight is stored under a DIFFERENT column name depending on which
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
  
  # v6: qgraph's return value is NOT stable across versions. Depending on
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
  # v6: the matrix is passed POSITIONALLY. qgraph renamed its first formal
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
  # v6: every plotting call is guarded. The orientation check used to raise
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
  
  set.seed(CFG$seed)                     # 固定布局，保证可复现
  lay <- tryCatch({
    tmp <- qgraph::qgraph(W_sym, layout = "spring", DoNotPlot = TRUE, labels = LABELS)
    tmp$layout
  }, error = function(e) { fig_note("spring layout unavailable; using circle."); NULL })
  
  ## 三张图共用这一套坐标（行名换成 label，便于按名字取子集）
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

## ============================ 13. DIRECTION DIFFERENCES ===================
# "Bidirectional" so far means "both directions cleared the threshold in two
# separately estimated equations", which is not a test. This block bootstraps
# persons and returns the sampling interval for b(A->B) - b(B->A).
#
# v6: the pair table is built by KEY LOOKUP, not by a self-join.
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

## ============================ 15. PROVENANCE ==============================

writeLines(c(
  paste("run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("seed:", CFG$seed),
  paste("n_resamples:", CFG$n_resamples),
  paste("input file:", CFG$data_file),
  paste("input md5:", tools::md5sum(CFG$data_file)),
  paste("n persons (main):", dplyr::n_distinct(dat_main$user_id)),
  paste("n occasions (main):", nrow(dat_main)),
  "",
  "--- sessionInfo ---",
  capture.output(sessionInfo())
), file.path(CFG$out_dir, "sessionInfo.txt"))

pkgs <- c("lavaan", "idiographic", "lme4", "dplyr", "lubridate", "qgraph",
          "networktools", "tidyr")
ver <- vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)),
                                         error = function(e) "not installed"),
              character(1))
write.csv(data.frame(package = pkgs, version = unname(ver), row.names = NULL),
          file.path(CFG$out_dir, "package_versions.csv"), row.names = FALSE)

cat("\n=== done. outputs in", normalizePath(CFG$out_dir), "===\n")

## ============================ 15. AR + BETWEEN-PERSON ======================
pcor_robust <- function(C, eps = 1e-6) {
  R <- stats::cov2cor(C)
  ev <- eigen(R, symmetric = TRUE)
  if (any(!is.finite(ev$values))) return(NULL)
  clipped <- ev$values < eps
  if (any(clipped)) {
    ev$values[clipped] <- eps
    R <- ev$vectors %*% diag(ev$values, nrow = length(ev$values)) %*%
      t(ev$vectors)
    diag(R) <- 1
  }
  P <- tryCatch(solve(R), error = function(e) NULL)
  if (is.null(P)) return(NULL)
  pc <- -P / sqrt(outer(diag(P), diag(P)))
  diag(pc) <- 0
  list(R = R, pcor = pc, n_clipped = sum(clipped),
       min_eig_raw = min(ev$values))
}

## (a) AR coefficients: identical specification, refitted with lme4 -----------
fit_ar <- function(dat, codes, id = "user_id", beep = "beep_index") {
  d <- dat[order(dat[[id]], dat[[beep]]), , drop = FALSE]
  L <- matrix(NA_real_, nrow(d), length(codes),
              dimnames = list(NULL, paste0("L_", codes)))
  for (v in codes)
    L[, paste0("L_", v)] <- stats::ave(d[[v]], d[[id]],
                                       FUN = function(z) c(NA, utils::head(z, -1)))
  dd <- cbind(d[, c(id, beep, codes), drop = FALSE], as.data.frame(L))
  out <- vector("list", length(codes))
  for (k in seq_along(codes)) {
    f <- stats::as.formula(paste(codes[k], "~ 1 +",
                                 paste(colnames(L), collapse = " + "),
                                 "+ (1 |", id, ")"))
    m <- tryCatch(lme4::lmer(f, data = dd, REML = TRUE),
                  error = function(e) NULL)
    if (is.null(m)) next
    cf <- summary(m)$coefficients
    rn <- paste0("L_", codes[k])
    out[[k]] <- data.frame(node_code = codes[k],
                           b_ar = cf[rn, "Estimate"],
                           se   = cf[rn, "Std. Error"],
                           t    = cf[rn, "t value"], stringsAsFactors = FALSE)
  }
  ar <- do.call(rbind, out)
  ar$node <- LABELS[match(ar$node_code, codes)]
  ar$p    <- 2 * stats::pnorm(-abs(ar$t))
  ar$lo90 <- ar$b_ar - 1.645 * ar$se
  ar$hi90 <- ar$b_ar + 1.645 * ar$se
  ar[, c("node_code", "node", "b_ar", "se", "lo90", "hi90", "t", "p")]
}

## (b) between-person network: person means, i.e. the stable level the
##     manuscript actually describes. The random intercepts of the lagged
##     model are CONDITIONAL on ten predictors and, with uncentred series,
##     do not equal a person's mean; using them gives a singular matrix.
person_mean_network <- function(dat, codes, id = "user_id", min_sd = 0.05) {
  agg <- stats::aggregate(dat[, codes, drop = FALSE],
                          by = list(.id = dat[[id]]),
                          FUN = function(z) mean(z, na.rm = TRUE))
  M <- as.matrix(agg[, codes, drop = FALSE])
  rownames(M) <- as.character(agg$.id)
  C  <- stats::cov(M)
  sd <- sqrt(diag(C))
  keep <- sd >= min_sd
  list(C = C, sd = sd, keep = keep, dropped = codes[!keep],
       pcor_fit = pcor_robust(C[keep, keep, drop = FALSE]))
}

## (c) conditional intercepts from the VAR, kept only as a sensitivity --------
conditional_intercepts <- function(dat, codes, id = "user_id", beep = "beep_index") {
  d <- dat[order(dat[[id]], dat[[beep]]), , drop = FALSE]
  L <- matrix(NA_real_, nrow(d), length(codes),
              dimnames = list(NULL, paste0("L_", codes)))
  for (v in codes)
    L[, paste0("L_", v)] <- stats::ave(d[[v]], d[[id]],
                                       FUN = function(z) c(NA, utils::head(z, -1)))
  dd <- cbind(d[, c(id, beep, codes), drop = FALSE], as.data.frame(L))
  ids <- sort(unique(as.character(d[[id]])))
  U <- matrix(NA_real_, length(ids), length(codes),
              dimnames = list(ids, codes))
  for (k in seq_along(codes)) {
    f <- stats::as.formula(paste(codes[k], "~ 1 +",
                                 paste(colnames(L), collapse = " + "),
                                 "+ (1 |", id, ")"))
    m <- tryCatch(lme4::lmer(f, data = dd, REML = TRUE), error = function(e) NULL)
    if (is.null(m)) next
    re <- lme4::ranef(m)[[id]]
    U[as.character(rownames(re)), codes[k]] <- re[[1]]
  }
  C <- stats::cov(U, use = "pairwise.complete.obs")
  dimnames(C) <- list(codes, codes)
  list(C = C, U = U)
}

ab_ar <- fit_ar(dat_mod, NODES)
write.csv(ab_ar, file.path(CFG$out_dir, "Table6_AR.csv"), row.names = FALSE)

bp <- person_mean_network(dat_mod, NODES, min_sd = 0.05)
cat("\nbetween-person (person means): dropped for SD < 0.05:",
    if (length(bp$dropped)) paste(bp$dropped, collapse = ", ") else "none", "\n")
cat("  SD range:", signif(min(bp$sd), 3), "-", signif(max(bp$sd), 3),
    "| min eigenvalue after exclusion:",
    signif(bp$pcor_fit$min_eig_raw, 4),
    "| eigen-clipped:", bp$pcor_fit$n_clipped, "\n")

codes_k <- NODES[bp$keep]
C_k <- bp$C[codes_k, codes_k, drop = FALSE]
pc  <- bp$pcor_fit$pcor
dimnames(pc) <- list(codes_k, codes_k)

long <- as.data.frame(as.table(C_k), stringsAsFactors = FALSE)
names(long) <- c("from", "to", "cov")
long$from <- as.character(long$from); long$to <- as.character(long$to)
long$from_label <- LABELS[match(long$from, NODES)]
long$to_label   <- LABELS[match(long$to, NODES)]
long$r <- pc[cbind(long$from, long$to)]
long$r[long$from == long$to] <- NA_real_
write.csv(long, file.path(CFG$out_dir, "Table7_between_person.csv"),
          row.names = FALSE)

wide <- data.frame(node_code = codes_k, pc, check.names = FALSE)
write.csv(wide, file.path(CFG$out_dir, "Table7_between_person_pcor.csv"),
          row.names = FALSE)

## sensitivity: conditional random intercepts (what mlVAR reports as "between")
cond <- conditional_intercepts(dat_mod, NODES)
Cc <- cond$C
sdc <- sqrt(diag(Cc))
keepc <- sdc >= 0.05
pc_fit_c <- if (sum(keepc) >= 2) pcor_robust(Cc[keepc, keepc, drop = FALSE]) else NULL
S <- as.data.frame(as.table(Cc[NODES[keepc], NODES[keepc], drop = FALSE]),
                   stringsAsFactors = FALSE)
names(S) <- c("from", "to", "cov")
S$from <- as.character(S$from); S$to <- as.character(S$to)
S$r <- if (is.null(pc_fit_c)) NA_real_ else
  pc_fit_c$pcor[cbind(S$from, S$to)]
S$r[S$from == S$to] <- NA_real_
write.csv(S, file.path(CFG$out_dir, "TableS15_between_conditional.csv"),
          row.names = FALSE)
cat("  conditional-intercepts sensitivity: SD range",
    signif(min(sdc), 3), "-", signif(max(sdc), 3),
    "| dropped:", paste(NODES[!keepc], collapse = ", "), "\n")

## figure: same partial-correlation matrix as Table 7 -------------------------
lab_k <- LABELS[match(codes_k, NODES)]

## 与 Figure 1/2 共用坐标；9 个节点取 10 节点布局的子集
lay_k <- NULL
if (exists("SHARED_LAYOUT") && !is.null(SHARED_LAYOUT) &&
    all(lab_k %in% rownames(SHARED_LAYOUT))) {
  lay_k <- SHARED_LAYOUT[lab_k, , drop = FALSE]
} else {
  message("  note: SHARED_LAYOUT unavailable; Figure 3 falls back to its own ",
          "layout and will NOT align with Figures 1-2.")
}

if (requireNamespace("qgraph", quietly = TRUE) && all(is.finite(pc))) {
  grDevices::pdf(file.path(CFG$out_dir, "Figure3_between_person.pdf"),
                 width = 11, height = 9)
  tryCatch(qgraph::qgraph(pc,
                          layout = if (is.null(lay_k)) "spring" else lay_k,
                          labels = lab_k,
                          directed = FALSE,
                          posCol = "#2166ac", negCol = "#b2182b",
                          fade = FALSE, normalize = FALSE,   # 与 Fig 1/2 同口径
                          vsize = 11,
                          title = "Between-person network (person-level means)",
                          title.cex = 1.1, mar = c(5, 5, 5, 5)),
           error = function(e) message("  Figure 3 failed: ", conditionMessage(e)))
  while (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE)
}


## results text ---------------------------------------------------------------
ar_v <- ab_ar$b_ar
e <- as.data.frame(as.table(pc), stringsAsFactors = FALSE)
names(e) <- c("from", "to", "r")
e$from <- as.character(e$from); e$to <- as.character(e$to)
e <- e[e$from != e$to & is.finite(e$r), , drop = FALSE]
e <- e[order(-abs(e$r)), ]
top <- head(e, 3)
L <- function(x) LABELS[match(x, NODES)]

lines <- c(
  sprintf("Autoregressive carry-over was positive for all %d nodes (median b = %.3f, range %.3f to %.3f), strongest in %s (b = %.3f) and weakest in %s (b = %.3f; Table 6).",
          nrow(ab_ar), stats::median(ar_v), min(ar_v), max(ar_v),
          L(ab_ar$node_code[which.max(ar_v)]), max(ar_v),
          L(ab_ar$node_code[which.min(ar_v)]), min(ar_v)),
  sprintf("At the between-person level, person-mean standard deviations ranged from %.2f (%s) to %.2f (%s) across the %d analysable nodes; the correlation matrix was %s (minimum eigenvalue %.3f; Table 7, Figure 3).",
          min(bp$sd[bp$keep]), L(names(which.min(bp$sd[bp$keep]))),
          max(bp$sd[bp$keep]), L(names(which.max(bp$sd[bp$keep]))), sum(bp$keep),
          if (bp$pcor_fit$n_clipped > 0)
            sprintf("made positive definite by clipping %d eigenvalue(s)",
                    bp$pcor_fit$n_clipped) else "positive definite",
          bp$pcor_fit$min_eig_raw),
  sprintf("The largest between-person partial correlations were %s-%s (r = %.2f), %s-%s (r = %.2f) and %s-%s (r = %.2f); these describe stable co-occurrence across persons, not week-to-week coupling.",
          L(top$from[1]), L(top$to[1]), top$r[1],
          L(top$from[2]), L(top$to[2]), top$r[2],
          L(top$from[3]), L(top$to[3]), top$r[3]))
writeLines(lines, file.path(CFG$out_dir, "Results_AR_between.txt"))
cat("\n", paste(lines, collapse = "\n"), "\n", sep = "")

## 生成稿件 Table 7：对角 SD，下三角 cov，上三角 partial r
## Table 7 输出：一律 3 位有效数字 -----------------------------------------
sig3 <- function(x) if (is.numeric(x)) signif(x, 3) else x

Ck <- bp$C[codes_k, codes_k, drop = FALSE]
pc <- bp$pcor_fit$pcor
dimnames(pc) <- list(codes_k, codes_k)

## (1) 长表：协方差 + 偏相关
long <- as.data.frame(as.table(Ck), stringsAsFactors = FALSE)
names(long) <- c("from", "to", "cov")
long$from <- as.character(long$from)
long$to   <- as.character(long$to)
long$from_label <- LABELS[match(long$from, NODES)]
long$to_label   <- LABELS[match(long$to, NODES)]
long$r <- pc[cbind(long$from, long$to)]
long$r[long$from == long$to] <- NA_real_
long$cov <- sig3(long$cov)
long$r   <- sig3(long$r)
long <- long[, c("from", "to", "from_label", "to_label", "cov", "r")]
write.csv(long, file.path(CFG$out_dir, "Table7_between_person.csv"),
          row.names = FALSE, na = "")

## (2) 稿件矩阵：对角 SD，下三角 cov，上三角 partial r
K <- length(codes_k)
M <- matrix(NA_real_, K, K)
M[lower.tri(M)] <- Ck[lower.tri(Ck)]
M[upper.tri(M)] <- pc[upper.tri(pc)]
diag(M) <- bp$sd[codes_k]
dimnames(M) <- list(codes_k, codes_k)

M3 <- matrix(sig3(as.vector(M)), K, K, dimnames = dimnames(M))
out <- data.frame(node_code = codes_k,
                  node = LABELS[match(codes_k, NODES)],
                  M3, check.names = FALSE, stringsAsFactors = FALSE)
write.csv(out, file.path(CFG$out_dir, "Table7_manuscript_matrix.csv"),
          row.names = FALSE, na = "")

