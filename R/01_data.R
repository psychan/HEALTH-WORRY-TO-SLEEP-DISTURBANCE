## =============================================================================
## 01_data.R -- Sample construction, estimability gate and realised lag spacing.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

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
