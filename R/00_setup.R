## =============================================================================
## 00_setup.R -- Configuration, package loading and shared helper functions.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

## ============================ 0. CONFIG =====================================

CFG <- list(
  # Override without editing the file: EMA_DATA=/path/to/EMA1.csv Rscript run_all.R
  data_file     = Sys.getenv("EMA_DATA", unset = file.path("data", "EMA1.csv")),
  out_dir       = Sys.getenv("OUT_DIR", unset = "output"),
  min_waves     = 3,        # manuscript: "at least three waves"
  min_abs_b     = 0.02,     # |b| retention threshold, ORIGINAL metric
  min_abs_std   = 0.05,     # |b_std| threshold, scale-free sensitivity
  min_abs_r     = 0.05,     # |r| retention threshold, contemporaneous
  # Publication run uses 1000; set N_RESAMPLES=100 for a quick check.
  n_resamples   = as.integer(Sys.getenv("N_RESAMPLES", unset = "1000")),
  # estimability screen (section 3b). A node whose between-person SD falls
  # below min_sd_between, or a binary node with fewer than min_pos_persons
  # positive persons, cannot carry a random intercept and is handled as a
  # lagged covariate instead. force_drop removes nodes regardless of the
  # screen, for the case where lme4 still collapses their RI variance.
  min_sd_between  = 1e-3,
  min_pos_persons = 10,
  force_drop      = character(0),   # e.g. c("covid1")
  stability_estimator = "mlvar",  # network type for estimate_stability(), validated below
  seed          = 1,
  # FALSE. mlVAR already separates within- from between-person variance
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
  FAST          = identical(Sys.getenv("FAST"), "1")  # TRUE = quick smoke test
)

if (CFG$FAST) {
  CFG$run_sensitivity <- FALSE
  CFG$run_direction   <- FALSE
  CFG$run_center_check <- FALSE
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
