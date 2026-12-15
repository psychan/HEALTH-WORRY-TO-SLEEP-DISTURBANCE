#!/usr/bin/env Rscript
###############################################################################
#  run_all.R -- entry point for the full reproducible pipeline
#
#  Usage
#    Rscript run_all.R                 # full run (1000 bootstrap resamples)
#    Rscript run_all.R --fast          # smoke test, skips slow blocks
#    EMA_DATA=/path/EMA1.csv Rscript run_all.R
#    OUT_DIR=results Rscript run_all.R
#
#  All scripts share one global environment, in the order below. Do not source
#  an individual file on its own: later files depend on objects created earlier.
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
if ("--fast" %in% args) Sys.setenv(FAST = "1")

# Run from the repository root even if called from elsewhere.
this <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(this)) {
  setwd(dirname(normalizePath(sub("^--file=", "", this[1]))))
}

files <- list.files("R", pattern = "^[0-9]{2}_[0-9A-Za-z_]+\\.R$",
                    full.names = TRUE)
files <- files[order(basename(files))]
stopifnot(length(files) > 0)

for (f in files) {
  message("\n>>> ", basename(f))
  sys.source(f, envir = globalenv(), keep.source = FALSE)
}

message("\nAll steps finished. See output/ (or $OUT_DIR).")
