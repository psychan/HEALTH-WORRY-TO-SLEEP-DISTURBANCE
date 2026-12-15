## =============================================================================
## 99_provenance.R -- Run provenance: seed, input checksum, session info, package versions.
## Part of the reproducible pipeline; run via run_all.R (do not source alone).
## =============================================================================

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

cat("\n=== pipeline complete. outputs in",
    normalizePath(CFG$out_dir), "===\n")
