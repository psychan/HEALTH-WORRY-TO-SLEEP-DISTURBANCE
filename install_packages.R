# Install the packages required by the pipeline (CRAN).
pkgs <- c("dplyr", "tidyr", "lubridate", "lavaan", "lme4",
          "idiographic", "qgraph", "networktools")

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}

for (p in pkgs) {
  cat(sprintf("%-14s %s\n", p,
              tryCatch(as.character(packageVersion(p)), error = function(e) "NOT INSTALLED")))
}
