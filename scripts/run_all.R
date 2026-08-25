# Copyright (c) 2026 Cao Zhuohua
# SPDX-License-Identifier: MIT

# Reproducible end-to-end entry point. Runtime data and results are ignored by
# Git and remain on the local machine.

script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) "")
if (!nzchar(script_file)) {
  script_args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_args)) script_file <- sub("^--file=", "", script_args[[1]])
}
if (!nzchar(script_file)) script_file <- file.path(getwd(), "scripts", "run_all.R")
repo_root <- dirname(dirname(normalizePath(script_file, winslash = "/", mustWork = FALSE)))
Sys.setenv(NHANES_PD_REPO_ROOT = repo_root)

rscript <- Sys.which("Rscript")
if (!nzchar(rscript)) rscript <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows" && file.exists(paste0(rscript, ".exe"))) rscript <- paste0(rscript, ".exe")

stages <- c(
  file.path(repo_root, "R", "02_download_nhanes_data.R"),
  file.path(repo_root, "R", "03_run_primary_analysis.R"),
  file.path(repo_root, "R", "04_run_sparse_event_sensitivity.R"),
  file.path(repo_root, "R", "05_run_temporal_effect_modification.R")
)
for (stage in stages) {
  status <- system2(rscript, args = c("--vanilla", shQuote(stage)), stdout = "", stderr = "")
  if (!identical(as.integer(status), 0L)) stop("Workflow stage failed (status ", status, "): ", stage)
}

cat("Complete NHANES PAH-PD acquisition and analysis workflow finished.\n")
cat("Repository root: ", repo_root, "\n", sep = "")
