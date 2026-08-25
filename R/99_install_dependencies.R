# Copyright (c) 2026 Cao Zhuohua
# SPDX-License-Identifier: MIT

# Install runtime dependencies into a user-selected library. This script does
# not download NHANES data and does not create analysis results.

repo_root <- Sys.getenv("NHANES_PD_REPO_ROOT", unset = "")
if (!nzchar(repo_root)) {
  script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) "")
  if (!nzchar(script_file)) {
    script_args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(script_args)) script_file <- sub("^--file=", "", script_args[[1]])
  }
  if (!nzchar(script_file)) script_file <- file.path(getwd(), "R", "99_install_dependencies.R")
  repo_root <- dirname(dirname(normalizePath(script_file, winslash = "/", mustWork = FALSE)))
}
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = FALSE)

library_dir <- Sys.getenv("NHANES_PD_R_LIB", unset = file.path(repo_root, "R_library"))
dir.create(library_dir, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(library_dir, .libPaths()))

required <- c(
  "haven", "dplyr", "tidyr", "purrr", "readr", "stringr", "forcats", "tibble",
  "survey", "ggplot2", "patchwork", "scales", "ggrepel", "ragg", "jsonlite",
  "digest", "systemfonts"
)
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org", lib = library_dir)
}

remaining <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(remaining)) stop("Dependency installation incomplete: ", paste(remaining, collapse = ", "))
cat("All required R packages are available in:\n", library_dir, "\n", sep = "")
