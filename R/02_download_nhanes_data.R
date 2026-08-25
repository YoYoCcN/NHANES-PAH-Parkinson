# Copyright (c) 2026 Cao Zhuohua
# SPDX-License-Identifier: MIT

options(stringsAsFactors = FALSE)
options(timeout = max(600, getOption("timeout")))

.script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) "")
if (is.null(.script_file) || !nzchar(.script_file)) {
  .script_args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(.script_args)) .script_file <- sub("^--file=", "", .script_args[[1]])
}
if (is.null(.script_file) || !nzchar(.script_file)) .script_file <- file.path(getwd(), "R", "02_download_nhanes_data.R")
.script_dir <- dirname(normalizePath(.script_file, winslash = "/", mustWork = FALSE))
source(file.path(.script_dir, "00_config.R"))
source(file.path(R_DIR, "01_nhanes_acquisition_helpers.R"))

ensure_runtime_dirs()
manifest <- download_required_nhanes_files(force = FORCE_DOWNLOAD)
inventory <- prepare_pd_inventory(force = FORCE_DOWNLOAD)

cat("Downloaded and validated ", nrow(manifest), " NHANES XPT files.\n", sep = "")
cat("PD medication inventory rows: ", nrow(inventory), "\n", sep = "")
cat(analysis_root_message(), "\n")
