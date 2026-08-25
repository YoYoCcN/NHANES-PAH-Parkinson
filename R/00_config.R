# Copyright (c) 2026 Cao Zhuohua
# SPDX-License-Identifier: MIT

# Portable project configuration. Set NHANES_PD_REPO_ROOT when running from
# outside this repository; no machine-specific drive letter is required.

.script_arg_path <- function() {
  args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(args)) return("")
  sub("^--file=", "", args[[1]])
}

.config_source <- tryCatch(sys.frame(1)$ofile, error = function(e) "")
.config_source <- if (length(.config_source)) as.character(.config_source)[1] else ""
if (!nzchar(.config_source)) .config_source <- .script_arg_path()

repo_root_env <- Sys.getenv("NHANES_PD_REPO_ROOT", unset = "")
if (nzchar(repo_root_env)) {
  repo_root <- repo_root_env
} else if (nzchar(.config_source)) {
  repo_root <- dirname(dirname(normalizePath(.config_source, winslash = "/", mustWork = FALSE)))
} else {
  repo_root <- getwd()
  if (basename(normalizePath(repo_root, winslash = "/", mustWork = FALSE)) == "R") {
    repo_root <- dirname(repo_root)
  }
}

repo_root <- normalizePath(repo_root, winslash = "/", mustWork = FALSE)

raw_dir <- file.path(repo_root, "data", "raw")
supplement_dir <- file.path(repo_root, "data", "supplement")
lookup_dir <- file.path(repo_root, "data", "lookup")
derived_dir <- file.path(repo_root, "data", "derived")
table_dir <- file.path(repo_root, "results", "tables")
figure_dir <- file.path(repo_root, "results", "figures")
audit_dir <- file.path(repo_root, "results", "audit")
log_dir <- file.path(repo_root, "results", "logs")

# Backward-compatible aliases used by the migrated analysis scripts.
ROOT <- repo_root
RAW_DIR <- raw_dir
SUPP_DIR <- supplement_dir
DATA_DIR <- derived_dir
TABLE_DIR <- table_dir
FIGURE_DIR <- figure_dir
AUDIT_DIR <- audit_dir
LOG_DIR <- log_dir
R_DIR <- file.path(repo_root, "R")

local_lib <- Sys.getenv("NHANES_PD_R_LIB", unset = file.path(repo_root, "R_library"))
LOCAL_LIB <- local_lib
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

env_flag <- function(name, default = FALSE) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(default)
  tolower(value) %in% c("1", "true", "t", "yes", "y")
}

STRICT_VALIDATION <- env_flag("NHANES_PD_STRICT_VALIDATION", default = FALSE)
FORCE_DOWNLOAD <- env_flag("NHANES_PD_FORCE_DOWNLOAD", default = FALSE)
DOWNLOAD_TIMEOUT <- as.numeric(Sys.getenv("NHANES_PD_DOWNLOAD_TIMEOUT", unset = "600"))
if (!is.finite(DOWNLOAD_TIMEOUT) || DOWNLOAD_TIMEOUT <= 0) DOWNLOAD_TIMEOUT <- 600

CDC_XPT_BASE <- "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{file}.XPT"

cycles <- data.frame(
  suffix = c("D", "E", "F", "G", "H", "I", "J"),
  cycle = c("2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018"),
  cycle_year = c(2005L, 2007L, 2009L, 2011L, 2013L, 2015L, 2017L),
  weight_variable = c("WTSB2YR", "WTSB2YR", "WTSB2YR", "WTSA2YR", "WTSA2YR", "WTSA2YR", "WTSA2YR"),
  stringsAsFactors = FALSE
)

expected_reference <- list(
  source_demo_n = 70190L,
  adult_n = 39749L,
  adult_pah_design_n = 12513L,
  analytic_n = 11512L,
  primary_proxy_cases = 107L,
  design_df = 109L
)

ensure_runtime_dirs <- function() {
  dirs <- c(raw_dir, supplement_dir, lookup_dir, derived_dir,
            table_dir, figure_dir, audit_dir, log_dir)
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
}

analysis_root_message <- function() {
  paste0(
    "NHANES_PAH_REPO_ROOT=", repo_root,
    "; raw=", raw_dir,
    "; results=", file.path(repo_root, "results")
  )
}

if (!is.finite(DOWNLOAD_TIMEOUT)) DOWNLOAD_TIMEOUT <- 600
