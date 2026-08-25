# Copyright (c) 2026 Cao Zhuohua
# SPDX-License-Identifier: MIT


if (!exists("repo_root", inherits = TRUE)) {
  stop("Source R/00_config.R before sourcing acquisition helpers.")
}

cdc_xpt_url <- function(year, file_stem) {
  sub("\\{year\\}", as.character(year),
      sub("\\{file\\}", file_stem, CDC_XPT_BASE, fixed = FALSE), fixed = FALSE)
}

xpt_signature_ok <- function(path) {
  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size <= 0) {
    return(FALSE)
  }
  con <- file(path, open = "rb")
  on.exit(close(con), add = TRUE)
  raw <- readBin(con, what = "raw", n = 64L)
  header <- rawToChar(raw[seq_len(min(length(raw), 14L))])
  startsWith(header, "HEADER RECORD")
}

download_cdc_xpt <- function(year, file_stem, destination, force = FORCE_DOWNLOAD) {
  ensure_runtime_dirs()
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (!force && xpt_signature_ok(destination)) return(normalizePath(destination, winslash = "/"))

  url <- cdc_xpt_url(year, file_stem)
  old_timeout <- getOption("timeout")
  options(timeout = max(old_timeout, DOWNLOAD_TIMEOUT))
  on.exit(options(timeout = old_timeout), add = TRUE)

  temporary <- tempfile(pattern = paste0(file_stem, "_"), fileext = ".XPT")
  on.exit(unlink(temporary, force = TRUE), add = TRUE)
  status <- tryCatch(
    utils::download.file(url, temporary, mode = "wb", quiet = TRUE, method = "libcurl"),
    error = function(e) e
  )
  if (inherits(status, "error") || !identical(as.integer(status), 0L) || !xpt_signature_ok(temporary)) {
    detail <- if (inherits(status, "error")) conditionMessage(status) else paste0("status=", status)
    stop("CDC XPT download/validation failed for ", url, " (", detail, ")")
  }
  if (file.exists(destination)) unlink(destination, force = TRUE)
  if (!file.rename(temporary, destination)) {
    if (!file.copy(temporary, destination, overwrite = TRUE)) {
      stop("Could not move validated XPT to ", destination)
    }
  }
  normalizePath(destination, winslash = "/", mustWork = TRUE)
}

required_nhanes_files <- function() {
  modules <- c("DEMO", "PAH", "RXQ_RX", "SMQ", "ALQ", "BMX")
  cycle_rows <- do.call(rbind, lapply(seq_len(nrow(cycles)), function(i) {
    suffix <- cycles$suffix[i]
    data.frame(
      year = cycles$cycle_year[i],
      file_stem = paste0(modules, "_", suffix),
      destination = file.path(raw_dir, paste0(modules, "_", suffix, ".XPT")),
      role = "cycle_module",
      stringsAsFactors = FALSE
    )
  }))
  supplement_rows <- data.frame(
    year = c(2015L, 2017L, 1988L),
    file_stem = c("ALB_CR_I", "ALB_CR_J", "RXQ_DRUG"),
    destination = c(
      file.path(supplement_dir, "ALB_CR_I.XPT"),
      file.path(supplement_dir, "ALB_CR_J.XPT"),
      file.path(lookup_dir, "RXQ_DRUG.XPT")
    ),
    role = c("creatinine_supplement", "creatinine_supplement", "drug_lookup"),
    stringsAsFactors = FALSE
  )
  rbind(cycle_rows, supplement_rows)
}

download_required_nhanes_files <- function(force = FORCE_DOWNLOAD) {
  manifest <- required_nhanes_files()
  manifest$source_url <- mapply(cdc_xpt_url, manifest$year, manifest$file_stem)
  manifest$path <- mapply(
    function(year, stem, destination) download_cdc_xpt(year, stem, destination, force = force),
    manifest$year, manifest$file_stem, manifest$destination,
    USE.NAMES = FALSE
  )
  manifest$bytes <- vapply(manifest$path, function(x) as.numeric(file.info(x)$size), numeric(1))
  manifest$sha256 <- vapply(
    manifest$path,
    function(x) if (requireNamespace("digest", quietly = TRUE)) digest::digest(file = x, algo = "sha256") else NA_character_,
    character(1)
  )
  manifest_path <- file.path(audit_dir, "nhanes_download_manifest.csv")
  utils::write.csv(manifest, manifest_path, row.names = FALSE, na = "")
  invisible(manifest)
}

read_xpt_file <- function(path, keep = NULL) {
  if (!xpt_signature_ok(path)) stop("Missing or invalid XPT file: ", path)
  dat <- haven::read_xpt(path)
  if (!is.null(keep)) dat <- dplyr::select(dat, dplyr::any_of(keep))
  dat
}

assert_nhanes_data_ready <- function() {
  manifest <- required_nhanes_files()
  missing <- manifest$destination[!vapply(manifest$destination, xpt_signature_ok, logical(1))]
  if (length(missing)) {
    stop(
      "Required NHANES XPT files are missing or invalid. Run R/02_download_nhanes_data.R first.\n",
      paste(missing, collapse = "\n")
    )
  }
  invisible(TRUE)
}

clean_drug_id <- function(x) {
  out <- tolower(trimws(as.character(x)))
  out[is.na(x)] <- NA_character_
  out
}

normalize_lookup_text <- function(x) {
  out <- toupper(trimws(as.character(x)))
  out[is.na(x)] <- ""
  out
}

row_any_equal <- function(dat, columns, value) {
  if (!length(columns)) return(rep(FALSE, nrow(dat)))
  flags <- lapply(columns, function(column) normalize_lookup_text(dat[[column]]) == value)
  Reduce(`|`, flags)
}

row_any_contains <- function(dat, columns, pattern) {
  if (!length(columns)) return(rep(FALSE, nrow(dat)))
  flags <- lapply(columns, function(column) grepl(pattern, normalize_lookup_text(dat[[column]]), fixed = TRUE))
  Reduce(`|`, flags)
}

classify_pd_drug_inventory <- function(drug) {
  drug <- as.data.frame(drug, stringsAsFactors = FALSE)
  if (!"RXDDRGID" %in% names(drug)) stop("RXQ_DRUG.XPT does not contain RXDDRGID.")
  drug$RXDDRGID <- clean_drug_id(drug$RXDDRGID)

  drug_level2_cols <- grep("^RXDDCN[0-9]+B$", names(drug), value = TRUE)
  ingredient_level2_cols <- grep("^RXDICN[0-9]+B$", names(drug), value = TRUE)
  all_category_cols <- grep("^(RXDDCN|RXDICN)", names(drug), value = TRUE)
  drug_level3_cols <- grep("^RXDDCN[0-9]+C$", names(drug), value = TRUE)

  drug$pd_drug_level2_exact <- row_any_equal(drug, drug_level2_cols, "ANTIPARKINSON AGENTS")
  drug$pd_ingredient_level2_exact <- row_any_equal(drug, ingredient_level2_cols, "ANTIPARKINSON AGENTS")
  drug$pd_any_level2_exact <- drug$pd_drug_level2_exact | drug$pd_ingredient_level2_exact
  drug$pd_any_category_text <- row_any_contains(drug, all_category_cols, "ANTIPARKINSON")
  drug$pd_drug_dopaminergic_level3 <- row_any_contains(
    drug, drug_level3_cols, "DOPAMINERGIC ANTIPARKINSONISM"
  )
  drug
}

prepare_pd_inventory <- function(lookup_path = file.path(lookup_dir, "RXQ_DRUG.XPT"), force = FALSE) {
  if (force || !xpt_signature_ok(lookup_path)) {
    download_cdc_xpt(1988L, "RXQ_DRUG", lookup_path, force = force)
  }
  classified <- classify_pd_drug_inventory(read_xpt_file(lookup_path))
  flag_columns <- c(
    "pd_drug_level2_exact", "pd_ingredient_level2_exact", "pd_any_level2_exact",
    "pd_any_category_text", "pd_drug_dopaminergic_level3"
  )
  inventory <- classified[Reduce(`|`, lapply(flag_columns, function(x) classified[[x]])), , drop = FALSE]
  destination <- file.path(derived_dir, "pd_drug_inventory.csv")
  utils::write.csv(inventory, destination, row.names = FALSE, na = "")
  inventory
}

pd_id_sets <- function(inventory) {
  list(
    pd_main = unique(inventory$RXDDRGID[inventory$pd_any_level2_exact]),
    pd_drug_level2 = unique(inventory$RXDDRGID[inventory$pd_drug_level2_exact]),
    pd_dopaminergic = unique(inventory$RXDDRGID[inventory$pd_drug_dopaminergic_level3])
  )
}
