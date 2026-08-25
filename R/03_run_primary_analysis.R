# Copyright (c) 2026 Cao Zhuohua
# SPDX-License-Identifier: MIT

options(stringsAsFactors = FALSE)
options(warn = 1)
options(timeout = max(600, getOption("timeout")))
options(survey.lonely.psu = "adjust")
options(encoding = "UTF-8")

.script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) "")
if (is.null(.script_file) || !nzchar(.script_file)) {
  .script_args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(.script_args)) .script_file <- sub("^--file=", "", .script_args[[1]])
}
if (is.null(.script_file) || !nzchar(.script_file)) .script_file <- file.path(getwd(), "R", "03_run_primary_analysis.R")
SCRIPT_FILE <- normalizePath(.script_file, winslash = "/", mustWork = FALSE)
.script_dir <- dirname(SCRIPT_FILE)
source(file.path(.script_dir, "00_config.R"))
source(file.path(R_DIR, "01_nhanes_acquisition_helpers.R"))

LOCK_DIR <- file.path(ROOT, ".analysis_running")
if (!dir.create(LOCK_DIR, showWarnings = FALSE)) {
  lock_note <- file.path(LOCK_DIR, "owner.txt")
  owner <- if (file.exists(lock_note)) paste(readLines(lock_note, warn = FALSE), collapse = "; ") else "owner unknown"
  stop("Another corrected survey analysis is running, or a stale lock exists: ", LOCK_DIR, " (", owner, ")")
}
writeLines(
  c(paste0("pid=", Sys.getpid()), paste0("started=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"))),
  file.path(LOCK_DIR, "owner.txt")
)
.lock_guard <- new.env(parent = emptyenv())
.lock_guard$path <- LOCK_DIR
reg.finalizer(.lock_guard, function(e) unlink(e$path, recursive = TRUE, force = TRUE), onexit = TRUE)

.libPaths(c(LOCAL_LIB, .libPaths()))

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(forcats)
  library(survey)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(ragg)
  library(jsonlite)
})

set.seed(20260714)

LOG_FILE <- file.path(LOG_DIR, "corrected_analysis.log")

ensure_runtime_dirs()
assert_nhanes_data_ready()
DRUG_INVENTORY <- file.path(derived_dir, "pd_drug_inventory.csv")

if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

log_msg <- function(...) {
  message_text <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", paste0(..., collapse = ""))
  cat(message_text, "\n")
  cat(message_text, "\n", file = LOG_FILE, append = TRUE)
}

write_table <- function(x, filename) {
  readr::write_csv(x, file.path(TABLE_DIR, filename), na = "")
}

safe_numeric <- function(x) suppressWarnings(as.numeric(x))

safe_q <- function(x) {
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)
  if (any(ok)) out[ok] <- p.adjust(x[ok], method = "BH")
  out
}

fmt_p <- function(x) {
  ifelse(is.na(x), "NA", ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
}

fmt_ci <- function(or, low, high) {
  ifelse(is.finite(or) & is.finite(low) & is.finite(high),
         sprintf("%.2f (%.2f-%.2f)", or, low, high), "NA")
}

capture_warning <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warning = paste(unique(warnings), collapse = "; "))
}

cycles <- tibble::tribble(
  ~suffix, ~cycle,      ~cycle_year, ~weight_variable,
  "D",     "2005-2006", 2005L,       "WTSB2YR",
  "E",     "2007-2008", 2007L,       "WTSB2YR",
  "F",     "2009-2010", 2009L,       "WTSB2YR",
  "G",     "2011-2012", 2011L,       "WTSA2YR",
  "H",     "2013-2014", 2013L,       "WTSA2YR",
  "I",     "2015-2016", 2015L,       "WTSA2YR",
  "J",     "2017-2018", 2017L,       "WTSA2YR"
)

pah_vars <- c("URXP01", "URXP03", "URXP04", "URXP06", "URXP10")
lod_vars <- c("URDP01LC", "URDP03LC", "URDP04LC", "URDP06LC", "URDP10LC")
pah_labels <- c(
  URXP01 = "1-hydroxynaphthalene",
  URXP03 = "3-hydroxyfluorene",
  URXP04 = "2-hydroxyfluorene",
  URXP06 = "1-hydroxyphenanthrene",
  URXP10 = "1-hydroxypyrene"
)
pah_labels_cn <- c(
  URXP01 = "1-羟基萘",
  URXP03 = "3-羟基芴",
  URXP04 = "2-羟基芴",
  URXP06 = "1-羟基菲",
  URXP10 = "1-羟基芘"
)

read_cycle_xpt <- function(prefix, suffix, keep = NULL) {
  path <- file.path(RAW_DIR, paste0(prefix, "_", suffix, ".XPT"))
  if (!file.exists(path)) stop("Missing XPT: ", path)
  dat <- haven::read_xpt(path)
  if (!is.null(keep)) dat <- dplyr::select(dat, any_of(keep))
  dat
}

clean_drug_id <- function(x) {
  tolower(trimws(as.character(x)))
}

clean_drug_name <- function(x) {
  out <- toupper(trimws(as.character(x)))
  out[is.na(out)] <- ""
  out
}

weighted_quantile <- function(x, w, probs = c(0.25, 0.5, 0.75)) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]
  w <- w[ok]
  if (!length(x)) return(rep(NA_real_, length(probs)))
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cdf <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cdf >= p)[1]], numeric(1))
}

weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

weighted_sd <- function(x, w) {
  mu <- weighted_mean(x, w)
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!is.finite(mu) || sum(ok) < 2) return(NA_real_)
  sqrt(sum(w[ok] * (x[ok] - mu)^2) / sum(w[ok]))
}

log_msg("Reading seven NHANES cycles")

demo <- purrr::pmap_dfr(cycles, function(suffix, cycle, cycle_year, weight_variable) {
  read_cycle_xpt(
    "DEMO", suffix,
    c("SEQN", "SDMVPSU", "SDMVSTRA", "RIDSTATR", "RIDAGEYR", "RIAGENDR",
      "RIDRETH1", "DMDEDUC2", "INDFMPIR")
  ) %>%
    mutate(cycle = cycle, cycle_year = cycle_year, cycle_suffix = suffix)
})

supp_creatinine <- list(
  I = haven::read_xpt(file.path(SUPP_DIR, "ALB_CR_I.XPT")) %>%
    select(SEQN, URXUCR_ALB = URXUCR),
  J = haven::read_xpt(file.path(SUPP_DIR, "ALB_CR_J.XPT")) %>%
    select(SEQN, URXUCR_ALB = URXUCR)
)

pah <- purrr::pmap_dfr(cycles, function(suffix, cycle, cycle_year, weight_variable) {
  raw <- read_cycle_xpt(
    "PAH", suffix,
    c("SEQN", "WTSB2YR", "WTSA2YR", pah_vars, lod_vars, "URXUCR")
  )
  if (suffix %in% c("I", "J")) raw <- left_join(raw, supp_creatinine[[suffix]], by = "SEQN")
  raw %>%
    mutate(
      cycle = cycle,
      cycle_year = cycle_year,
      cycle_suffix = suffix,
      weight_source = weight_variable,
      weight_2yr = safe_numeric(.data[[weight_variable]]),
      URXUCR = if ("URXUCR" %in% names(.)) safe_numeric(URXUCR) else safe_numeric(URXUCR_ALB),
      creatinine_source = if_else(suffix %in% c("I", "J"), "ALB_CR", "PAH")
    ) %>%
    select(SEQN, cycle, cycle_year, cycle_suffix, weight_source, weight_2yr,
           all_of(pah_vars), any_of(lod_vars), URXUCR, creatinine_source)
})

drug_inventory <- prepare_pd_inventory(
  lookup_path = file.path(lookup_dir, "RXQ_DRUG.XPT"),
  force = FALSE
) %>%
  mutate(
    RXDDRGID = clean_drug_id(RXDDRGID),
    across(starts_with("pd_"), as.logical)
  )

pd_id_sets <- list(
  pd_main = drug_inventory %>% filter(pd_any_level2_exact) %>% pull(RXDDRGID) %>% unique(),
  pd_drug_level2 = drug_inventory %>% filter(pd_drug_level2_exact) %>% pull(RXDDRGID) %>% unique(),
  pd_dopaminergic = drug_inventory %>% filter(pd_drug_dopaminergic_level3) %>% pull(RXDDRGID) %>% unique()
)

pd_definition_summary <- tibble(
  definition = names(pd_id_sets),
  drug_id_count = lengths(pd_id_sets),
  description = c(
    "Any drug or ingredient level-2 category exactly ANTIPARKINSON AGENTS",
    "Drug-level level-2 category exactly ANTIPARKINSON AGENTS",
    "Drug-level level-3 category contains DOPAMINERGIC ANTIPARKINSONISM"
  )
)
write_table(pd_definition_summary, "Table01_PD_prescription_proxy_definitions.csv")

rx_raw <- purrr::pmap_dfr(cycles, function(suffix, cycle, cycle_year, weight_variable) {
  read_cycle_xpt(
    "RXQ_RX", suffix,
    c("SEQN", "RXDUSE", "RXDDRUG", "RXDDRGID", "RXQSEEN", "RXDDAYS", "RXDCOUNT")
  ) %>%
    mutate(cycle = cycle, cycle_suffix = suffix)
})

unknown_drug_values <- c(
  "55555", "77777", "99999", "UNKNOWN DRUG", "REFUSED", "DON'T KNOW", "DONT KNOW"
)

rx_flagged <- rx_raw %>%
  mutate(
    RXDDRGID_clean = clean_drug_id(RXDDRGID),
    RXDDRUG_clean = clean_drug_name(RXDDRUG),
    has_unknown_or_refused_drug = RXDUSE == 1 & RXDDRUG_clean %in% unknown_drug_values,
    valid_drug_name = !has_unknown_or_refused_drug & RXDDRUG_clean != "",
    pd_main_hit = RXDDRGID_clean %in% pd_id_sets$pd_main,
    pd_drug_level2_hit = RXDDRGID_clean %in% pd_id_sets$pd_drug_level2,
    pd_dopaminergic_hit = RXDDRGID_clean %in% pd_id_sets$pd_dopaminergic
  )

pd_medication_matches <- rx_flagged %>%
  filter(pd_main_hit | pd_drug_level2_hit | pd_dopaminergic_hit) %>%
  select(SEQN, cycle, RXDUSE, RXDDRUG, RXDDRGID, RXDDRGID_clean,
         RXDDAYS, RXDCOUNT, pd_main_hit, pd_drug_level2_hit, pd_dopaminergic_hit)
write_table(pd_medication_matches, "TableS01_PD_medication_matches.csv")

rx_summary <- rx_flagged %>%
  group_by(SEQN, cycle) %>%
  summarise(
    rx_any_prescription = any(RXDUSE == 1, na.rm = TRUE),
    rx_no_prescription = any(RXDUSE == 2, na.rm = TRUE) & !any(RXDUSE == 1, na.rm = TRUE),
    rx_refused_or_unknown_lead = any(RXDUSE %in% c(7, 9), na.rm = TRUE),
    rx_unknown_or_refused_drug = any(has_unknown_or_refused_drug, na.rm = TRUE),
    rx_valid_drug_count = sum(valid_drug_name, na.rm = TRUE),
    pd_main = any(pd_main_hit, na.rm = TRUE),
    pd_drug_level2 = any(pd_drug_level2_hit, na.rm = TRUE),
    pd_dopaminergic = any(pd_dopaminergic_hit, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(rx_reliable = !rx_refused_or_unknown_lead & !rx_unknown_or_refused_drug)

smoking <- purrr::pmap_dfr(cycles, function(suffix, cycle, cycle_year, weight_variable) {
  read_cycle_xpt("SMQ", suffix, c("SEQN", "SMQ020", "SMQ040")) %>%
    transmute(
      SEQN,
      cycle = cycle,
      smoking_status = case_when(
        SMQ020 == 2 ~ "Never",
        SMQ020 == 1 & SMQ040 %in% c(1, 2) ~ "Current",
        SMQ020 == 1 & (SMQ040 == 3 | is.na(SMQ040)) ~ "Former",
        TRUE ~ NA_character_
      ),
      smoking_status_strict = case_when(
        SMQ020 == 2 ~ "Never",
        SMQ020 == 1 & SMQ040 %in% c(1, 2) ~ "Current",
        SMQ020 == 1 & SMQ040 == 3 ~ "Former",
        TRUE ~ NA_character_
      ),
      smoking_imputed_former = SMQ020 == 1 & is.na(SMQ040)
    )
})

alcohol <- purrr::pmap_dfr(cycles, function(suffix, cycle, cycle_year, weight_variable) {
  raw <- read_cycle_xpt(
    "ALQ", suffix,
    c("SEQN", "ALQ101", "ALQ110", "ALQ120Q", "ALQ120U", "ALQ111", "ALQ121")
  )
  needed <- c("ALQ101", "ALQ110", "ALQ120Q", "ALQ120U", "ALQ111", "ALQ121")
  for (name in setdiff(needed, names(raw))) raw[[name]] <- NA_real_

  if (suffix != "J") {
    raw %>%
      transmute(
        SEQN,
        cycle = cycle,
        alcohol_frequency_days_year = case_when(
          ALQ120Q %in% c(777, 999) ~ NA_real_,
          ALQ120U == 1 ~ safe_numeric(ALQ120Q) * 52,
          ALQ120U == 2 ~ safe_numeric(ALQ120Q) * 12,
          ALQ120U == 3 ~ safe_numeric(ALQ120Q),
          TRUE ~ NA_real_
        ),
        alcohol_monthly = case_when(
          ALQ101 %in% c(7, 9) ~ NA_character_,
          ALQ101 == 2 ~ "No",
          ALQ101 == 1 & alcohol_frequency_days_year >= 12 ~ "Yes",
          ALQ101 == 1 & alcohol_frequency_days_year < 12 ~ "No",
          TRUE ~ NA_character_
        ),
        alcohol_legacy = case_when(ALQ101 == 1 ~ "Yes", ALQ101 == 2 ~ "No", TRUE ~ NA_character_),
        alcohol_source = "ALQ101 + ALQ120Q/U"
      )
  } else {
    raw %>%
      transmute(
        SEQN,
        cycle = cycle,
        alcohol_frequency_days_year = case_when(
          ALQ121 == 1 ~ 365,
          ALQ121 == 2 ~ 300,
          ALQ121 == 3 ~ 182,
          ALQ121 == 4 ~ 104,
          ALQ121 == 5 ~ 52,
          ALQ121 == 6 ~ 30,
          ALQ121 == 7 ~ 12,
          ALQ121 == 8 ~ 9,
          ALQ121 == 9 ~ 4.5,
          ALQ121 == 10 ~ 1.5,
          ALQ121 == 0 | ALQ111 == 2 ~ 0,
          TRUE ~ NA_real_
        ),
        alcohol_monthly = case_when(
          ALQ121 %in% 1:7 ~ "Yes",
          ALQ121 %in% c(0, 8, 9, 10) | ALQ111 == 2 ~ "No",
          ALQ121 %in% c(77, 99) ~ NA_character_,
          TRUE ~ NA_character_
        ),
        alcohol_legacy = case_when(ALQ111 == 1 ~ "Yes", ALQ111 == 2 ~ "No", TRUE ~ NA_character_),
        alcohol_source = "ALQ111 + ALQ121"
      )
  }
})

bmx <- purrr::pmap_dfr(cycles, function(suffix, cycle, cycle_year, weight_variable) {
  read_cycle_xpt("BMX", suffix, c("SEQN", "BMXBMI")) %>%
    transmute(SEQN, cycle = cycle, BMXBMI = safe_numeric(BMXBMI))
})

log_msg("Merging modules and deriving corrected weights/design IDs")

dat <- demo %>%
  left_join(pah, by = c("SEQN", "cycle", "cycle_year", "cycle_suffix")) %>%
  left_join(rx_summary, by = c("SEQN", "cycle")) %>%
  left_join(smoking, by = c("SEQN", "cycle")) %>%
  left_join(alcohol, by = c("SEQN", "cycle")) %>%
  left_join(bmx, by = c("SEQN", "cycle")) %>%
  mutate(
    across(c(pd_main, pd_drug_level2, pd_dopaminergic, rx_reliable), ~replace_na(.x, FALSE)),
    sex = factor(case_when(RIAGENDR == 1 ~ "Male", RIAGENDR == 2 ~ "Female", TRUE ~ NA_character_),
                 levels = c("Female", "Male")),
    race = factor(
      case_when(
        RIDRETH1 == 1 ~ "Mexican American",
        RIDRETH1 == 2 ~ "Other Hispanic",
        RIDRETH1 == 3 ~ "Non-Hispanic White",
        RIDRETH1 == 4 ~ "Non-Hispanic Black",
        RIDRETH1 == 5 ~ "Other race",
        TRUE ~ NA_character_
      ),
      levels = c("Non-Hispanic White", "Non-Hispanic Black", "Mexican American", "Other Hispanic", "Other race")
    ),
    education = factor(
      case_when(
        DMDEDUC2 %in% c(1, 2) ~ "Less than high school",
        DMDEDUC2 == 3 ~ "High school/GED",
        DMDEDUC2 == 4 ~ "Some college/AA",
        DMDEDUC2 == 5 ~ "College graduate or above",
        TRUE ~ NA_character_
      ),
      levels = c("College graduate or above", "Some college/AA", "High school/GED", "Less than high school")
    ),
    smoking_status = factor(smoking_status, levels = c("Never", "Former", "Current")),
    smoking_status_strict = factor(smoking_status_strict, levels = c("Never", "Former", "Current")),
    alcohol_monthly = factor(alcohol_monthly, levels = c("No", "Yes")),
    alcohol_legacy = factor(alcohol_legacy, levels = c("No", "Yes")),
    cycle = factor(cycle, levels = cycles$cycle),
    era = factor(
      case_when(
        cycle %in% c("2005-2006", "2007-2008", "2009-2010") ~ "2005-2010",
        cycle %in% c("2011-2012", "2013-2014") ~ "2011-2014",
        cycle %in% c("2015-2016", "2017-2018") ~ "2015-2018"
      ),
      levels = c("2005-2010", "2011-2014", "2015-2018")
    ),
    wt_pah_14yr = safe_numeric(weight_2yr) / nrow(cycles),
    strata_id = interaction(cycle, SDMVSTRA, drop = TRUE, lex.order = TRUE),
    psu_id = interaction(cycle, SDMVSTRA, SDMVPSU, drop = TRUE, lex.order = TRUE),
    legacy_cluster_id = interaction(cycle, SDMVPSU, drop = TRUE, lex.order = TRUE),
    pd_main_num = as.integer(pd_main),
    pd_drug_level2_num = as.integer(pd_drug_level2),
    pd_dopaminergic_num = as.integer(pd_dopaminergic),
    pd_main_label = factor(if_else(pd_main, "PD proxy", "Non-PD"), levels = c("Non-PD", "PD proxy"))
  )

for (v in pah_vars) {
  dat[[paste0("log2_", v)]] <- ifelse(dat[[v]] > 0, log2(dat[[v]]), NA_real_)
  dat[[paste0("creatinine_adj_", v)]] <- ifelse(dat[[v]] > 0 & dat$URXUCR > 0, dat[[v]] / dat$URXUCR, NA_real_)
  dat[[paste0("log2_creatinine_adj_", v)]] <- ifelse(
    dat[[paste0("creatinine_adj_", v)]] > 0,
    log2(dat[[paste0("creatinine_adj_", v)]]), NA_real_
  )
}
dat$log2_urine_creatinine <- ifelse(dat$URXUCR > 0, log2(dat$URXUCR), NA_real_)

log_pah_vars <- paste0("log2_", pah_vars)
main_covariates <- c(
  "RIDAGEYR", "sex", "race", "education", "smoking_status", "BMXBMI",
  "log2_urine_creatinine", "cycle"
)

dat <- dat %>%
  mutate(
    design_eligible = is.finite(wt_pah_14yr) & wt_pah_14yr > 0 &
      !is.na(SDMVSTRA) & !is.na(SDMVPSU),
    adult = RIDAGEYR >= 20,
    five_pah_complete = if_all(all_of(log_pah_vars), is.finite),
    creatinine_complete = is.finite(log2_urine_creatinine),
    main_covariates_complete = is.finite(RIDAGEYR) & !is.na(sex) & !is.na(race) &
      !is.na(education) & !is.na(smoking_status) & is.finite(BMXBMI) &
      is.finite(log2_urine_creatinine) & !is.na(cycle),
    analytic_main = design_eligible & adult & rx_reliable & five_pah_complete &
      creatinine_complete & main_covariates_complete,
    analytic_alcohol = analytic_main & !is.na(alcohol_monthly),
    analytic_income = analytic_main & is.finite(INDFMPIR),
    analytic_strict_smoking = design_eligible & adult & rx_reliable & five_pah_complete &
      creatinine_complete & !is.na(RIDAGEYR) & !is.na(sex) & !is.na(race) &
      !is.na(education) & !is.na(smoking_status_strict) & is.finite(BMXBMI) & !is.na(cycle)
  )

pre_score_audit <- tibble(
  condition = c(
    "All DEMO participants", "Age >=20", "Positive corrected PAH weight and design IDs",
    "Adult + design eligible", "Adult + design + reliable Rx",
    "+ five PAHs complete", "+ urine creatinine complete", "+ main covariates complete",
    "Final analytic_main"
  ),
  n = c(
    nrow(dat), sum(dat$adult, na.rm = TRUE), sum(dat$design_eligible, na.rm = TRUE),
    sum(dat$adult & dat$design_eligible, na.rm = TRUE),
    sum(dat$adult & dat$design_eligible & dat$rx_reliable, na.rm = TRUE),
    sum(dat$adult & dat$design_eligible & dat$rx_reliable & dat$five_pah_complete, na.rm = TRUE),
    sum(dat$adult & dat$design_eligible & dat$rx_reliable & dat$five_pah_complete & dat$creatinine_complete, na.rm = TRUE),
    sum(dat$adult & dat$design_eligible & dat$rx_reliable & dat$five_pah_complete & dat$creatinine_complete & dat$main_covariates_complete, na.rm = TRUE),
    sum(dat$analytic_main, na.rm = TRUE)
  ),
  pd_main_cases = c(
    sum(dat$pd_main_num, na.rm = TRUE),
    sum(dat$pd_main_num[dat$adult], na.rm = TRUE),
    sum(dat$pd_main_num[dat$design_eligible], na.rm = TRUE),
    sum(dat$pd_main_num[dat$adult & dat$design_eligible], na.rm = TRUE),
    sum(dat$pd_main_num[dat$adult & dat$design_eligible & dat$rx_reliable], na.rm = TRUE),
    sum(dat$pd_main_num[dat$adult & dat$design_eligible & dat$rx_reliable & dat$five_pah_complete], na.rm = TRUE),
    sum(dat$pd_main_num[dat$adult & dat$design_eligible & dat$rx_reliable & dat$five_pah_complete & dat$creatinine_complete], na.rm = TRUE),
    sum(dat$pd_main_num[dat$adult & dat$design_eligible & dat$rx_reliable & dat$five_pah_complete & dat$creatinine_complete & dat$main_covariates_complete], na.rm = TRUE),
    sum(dat$pd_main_num[dat$analytic_main], na.rm = TRUE)
  )
)
write_table(pre_score_audit, "Table00_pre_score_condition_audit.csv")
if (!any(dat$analytic_main, na.rm = TRUE)) {
  stop("analytic_main is empty; inspect Table00_pre_score_condition_audit.csv")
}
if (STRICT_VALIDATION &&
    (nrow(dat) != expected_reference$source_demo_n ||
     sum(dat$adult, na.rm = TRUE) != expected_reference$adult_n ||
     sum(dat$adult & dat$design_eligible, na.rm = TRUE) != expected_reference$adult_pah_design_n)) {
  stop(
    "Reference sample-flow gate failed: observed source/adult/adult-design counts are ",
    nrow(dat), "/", sum(dat$adult, na.rm = TRUE), "/",
    sum(dat$adult & dat$design_eligible, na.rm = TRUE)
  )
}

analytic_for_scores <- dat %>% filter(analytic_main)
score_w <- analytic_for_scores$wt_pah_14yr

quartile_cutpoints <- map_dfr(pah_vars, function(v) {
  lv <- paste0("log2_", v)
  cuts <- weighted_quantile(analytic_for_scores[[lv]], score_w)
  tibble(
    exposure = v,
    exposure_label = pah_labels[[v]],
    exposure_label_cn = pah_labels_cn[[v]],
    q25_log2 = cuts[1], q50_log2 = cuts[2], q75_log2 = cuts[3],
    q25_raw = 2^cuts[1], q50_raw = 2^cuts[2], q75_raw = 2^cuts[3]
  )
})
write_table(quartile_cutpoints, "Table02_weighted_quartile_cutpoints.csv")

for (v in pah_vars) {
  lv <- paste0("log2_", v)
  cuts <- quartile_cutpoints %>% filter(exposure == v) %>% select(q25_log2, q50_log2, q75_log2) %>% unlist(use.names = FALSE)
  qvar <- paste0(v, "_quartile")
  dat[[qvar]] <- cut(
    dat[[lv]], breaks = c(-Inf, cuts, Inf), labels = c("Q1", "Q2", "Q3", "Q4"),
    include.lowest = TRUE, ordered_result = FALSE
  )
  dat[[paste0(v, "_qscore")]] <- as.numeric(dat[[qvar]])
}

weighted_means <- vapply(log_pah_vars, function(v) weighted_mean(analytic_for_scores[[v]], score_w), numeric(1))
weighted_sds <- vapply(log_pah_vars, function(v) weighted_sd(analytic_for_scores[[v]], score_w), numeric(1))

for (v in log_pah_vars) dat[[paste0("z_", str_remove(v, "^log2_"))]] <- (dat[[v]] - weighted_means[[v]]) / weighted_sds[[v]]
z_vars <- paste0("z_", pah_vars)
dat$pah_z_mean <- rowMeans(dat[, z_vars], na.rm = FALSE)

x_score <- as.matrix(analytic_for_scores[, log_pah_vars])
x_center <- sweep(x_score, 2, weighted_means, "-")
x_scaled <- sweep(x_center, 2, weighted_sds, "/")
w_norm <- score_w / sum(score_w)
weighted_cor <- crossprod(x_scaled * sqrt(w_norm), x_scaled * sqrt(w_norm))
eig <- eigen(weighted_cor, symmetric = TRUE)
pc1_loading <- eig$vectors[, 1]
if (mean(pc1_loading) < 0) pc1_loading <- -pc1_loading
names(pc1_loading) <- pah_vars

all_z <- as.matrix(dat[, z_vars])
dat$pah_pc1_raw <- as.numeric(all_z %*% pc1_loading)
pc1_mu <- weighted_mean(dat$pah_pc1_raw[dat$analytic_main], dat$wt_pah_14yr[dat$analytic_main])
pc1_sd <- weighted_sd(dat$pah_pc1_raw[dat$analytic_main], dat$wt_pah_14yr[dat$analytic_main])
dat$pah_pc1 <- (dat$pah_pc1_raw - pc1_mu) / pc1_sd

qscore_vars <- paste0(pah_vars, "_qscore")
dat$pah_quantile_sum <- rowSums(dat[, qscore_vars], na.rm = FALSE)
qsum_mu <- weighted_mean(dat$pah_quantile_sum[dat$analytic_main], dat$wt_pah_14yr[dat$analytic_main])
qsum_sd <- weighted_sd(dat$pah_quantile_sum[dat$analytic_main], dat$wt_pah_14yr[dat$analytic_main])
dat$pah_quantile_sum_sd <- (dat$pah_quantile_sum - qsum_mu) / qsum_sd

pca_loadings <- tibble(
  exposure = pah_vars,
  exposure_label = unname(pah_labels[pah_vars]),
  exposure_label_cn = unname(pah_labels_cn[pah_vars]),
  PC1_loading = as.numeric(pc1_loading),
  variance_explained_PC1 = eig$values[1] / sum(eig$values)
)
write_table(pca_loadings, "Table03_weighted_PCA_loadings.csv")

correlation_table <- as.data.frame(weighted_cor) %>%
  mutate(exposure_row = pah_vars, .before = 1)
names(correlation_table)[-1] <- pah_vars
write_table(correlation_table, "Table04_weighted_PAH_correlation_matrix.csv")

readr::write_csv(dat %>% filter(analytic_main), file.path(DATA_DIR, "NHANES_2005_2018_corrected_PAH_PD_analytic_main.csv"), na = "")
readr::write_csv(dat %>% filter(design_eligible), file.path(DATA_DIR, "NHANES_2005_2018_corrected_PAH_design_base.csv"), na = "")

log_msg("Building corrected full-subsample survey design")

design_data <- dat %>% filter(design_eligible)
design_all <- survey::svydesign(
  ids = ~psu_id,
  strata = ~strata_id,
  weights = ~wt_pah_14yr,
  data = design_data,
  nest = TRUE
)
design_main <- subset(design_all, analytic_main)

if (STRICT_VALIDATION &&
    (sum(dat$analytic_main, na.rm = TRUE) != expected_reference$analytic_n ||
     sum(dat$pd_main_num[dat$analytic_main], na.rm = TRUE) != expected_reference$primary_proxy_cases ||
     survey::degf(design_main) != expected_reference$design_df)) {
  stop(
    "Strict main-domain gate failed: observed N=", sum(dat$analytic_main, na.rm = TRUE),
    ", cases=", sum(dat$pd_main_num[dat$analytic_main], na.rm = TRUE),
    ", design df=", survey::degf(design_main)
  )
}

design_audit <- tibble(
  metric = c(
    "Declared cycles", "Actual analytic cycles", "Legacy cycle+PSU IDs",
    "Correct cycle+stratum+PSU IDs in design base", "Correct strata IDs in design base",
    "PSU minus strata identity", "survey::degf(design_all)", "survey::degf(design_main)",
    "Main analytic N", "Main proxy cases"
  ),
  value = c(
    nrow(cycles), n_distinct(droplevels(dat$cycle[dat$analytic_main])),
    n_distinct(dat$legacy_cluster_id[dat$analytic_main]),
    n_distinct(design_data$psu_id), n_distinct(design_data$strata_id),
    n_distinct(design_data$psu_id) - n_distinct(design_data$strata_id),
    survey::degf(design_all), survey::degf(design_main),
    sum(dat$analytic_main), sum(dat$pd_main_num[dat$analytic_main])
  )
)
write_table(design_audit, "Table05_corrected_design_audit.csv")

log_msg("Data construction complete")

# -----------------------------------------------------------------------------
# Descriptive tables and survey model helpers
# -----------------------------------------------------------------------------

sample_flow <- pre_score_audit %>%
  mutate(
    step = row_number(),
    layer = condition,
    non_case_n = n - pd_main_cases,
    analysis_role = case_when(
      condition == "All DEMO participants" ~ "Source population across seven public DEMO files",
      condition == "Final analytic_main" ~ "Primary corrected survey-regression domain",
      TRUE ~ "Sequential eligibility/completeness filter"
    )
  ) %>%
  select(step, layer, n, pd_main_cases, non_case_n, analysis_role)
write_table(sample_flow, "Table06_corrected_sample_flow.csv")

cycle_audit <- dat %>%
  group_by(cycle, cycle_suffix) %>%
  summarise(
    weight_source = first(weight_source[!is.na(weight_source) & weight_source != ""], default = NA_character_),
    creatinine_source = first(creatinine_source[!is.na(creatinine_source) & creatinine_source != ""], default = NA_character_),
    demo_n = n(),
    adult_n = sum(adult, na.rm = TRUE),
    positive_weight_n = sum(design_eligible, na.rm = TRUE),
    adult_positive_weight_n = sum(adult & design_eligible, na.rm = TRUE),
    reliable_rx_n = sum(adult & design_eligible & rx_reliable, na.rm = TRUE),
    five_pah_complete_n = sum(adult & design_eligible & rx_reliable & five_pah_complete, na.rm = TRUE),
    creatinine_complete_n = sum(adult & design_eligible & rx_reliable & five_pah_complete & creatinine_complete, na.rm = TRUE),
    analytic_main_n = sum(analytic_main, na.rm = TRUE),
    main_proxy_cases = sum(pd_main_num[analytic_main], na.rm = TRUE),
    drug_level2_cases = sum(pd_drug_level2_num[analytic_main], na.rm = TRUE),
    dopaminergic_cases = sum(pd_dopaminergic_num[analytic_main], na.rm = TRUE),
    .groups = "drop"
  )
write_table(cycle_audit, "Table07_cycle_specific_sample_audit.csv")

alcohol_audit <- dat %>%
  filter(analytic_main) %>%
  group_by(cycle, alcohol_source, alcohol_monthly) %>%
  summarise(n = n(), cases = sum(pd_main_num), .groups = "drop") %>%
  complete(cycle, alcohol_source, alcohol_monthly, fill = list(n = 0L, cases = 0L))
write_table(alcohol_audit, "Table08_harmonized_alcohol_audit.csv")

smoking_audit <- dat %>%
  summarise(
    ever_smoker_missing_SMQ040_n = sum(smoking_imputed_former, na.rm = TRUE),
    in_main_analytic_n = sum(smoking_imputed_former & analytic_main, na.rm = TRUE),
    in_main_analytic_cases = sum(pd_main_num[smoking_imputed_former & analytic_main], na.rm = TRUE)
  )
write_table(smoking_audit, "Table09_smoking_missingness_audit.csv")

subset_complete_design <- function(design, vars) {
  vars <- unique(vars)
  missing_vars <- setdiff(vars, names(design$variables))
  if (length(missing_vars)) stop("Variables absent from survey design: ", paste(missing_vars, collapse = ", "))
  keep <- complete.cases(design$variables[, vars, drop = FALSE])
  design[keep, ]
}

empty_model_row <- function(analysis, outcome, exposure, exposure_label, model, formula_text,
                            n, cases, warning) {
  tibble(
    analysis = analysis,
    outcome = outcome,
    exposure = exposure,
    exposure_label = exposure_label,
    exposure_label_cn = if (str_remove(exposure, "^(log2_|log2_creatinine_adj_)") %in% pah_vars)
      pah_labels_cn[[str_remove(exposure, "^(log2_|log2_creatinine_adj_)")]] else "",
    model = model,
    formula = formula_text,
    n = n,
    cases = cases,
    design_df = NA_real_,
    residual_df = NA_real_,
    coefficients_n = NA_integer_,
    events_per_coefficient = NA_real_,
    beta = NA_real_, se = NA_real_, ci_low_beta = NA_real_, ci_high_beta = NA_real_,
    effect = NA_real_, effect_low = NA_real_, effect_high = NA_real_,
    p_value = NA_real_, converged = FALSE, warning = warning
  )
}

fit_svy_one <- function(design, outcome, exposure, covariates, model,
                        exposure_label, analysis = "single_pah") {
  vars <- unique(c(outcome, exposure, covariates))
  des <- tryCatch(subset_complete_design(design, vars), error = function(e) e)
  formula_text <- paste(outcome, "~", paste(c(exposure, covariates), collapse = " + "))
  if (inherits(des, "error")) {
    return(empty_model_row(analysis, outcome, exposure, exposure_label, model, formula_text,
                           NA_integer_, NA_integer_, conditionMessage(des)))
  }
  n <- nrow(des$variables)
  cases <- sum(des$variables[[outcome]] == 1, na.rm = TRUE)
  if (n < 50 || cases < 5) {
    return(empty_model_row(analysis, outcome, exposure, exposure_label, model, formula_text,
                           n, cases, "Too few observations or cases for prespecified minimum"))
  }
  formula <- as.formula(formula_text)
  captured <- capture_warning(survey::svyglm(formula, design = des, family = quasibinomial()))
  fit <- captured$value
  if (inherits(fit, "error")) {
    return(empty_model_row(analysis, outcome, exposure, exposure_label, model, formula_text,
                           n, cases, paste(c(captured$warning, conditionMessage(fit)), collapse = "; ")))
  }
  coef_table <- summary(fit)$coefficients
  if (!exposure %in% rownames(coef_table)) {
    return(empty_model_row(analysis, outcome, exposure, exposure_label, model, formula_text,
                           n, cases, paste0("Exposure term absent: ", exposure)))
  }
  p_col <- grep("^Pr\\(", colnames(coef_table), value = TRUE)[1]
  beta <- unname(coef_table[exposure, "Estimate"])
  se <- unname(coef_table[exposure, "Std. Error"])
  design_df <- max(1, survey::degf(des))
  tcrit <- qt(0.975, df = design_df)
  low <- beta - tcrit * se
  high <- beta + tcrit * se
  coefficients_n <- length(coef(fit)) - 1L
  tibble(
    analysis = analysis,
    outcome = outcome,
    exposure = exposure,
    exposure_label = exposure_label,
    exposure_label_cn = if (str_remove(exposure, "^(log2_|log2_creatinine_adj_)") %in% pah_vars)
      pah_labels_cn[[str_remove(exposure, "^(log2_|log2_creatinine_adj_)")]] else "",
    model = model,
    formula = formula_text,
    n = n,
    cases = cases,
    design_df = design_df,
    residual_df = fit$df.residual,
    coefficients_n = coefficients_n,
    events_per_coefficient = cases / max(1, coefficients_n),
    beta = beta,
    se = se,
    ci_low_beta = low,
    ci_high_beta = high,
    effect = exp(beta),
    effect_low = exp(low),
    effect_high = exp(high),
    p_value = unname(coef_table[exposure, p_col]),
    converged = isTRUE(fit$converged),
    warning = captured$warning
  )
}

fit_svy_multi <- function(design, outcome, exposures, covariates, model,
                          labels, analysis = "multi_pollutant") {
  vars <- unique(c(outcome, exposures, covariates))
  des <- tryCatch(subset_complete_design(design, vars), error = function(e) e)
  formula_text <- paste(outcome, "~", paste(c(exposures, covariates), collapse = " + "))
  if (inherits(des, "error")) {
    return(map_dfr(exposures, ~empty_model_row(
      analysis, outcome, .x, labels[[.x]], model, formula_text,
      NA_integer_, NA_integer_, conditionMessage(des)
    )))
  }
  n <- nrow(des$variables)
  cases <- sum(des$variables[[outcome]] == 1, na.rm = TRUE)
  captured <- capture_warning(survey::svyglm(as.formula(formula_text), design = des, family = quasibinomial()))
  fit <- captured$value
  if (inherits(fit, "error")) {
    return(map_dfr(exposures, ~empty_model_row(
      analysis, outcome, .x, labels[[.x]], model, formula_text, n, cases,
      paste(c(captured$warning, conditionMessage(fit)), collapse = "; ")
    )))
  }
  coef_table <- summary(fit)$coefficients
  p_col <- grep("^Pr\\(", colnames(coef_table), value = TRUE)[1]
  design_df <- max(1, survey::degf(des))
  tcrit <- qt(0.975, df = design_df)
  coefficients_n <- length(coef(fit)) - 1L
  map_dfr(exposures, function(exposure) {
    if (!exposure %in% rownames(coef_table)) {
      return(empty_model_row(analysis, outcome, exposure, labels[[exposure]], model,
                             formula_text, n, cases, paste0("Term absent: ", exposure)))
    }
    beta <- unname(coef_table[exposure, "Estimate"])
    se <- unname(coef_table[exposure, "Std. Error"])
    low <- beta - tcrit * se
    high <- beta + tcrit * se
    tibble(
      analysis = analysis, outcome = outcome, exposure = exposure,
      exposure_label = labels[[exposure]],
      exposure_label_cn = pah_labels_cn[[str_remove(exposure, "^log2_")]],
      model = model, formula = formula_text, n = n, cases = cases,
      design_df = design_df, residual_df = fit$df.residual,
      coefficients_n = coefficients_n,
      events_per_coefficient = cases / max(1, coefficients_n),
      beta = beta, se = se, ci_low_beta = low, ci_high_beta = high,
      effect = exp(beta), effect_low = exp(low), effect_high = exp(high),
      p_value = unname(coef_table[exposure, p_col]),
      converged = isTRUE(fit$converged), warning = captured$warning
    )
  })
}

get_svy_mean <- function(design, variable) {
  result <- survey::svymean(as.formula(paste0("~", variable)), design, na.rm = TRUE)
  c(estimate = unname(coef(result)[1]), se = unname(SE(result)[1]))
}

get_svy_quantiles <- function(design, variable, probs = c(0.25, 0.5, 0.75)) {
  result <- survey::svyquantile(
    as.formula(paste0("~", variable)), design,
    quantiles = probs, ci = FALSE, na.rm = TRUE
  )
  as.numeric(coef(result))
}

log_msg("Computing survey-weighted descriptive tables")

pd_distribution <- map_dfr(c("Non-PD", "PD proxy"), function(group) {
  des <- subset(design_main, pd_main_label == group)
  des$variables$.one <- 1
  total <- survey::svytotal(~.one, des)
  design_for_prevalence <- design_main
  design_for_prevalence$variables$.pd_indicator <- as.numeric(design_for_prevalence$variables$pd_main_num == 1)
  prevalence <- survey::svymean(~.pd_indicator, design_for_prevalence)
  pd_percent <- 100 * unname(coef(prevalence)[1])
  tibble(
    group = group,
    unweighted_n = nrow(des$variables),
    weighted_population = unname(coef(total)[1]),
    weighted_percent = if (group == "PD proxy") pd_percent else 100 - pd_percent,
    se_percent = 100 * unname(SE(prevalence)[1])
  )
})
write_table(pd_distribution, "Table10_weighted_PD_proxy_distribution.csv")

exposure_summary <- map_dfr(pah_vars, function(v) {
  lv <- paste0("log2_", v)
  mean_se <- get_svy_mean(design_main, lv)
  qs <- get_svy_quantiles(design_main, lv)
  tibble(
    exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
    weighted_geometric_mean = 2^mean_se["estimate"],
    weighted_log2_mean = mean_se["estimate"], weighted_log2_se = mean_se["se"],
    weighted_q25 = 2^qs[1], weighted_median = 2^qs[2], weighted_q75 = 2^qs[3]
  )
})
write_table(exposure_summary, "Table11_weighted_PAH_summary.csv")

exposure_by_pd <- map_dfr(pah_vars, function(v) {
  lv <- paste0("log2_", v)
  map_dfr(levels(design_main$variables$pd_main_label), function(group) {
    des <- subset(design_main, pd_main_label == group)
    mean_se <- get_svy_mean(des, lv)
    df <- max(1, degf(des))
    tcrit <- qt(0.975, df)
    tibble(
      exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
      group = group, unweighted_n = nrow(des$variables),
      geometric_mean = 2^mean_se["estimate"],
      geometric_mean_low = 2^(mean_se["estimate"] - tcrit * mean_se["se"]),
      geometric_mean_high = 2^(mean_se["estimate"] + tcrit * mean_se["se"]),
      log2_mean = mean_se["estimate"], log2_se = mean_se["se"], design_df = df
    )
  })
})
write_table(exposure_by_pd, "Table12_weighted_PAH_geometric_means_by_PD.csv")

lod_detection <- map2_dfr(pah_vars, lod_vars, function(v, lod) {
  if (!lod %in% names(design_main$variables)) return(tibble())
  des <- subset_complete_design(design_main, lod)
  ind_name <- paste0("detected_", v)
  des$variables[[ind_name]] <- as.numeric(des$variables[[lod]] == 0)
  estimate <- survey::svymean(as.formula(paste0("~", ind_name)), des, na.rm = TRUE)
  tibble(
    exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
    flag_variable = lod, nonmissing_flag_n = nrow(des$variables),
    unweighted_detected_percent = 100 * mean(des$variables[[ind_name]], na.rm = TRUE),
    weighted_detected_percent = 100 * unname(coef(estimate)[1]),
    weighted_se_percent = 100 * unname(SE(estimate)[1])
  )
})
write_table(lod_detection, "Table13_PAH_detection_frequency.csv")

continuous_baseline <- c("RIDAGEYR", "BMXBMI", "URXUCR", "INDFMPIR")
continuous_labels <- c(
  RIDAGEYR = "Age, years", BMXBMI = "BMI, kg/m2",
  URXUCR = "Urine creatinine, mg/dL", INDFMPIR = "Family income-to-poverty ratio"
)

baseline_continuous <- map_dfr(continuous_baseline, function(v) {
  p_value <- tryCatch(
    survey::svyttest(as.formula(paste(v, "~ pd_main_num")), design_main)$p.value,
    error = function(e) NA_real_
  )
  group_rows <- map_dfr(levels(design_main$variables$pd_main_label), function(group) {
    des <- subset(design_main, pd_main_label == group)
    mean_se <- get_svy_mean(des, v)
    tibble(group = group, estimate = mean_se["estimate"], se = mean_se["se"], unweighted_n = sum(!is.na(des$variables[[v]])))
  })
  group_rows %>%
    mutate(variable = v, label = continuous_labels[[v]], level = "Mean (SE)", p_value = p_value, type = "continuous") %>%
    select(variable, label, level, type, group, unweighted_n, estimate, se, p_value)
})

categorical_baseline <- c("sex", "race", "education", "smoking_status", "alcohol_monthly", "cycle")
categorical_labels <- c(
  sex = "Sex", race = "Race/ethnicity", education = "Education",
  smoking_status = "Smoking status", alcohol_monthly = "Harmonized monthly alcohol use",
  cycle = "NHANES cycle"
)

baseline_categorical <- map_dfr(categorical_baseline, function(v) {
  p_value <- tryCatch(
    survey::svychisq(as.formula(paste0("~", v, "+pd_main_label")), design_main, statistic = "F")$p.value,
    error = function(e) NA_real_
  )
  levels_v <- levels(droplevels(design_main$variables[[v]]))
  map_dfr(levels_v, function(level) {
    map_dfr(levels(design_main$variables$pd_main_label), function(group) {
      des <- subset(design_main, pd_main_label == group)
      indicator <- as.numeric(des$variables[[v]] == level)
      des$variables$.indicator <- indicator
      svy_est <- survey::svymean(~.indicator, des, na.rm = TRUE)
      tibble(
        variable = v, label = categorical_labels[[v]], level = level, type = "categorical",
        group = group, unweighted_n = sum(indicator, na.rm = TRUE),
        estimate = 100 * unname(coef(svy_est)[1]), se = 100 * unname(SE(svy_est)[1]),
        p_value = p_value
      )
    })
  })
})

baseline_table <- bind_rows(baseline_continuous, baseline_categorical)
write_table(baseline_table, "Table14_weighted_baseline_characteristics_long.csv")

# -----------------------------------------------------------------------------
# Prespecified primary continuous-exposure models
# -----------------------------------------------------------------------------

model_sets <- list(
  "Model 1: crude" = character(),
  "Model 2: age + sex + race + education + cycle" = c("RIDAGEYR", "sex", "race", "education", "cycle"),
  "Model 3: primary corrected" = main_covariates,
  "Model 4: + harmonized alcohol" = c(main_covariates, "alcohol_monthly"),
  "Model 5: + income-to-poverty ratio" = c(main_covariates, "INDFMPIR")
)

log_msg("Fitting primary single-PAH survey models")
single_pah_models <- imap_dfr(model_sets, function(covariates, model_name) {
  map_dfr(pah_vars, function(v) {
    fit_svy_one(
      design_main, "pd_main_num", paste0("log2_", v), covariates,
      model_name, pah_labels[[v]], analysis = "single_pah"
    )
  })
}) %>%
  group_by(model) %>%
  mutate(fdr_p_value = safe_q(p_value)) %>%
  ungroup() %>%
  mutate(
    OR_95CI = fmt_ci(effect, effect_low, effect_high),
    p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value)
  )
write_table(single_pah_models, "Table15_survey_single_PAH_models.csv")

primary_model <- single_pah_models %>% filter(model == "Model 3: primary corrected")

log_msg("Fitting creatinine-ratio sensitivity models")
creatinine_ratio_models <- map_dfr(pah_vars, function(v) {
  fit_svy_one(
    design_main, "pd_main_num", paste0("log2_creatinine_adj_", v),
    setdiff(main_covariates, "log2_urine_creatinine"),
    "Model 3 ratio sensitivity", pah_labels[[v]], analysis = "creatinine_ratio"
  )
}) %>%
  mutate(
    fdr_p_value = safe_q(p_value),
    OR_95CI = fmt_ci(effect, effect_low, effect_high),
    p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value)
  )
write_table(creatinine_ratio_models, "Table16_creatinine_ratio_sensitivity.csv")

log_msg("Fitting mixture proxy and multi-pollutant models")
mixture_definitions <- c(
  pah_z_mean = "Weighted mean z-score of five PAHs",
  pah_pc1 = "Weighted PCA PC1 of five PAHs",
  pah_quantile_sum_sd = "SD-scaled sum of weighted quartiles"
)
mixture_models <- imap_dfr(mixture_definitions, function(label, exposure) {
  fit_svy_one(
    design_main, "pd_main_num", exposure, main_covariates,
    "Model 3: primary corrected", label, analysis = "mixture_proxy"
  )
}) %>%
  mutate(
    fdr_p_value = safe_q(p_value),
    OR_95CI = fmt_ci(effect, effect_low, effect_high),
    p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value)
  )
write_table(mixture_models, "Table17_mixture_proxy_models.csv")

multi_labels <- setNames(unname(pah_labels[pah_vars]), paste0("log2_", pah_vars))
multi_pollutant <- fit_svy_multi(
  design_main, "pd_main_num", paste0("log2_", pah_vars), main_covariates,
  "All five PAHs mutually adjusted", multi_labels, analysis = "multi_pollutant"
) %>%
  mutate(
    fdr_p_value = safe_q(p_value),
    OR_95CI = fmt_ci(effect, effect_low, effect_high),
    p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value)
  )
write_table(multi_pollutant, "Table18_multi_pollutant_model.csv")

vif_from_correlation <- diag(solve(weighted_cor))
vif_table <- tibble(
  exposure = pah_vars,
  exposure_label = unname(pah_labels[pah_vars]),
  exposure_label_cn = unname(pah_labels_cn[pah_vars]),
  correlation_based_VIF = as.numeric(vif_from_correlation)
)
write_table(vif_table, "Table19_exposure_correlation_VIF.csv")

log_msg("Primary and mixture models complete")

# -----------------------------------------------------------------------------
# Quartile, spline, and prespecified sensitivity analyses
# -----------------------------------------------------------------------------

fit_quartile_model <- function(design, v) {
  qvar <- paste0(v, "_quartile")
  qscore <- paste0(v, "_qscore")
  vars <- unique(c("pd_main_num", qvar, qscore, main_covariates))
  des <- subset_complete_design(design, vars)
  des$variables[[qvar]] <- relevel(factor(des$variables[[qvar]]), ref = "Q1")
  formula_text <- paste("pd_main_num ~", paste(c(qvar, main_covariates), collapse = " + "))
  captured <- capture_warning(survey::svyglm(as.formula(formula_text), design = des, family = quasibinomial()))
  fit <- captured$value
  if (inherits(fit, "error")) {
    comparisons <- tibble(
      exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
      quartile = c("Q2", "Q3", "Q4"), n = nrow(des$variables),
      cases = sum(des$variables$pd_main_num), design_df = degf(des),
      beta = NA_real_, se = NA_real_, effect = NA_real_, effect_low = NA_real_, effect_high = NA_real_,
      p_value = NA_real_, warning = conditionMessage(fit)
    )
  } else {
    coef_table <- summary(fit)$coefficients
    p_col <- grep("^Pr\\(", colnames(coef_table), value = TRUE)[1]
    design_df <- max(1, degf(des))
    tcrit <- qt(0.975, design_df)
    comparisons <- map_dfr(c("Q2", "Q3", "Q4"), function(q) {
      term <- paste0(qvar, q)
      if (!term %in% rownames(coef_table)) {
        return(tibble(
          exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
          quartile = q, n = nrow(des$variables), cases = sum(des$variables$pd_main_num),
          design_df = design_df, beta = NA_real_, se = NA_real_, effect = NA_real_,
          effect_low = NA_real_, effect_high = NA_real_, p_value = NA_real_, warning = paste0("Missing term: ", term)
        ))
      }
      beta <- coef_table[term, "Estimate"]
      se <- coef_table[term, "Std. Error"]
      tibble(
        exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
        quartile = q, n = nrow(des$variables), cases = sum(des$variables$pd_main_num),
        design_df = design_df, beta = beta, se = se,
        effect = exp(beta), effect_low = exp(beta - tcrit * se), effect_high = exp(beta + tcrit * se),
        p_value = coef_table[term, p_col], warning = captured$warning
      )
    })
  }

  counts <- des$variables %>%
    as_tibble() %>%
    group_by(.data[[qvar]]) %>%
    summarise(quartile_n = n(), quartile_cases = sum(pd_main_num), .groups = "drop") %>%
    rename(quartile = all_of(qvar)) %>%
    mutate(quartile = as.character(quartile))
  comparisons <- left_join(comparisons, counts, by = "quartile")

  trend <- fit_svy_one(
    des, "pd_main_num", qscore, main_covariates,
    "Ordinal quartile trend", pah_labels[[v]], analysis = "quartile_trend"
  ) %>%
    mutate(exposure_base = v)
  list(comparisons = comparisons, trend = trend)
}

log_msg("Fitting weighted-quartile models and ordinal trend tests")
quartile_objects <- map(pah_vars, ~fit_quartile_model(design_main, .x))
quartile_models <- map_dfr(quartile_objects, "comparisons") %>%
  mutate(
    fdr_p_value = safe_q(p_value),
    OR_95CI = fmt_ci(effect, effect_low, effect_high),
    p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value)
  )
quartile_trends <- map_dfr(quartile_objects, "trend") %>%
  mutate(
    fdr_p_value = safe_q(p_value),
    OR_95CI = fmt_ci(effect, effect_low, effect_high),
    p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value)
  )
write_table(quartile_models, "Table20_weighted_quartile_models.csv")
write_table(quartile_trends, "Table21_weighted_quartile_trends.csv")

make_typical_newdata <- function(design, exposure, grid) {
  vars <- design$variables
  tibble(
    RIDAGEYR = weighted_mean(vars$RIDAGEYR, weights(design, "sampling")),
    sex = factor("Female", levels = levels(vars$sex)),
    race = factor("Non-Hispanic White", levels = levels(vars$race)),
    education = factor("College graduate or above", levels = levels(vars$education)),
    smoking_status = factor("Never", levels = levels(vars$smoking_status)),
    BMXBMI = weighted_mean(vars$BMXBMI, weights(design, "sampling")),
    log2_urine_creatinine = weighted_mean(vars$log2_urine_creatinine, weights(design, "sampling")),
    cycle = factor("2005-2006", levels = levels(vars$cycle))
  ) %>%
    slice(rep(1, length(grid))) %>%
    mutate(!!exposure := grid)
}

fit_spline_model <- function(design, v) {
  exposure <- paste0("log2_", v)
  vars <- unique(c("pd_main_num", exposure, main_covariates))
  des <- subset_complete_design(design, vars)
  formula_text <- paste0(
    "pd_main_num ~ splines::ns(", exposure, ", df=3) + ",
    paste(main_covariates, collapse = " + ")
  )
  captured <- capture_warning(survey::svyglm(as.formula(formula_text), design = des, family = quasibinomial()))
  fit <- captured$value
  if (inherits(fit, "error")) {
    summary_row <- tibble(
      exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
      n = nrow(des$variables), cases = sum(des$variables$pd_main_num), design_df = degf(des),
      p_overall = NA_real_, warning = conditionMessage(fit)
    )
    return(list(summary = summary_row, curve = tibble()))
  }
  p_overall <- tryCatch(
    survey::regTermTest(
      fit, as.formula(paste0("~splines::ns(", exposure, ", df=3)")), method = "Wald"
    )$p,
    error = function(e) NA_real_
  )
  p_overall <- as.numeric(p_overall)[1]
  w <- weights(des, "sampling")
  range_q <- weighted_quantile(des$variables[[exposure]], w, c(0.05, 0.95))
  reference <- weighted_quantile(des$variables[[exposure]], w, 0.50)
  grid <- seq(range_q[1], range_q[2], length.out = 80)
  newdata <- make_typical_newdata(des, exposure, grid)
  refdata <- make_typical_newdata(des, exposure, reference)
  terms_obj <- delete.response(terms(fit))
  x_grid <- model.matrix(terms_obj, newdata)
  x_ref <- model.matrix(terms_obj, refdata)
  coef_names <- names(coef(fit))
  align_matrix <- function(x) {
    missing <- setdiff(coef_names, colnames(x))
    if (length(missing)) {
      x <- cbind(x, matrix(0, nrow = nrow(x), ncol = length(missing), dimnames = list(NULL, missing)))
    }
    x[, coef_names, drop = FALSE]
  }
  x_grid <- align_matrix(x_grid)
  x_ref <- align_matrix(x_ref)
  contrast <- sweep(x_grid, 2, x_ref[1, ], "-")
  beta <- coef(fit)
  vc <- vcov(fit)
  estimate <- as.numeric(contrast %*% beta)
  variance <- rowSums((contrast %*% vc) * contrast)
  se <- sqrt(pmax(variance, 0))
  tcrit <- qt(0.975, max(1, degf(des)))
  curve <- tibble(
    exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
    log2_value = grid, raw_value = 2^grid, reference_log2 = reference,
    reference_raw = 2^reference, OR = exp(estimate),
    CI_low = exp(estimate - tcrit * se), CI_high = exp(estimate + tcrit * se)
  )
  summary_row <- tibble(
    exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
    n = nrow(des$variables), cases = sum(des$variables$pd_main_num), design_df = degf(des),
    p_overall = p_overall, warning = captured$warning
  )
  list(summary = summary_row, curve = curve)
}

log_msg("Fitting natural-spline dose-response models")
spline_objects <- map(pah_vars, ~fit_spline_model(design_main, .x))
spline_summary <- map_dfr(spline_objects, "summary") %>%
  mutate(fdr_overall = safe_q(p_overall), p_show = fmt_p(p_overall), fdr_show = fmt_p(fdr_overall))
spline_curves <- map_dfr(spline_objects, "curve")
write_table(spline_summary, "Table22_natural_spline_tests.csv")
write_table(spline_curves, "Table23_natural_spline_curves.csv")

log_msg("Fitting outcome-definition sensitivity models")
outcome_definitions <- c(
  pd_main_num = "Main any drug/ingredient level-2 category",
  pd_drug_level2_num = "Drug-level level-2 category only",
  pd_dopaminergic_num = "Dopaminergic level-3 category only"
)
outcome_sensitivity <- imap_dfr(outcome_definitions, function(outcome_label, outcome) {
  map_dfr(pah_vars, function(v) {
    fit_svy_one(
      design_main, outcome, paste0("log2_", v), main_covariates,
      "Model 3: primary corrected", pah_labels[[v]], analysis = "outcome_definition"
    ) %>% mutate(outcome_label = outcome_label)
  })
}) %>%
  group_by(outcome) %>%
  mutate(fdr_p_value = safe_q(p_value)) %>%
  ungroup() %>%
  mutate(OR_95CI = fmt_ci(effect, effect_low, effect_high), p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value))
write_table(outcome_sensitivity, "Table24_PD_definition_sensitivity.csv")

fit_subset_family <- function(design, subset_name, subset_keep, covariates = main_covariates) {
  des <- design[subset_keep, ]
  map_dfr(pah_vars, function(v) {
    fit_svy_one(
      des, "pd_main_num", paste0("log2_", v), covariates,
      subset_name, pah_labels[[v]], analysis = "population_sensitivity"
    )
  }) %>%
    mutate(subset = subset_name, fdr_p_value = safe_q(p_value),
           OR_95CI = fmt_ci(effect, effect_low, effect_high),
           p_show = fmt_p(p_value), fdr_show = fmt_p(fdr_p_value))
}

log_msg("Fitting population and period sensitivity models")
main_vars <- design_main$variables
population_sensitivity <- bind_rows(
  fit_subset_family(design_main, "Age >=50 years", main_vars$RIDAGEYR >= 50),
  fit_subset_family(
    design_main, "Never smokers", main_vars$smoking_status == "Never",
    setdiff(main_covariates, "smoking_status")
  ),
  fit_subset_family(
    design_all, "Strict smoking coding",
    design_all$variables$analytic_strict_smoking,
    c("RIDAGEYR", "sex", "race", "education", "smoking_status_strict", "BMXBMI", "log2_urine_creatinine", "cycle")
  )
)
write_table(population_sensitivity, "Table25_population_sensitivity.csv")

era_sensitivity <- map_dfr(levels(main_vars$era), function(era_name) {
  fit_subset_family(design_main, paste0("Era: ", era_name), main_vars$era == era_name)
})
write_table(era_sensitivity, "Table26_era_sensitivity.csv")

leave_one_cycle_out <- map_dfr(levels(main_vars$cycle), function(cycle_name) {
  fit_subset_family(
    design_main, paste0("Exclude ", cycle_name),
    as.character(main_vars$cycle) != cycle_name
  ) %>% mutate(excluded_cycle = cycle_name)
})
write_table(leave_one_cycle_out, "Table27_leave_one_cycle_out.csv")

alcohol_income_sensitivity <- single_pah_models %>%
  filter(model %in% c("Model 3: primary corrected", "Model 4: + harmonized alcohol", "Model 5: + income-to-poverty ratio"))
write_table(alcohol_income_sensitivity, "Table28_alcohol_income_model_comparison.csv")

log_msg("All regression and sensitivity analyses complete")

# -----------------------------------------------------------------------------
# Additional cycle summaries and publication figures
# -----------------------------------------------------------------------------

log_msg("Computing cycle-specific weighted summaries")
cycle_weighted_summary <- map_dfr(levels(design_main$variables$cycle), function(cycle_name) {
  map_dfr(levels(design_main$variables$pd_main_label), function(group) {
    des <- subset(design_main, cycle == cycle_name & pd_main_label == group)
    map_dfr(pah_vars, function(v) {
      mean_se <- get_svy_mean(des, paste0("log2_", v))
      df <- max(1, degf(des))
      tcrit <- qt(0.975, df)
      tibble(
        cycle = cycle_name, group = group,
        exposure = v, exposure_label = pah_labels[[v]], exposure_label_cn = pah_labels_cn[[v]],
        n = nrow(des$variables), cases = sum(des$variables$pd_main_num), design_df = df,
        geometric_mean = 2^mean_se["estimate"],
        geometric_mean_low = 2^(mean_se["estimate"] - tcrit * mean_se["se"]),
        geometric_mean_high = 2^(mean_se["estimate"] + tcrit * mean_se["se"])
      )
    })
  })
})
write_table(cycle_weighted_summary, "Table29_cycle_weighted_PAH_geometric_means.csv")

cycle_pd_distribution <- map_dfr(levels(design_main$variables$cycle), function(cycle_name) {
  des <- subset(design_main, cycle == cycle_name)
  des$variables$.pd_indicator <- as.numeric(des$variables$pd_main_num == 1)
  estimate <- survey::svymean(~.pd_indicator, des)
  tibble(
    cycle = cycle_name, n = nrow(des$variables), cases = sum(des$variables$pd_main_num),
    weighted_percent = 100 * unname(coef(estimate)[1]),
    se_percent = 100 * unname(SE(estimate)[1]), design_df = degf(des)
  )
})
write_table(cycle_pd_distribution, "Table30_cycle_weighted_PD_proxy_distribution.csv")

LINE_05PT <- 0.5 / 2.83465
COL_BLUE <- "#6A9FD1"
COL_BLUE_DARK <- "#356F9F"
COL_BLUE_LIGHT <- "#B6D4EC"
COL_PINK <- "#DF8EA6"
COL_PINK_DARK <- "#B84F6D"
COL_PINK_LIGHT <- "#EFC1CE"
COL_NEUTRAL <- "#666666"

theme_pub <- function(base_size = 9) {
  theme_bw(base_size = base_size, base_family = "Times New Roman") +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = LINE_05PT),
      axis.line = element_blank(),
      axis.ticks = element_line(color = "black", linewidth = LINE_05PT),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      strip.background = element_rect(fill = "white", color = "black", linewidth = LINE_05PT),
      strip.text = element_text(color = "black", face = "bold"),
      legend.title = element_blank(),
      legend.key = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E6E6E6", linewidth = LINE_05PT),
      plot.margin = margin(5, 6, 5, 6)
    )
}

save_plot <- function(plot, filename, width, height) {
  png_path <- file.path(FIGURE_DIR, paste0(filename, ".png"))
  tif_path <- file.path(FIGURE_DIR, paste0(filename, ".tiff"))
  pdf_path <- file.path(FIGURE_DIR, paste0(filename, ".pdf"))
  ggsave(png_path, plot, width = width, height = height, units = "in",
         dpi = 400, device = ragg::agg_png, background = "white", limitsize = FALSE)
  ggsave(tif_path, plot, width = width, height = height, units = "in",
         dpi = 600, device = ragg::agg_tiff, compression = "lzw", background = "white", limitsize = FALSE)
  ggsave(pdf_path, plot, width = width, height = height, units = "in",
         device = grDevices::cairo_pdf, family = "Times New Roman", limitsize = FALSE)
}

flow_plot_data <- sample_flow %>%
  filter(layer != "All DEMO participants" | step == min(step)) %>%
  mutate(
    layer_short = c(
      "Seven-cycle DEMO", "Age >=20", "Positive PAH weight",
      "Adult PAH domain", "Reliable prescription", "Five PAHs complete",
      "Urine creatinine complete", "Covariates complete", "Primary analytic domain"
    )[match(layer, pre_score_audit$condition)],
    layer_short = factor(layer_short, levels = rev(layer_short)),
    fill_group = rep(c("Blue", "Pink"), length.out = n())
  )

p_flow <- ggplot(flow_plot_data, aes(x = n, y = layer_short, fill = fill_group)) +
  geom_col(width = 0.66, color = "black", linewidth = LINE_05PT) +
  geom_text(aes(label = paste0("N=", comma(n), "; cases=", pd_main_cases)),
            hjust = -0.03, size = 2.7, family = "Times New Roman") +
  scale_fill_manual(values = c(Blue = COL_BLUE_LIGHT, Pink = COL_PINK_LIGHT), guide = "none") +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.23))) +
  labs(x = "Unweighted participants", y = NULL) + theme_pub()

p_cycle <- ggplot(cycle_audit, aes(x = cycle, y = analytic_main_n, fill = cycle_suffix)) +
  geom_col(color = "black", linewidth = LINE_05PT, width = 0.72) +
  geom_text(aes(label = paste0("N=", comma(analytic_main_n), "\nCases=", main_proxy_cases)),
            vjust = -0.15, size = 2.5, family = "Times New Roman") +
  scale_fill_manual(values = rep(c(COL_BLUE, COL_PINK), length.out = nrow(cycle_audit)), guide = "none") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.17))) +
  labs(x = NULL, y = "Primary analytic N") +
  theme_pub() + theme(axis.text.x = element_text(angle = 35, hjust = 1))

p_pd <- ggplot(pd_distribution, aes(x = group, y = weighted_percent, fill = group)) +
  geom_col(width = 0.62, color = "black", linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%.3f%%", weighted_percent)), vjust = -0.25,
            size = 3, family = "Times New Roman") +
  scale_fill_manual(values = c("Non-PD" = COL_BLUE, "PD proxy" = COL_PINK), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Survey-weighted percent") + theme_pub()

fig1 <- (p_flow | (p_cycle / p_pd)) + plot_annotation(tag_levels = "A")
save_plot(fig1, "Figure01_corrected_sample_design", 13, 8.5)

analytic_plot <- dat %>%
  filter(analytic_main) %>%
  select(pd_main_label, all_of(log_pah_vars)) %>%
  pivot_longer(all_of(log_pah_vars), names_to = "exposure", values_to = "log2_value") %>%
  mutate(
    exposure = str_remove(exposure, "^log2_"),
    exposure_label = factor(pah_labels[exposure], levels = unname(pah_labels[pah_vars]))
  )

p_box <- ggplot(analytic_plot, aes(x = pd_main_label, y = log2_value, fill = pd_main_label)) +
  geom_boxplot(outlier.alpha = 0.12, outlier.size = 0.35, linewidth = LINE_05PT, width = 0.62) +
  facet_wrap(~exposure_label, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c("Non-PD" = COL_BLUE, "PD proxy" = COL_PINK), guide = "none") +
  labs(x = NULL, y = "log2 concentration") + theme_pub()

p_gm <- ggplot(exposure_by_pd, aes(x = geometric_mean, y = exposure_label, color = group)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = geometric_mean_low, xmax = geometric_mean_high),
                 height = 0.13, linewidth = LINE_05PT, position = position_dodge(width = 0.45)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.45)) +
  scale_x_log10(labels = label_number()) +
  scale_color_manual(values = c("Non-PD" = COL_BLUE_DARK, "PD proxy" = COL_PINK_DARK)) +
  labs(x = "Survey-weighted geometric mean (ng/L)", y = NULL, color = NULL) + theme_pub()

p_lod <- ggplot(lod_detection, aes(x = weighted_detected_percent, y = exposure_label, fill = exposure)) +
  geom_col(color = "black", linewidth = LINE_05PT, width = 0.62) +
  geom_text(aes(label = sprintf("%.1f%%", weighted_detected_percent)), hjust = 1.1,
            color = "black", size = 2.8, family = "Times New Roman") +
  scale_fill_manual(values = rep(c(COL_BLUE, COL_PINK), length.out = nrow(lod_detection)), guide = "none") +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(x = "Survey-weighted detection percent", y = NULL) + theme_pub()

fig2 <- (p_box | (p_gm / p_lod)) + plot_annotation(tag_levels = "A")
save_plot(fig2, "Figure02_exposure_distribution_detection", 13, 9)

cor_long <- correlation_table %>%
  pivot_longer(-exposure_row, names_to = "exposure_col", values_to = "correlation") %>%
  mutate(
    correlation = pmin(1, pmax(0, correlation)),
    row_label = factor(pah_labels[exposure_row], levels = rev(unname(pah_labels[pah_vars]))),
    col_label = factor(pah_labels[exposure_col], levels = unname(pah_labels[pah_vars]))
  )

p_cor <- ggplot(cor_long, aes(x = col_label, y = row_label, fill = correlation)) +
  geom_tile(color = "white", linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%.2f", correlation)), size = 3, family = "Times New Roman") +
  scale_fill_gradient2(low = COL_BLUE, mid = "white", high = COL_PINK, midpoint = 0.7, limits = c(0, 1)) +
  coord_equal() + labs(x = NULL, y = NULL, fill = "Correlation") +
  theme_pub() + theme(axis.text.x = element_text(angle = 40, hjust = 1))

p_load <- ggplot(pca_loadings, aes(x = PC1_loading, y = reorder(exposure_label, PC1_loading), fill = exposure)) +
  geom_col(color = "black", linewidth = LINE_05PT, width = 0.62) +
  geom_text(aes(label = sprintf("%.3f", PC1_loading)), hjust = -0.15,
            size = 2.8, family = "Times New Roman") +
  scale_fill_manual(values = rep(c(COL_PINK, COL_BLUE), length.out = nrow(pca_loadings)), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = paste0("PC1 loading (variance explained ", percent(pca_loadings$variance_explained_PC1[1], accuracy = 0.1), ")"), y = NULL) +
  theme_pub()

p_score <- dat %>%
  filter(analytic_main) %>%
  ggplot(aes(x = pah_pc1, y = pah_quantile_sum_sd, color = pd_main_label)) +
  geom_point(alpha = 0.28, size = 0.65) +
  geom_smooth(method = "lm", se = FALSE, linewidth = LINE_05PT) +
  scale_color_manual(values = c("Non-PD" = COL_BLUE_DARK, "PD proxy" = COL_PINK_DARK)) +
  labs(x = "Weighted PC1 score (SD)", y = "Quantile-sum score (SD)", color = NULL) + theme_pub()

fig3 <- (p_cor | p_load | p_score) + plot_annotation(tag_levels = "A")
save_plot(fig3, "Figure03_exposure_correlation_PCA", 15, 5.2)

model_order <- names(model_sets)
trajectory_data <- single_pah_models %>%
  mutate(
    model = factor(model, levels = model_order),
    exposure_label = factor(exposure_label, levels = rev(unname(pah_labels[pah_vars])))
  )

p_trajectory <- ggplot(trajectory_data, aes(x = model, y = effect, group = exposure_label, color = exposure_label)) +
  geom_hline(yintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_line(linewidth = LINE_05PT) +
  geom_point(size = 1.8) +
  scale_color_manual(values = c(COL_BLUE_DARK, COL_PINK_DARK, "#8B6FB3", "#5BA38B", "#D08A4E")) +
  labs(x = NULL, y = "Odds ratio per doubling", color = NULL) +
  theme_pub() + theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "bottom")

p_primary <- ggplot(primary_model, aes(x = effect, y = reorder(exposure_label, effect))) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.12, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(aes(fill = fdr_p_value < 0.05), shape = 21, size = 2.8, color = COL_PINK_DARK) +
  geom_text(aes(label = paste0(OR_95CI, "; q=", fdr_show)), x = Inf, hjust = 1.02,
            size = 2.6, family = "Times New Roman") +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = "white"), guide = "none") +
  scale_x_log10(expand = expansion(mult = c(0.1, 0.55))) +
  labs(x = "Survey-weighted odds ratio per doubling", y = NULL) + theme_pub()

p_q <- primary_model %>%
  mutate(neglog10q = -log10(pmax(fdr_p_value, .Machine$double.xmin))) %>%
  ggplot(aes(x = neglog10q, y = reorder(exposure_label, neglog10q), fill = fdr_p_value < 0.05)) +
  geom_col(color = "black", linewidth = LINE_05PT, width = 0.62) +
  geom_vline(xintercept = -log10(0.05), linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = COL_BLUE_LIGHT), guide = "none") +
  labs(x = expression(-log[10](FDR~q)), y = NULL) + theme_pub()

fig4 <- (p_trajectory / (p_primary | p_q)) + plot_annotation(tag_levels = "A")
save_plot(fig4, "Figure04_primary_regression", 13, 9)

quartile_plot_data <- quartile_models %>%
  mutate(
    quartile = factor(quartile, levels = c("Q2", "Q3", "Q4")),
    exposure_label = factor(exposure_label, levels = rev(unname(pah_labels[pah_vars])))
  )

p_quartile <- ggplot(quartile_plot_data, aes(x = effect, y = exposure_label, color = quartile)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.1,
                 position = position_dodge(width = 0.5), linewidth = LINE_05PT) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +
  scale_x_log10() +
  scale_color_manual(values = c(Q2 = COL_BLUE_DARK, Q3 = "#8B6FB3", Q4 = COL_PINK_DARK)) +
  labs(x = "Odds ratio versus Q1", y = NULL, color = NULL) + theme_pub()

p_qcases <- ggplot(quartile_plot_data, aes(x = quartile, y = quartile_cases, group = exposure_label, color = exposure_label)) +
  geom_line(linewidth = LINE_05PT) + geom_point(size = 1.8) +
  scale_color_manual(values = c(COL_BLUE_DARK, COL_PINK_DARK, "#8B6FB3", "#5BA38B", "#D08A4E")) +
  labs(x = "Weighted exposure quartile", y = "Unweighted PD proxy cases", color = NULL) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_pub() + theme(legend.position = "bottom", legend.text = element_text(size = 7.5))

p_qtrend <- quartile_trends %>%
  mutate(neglog10q = -log10(pmax(fdr_p_value, .Machine$double.xmin))) %>%
  ggplot(aes(x = neglog10q, y = reorder(exposure_label, neglog10q), fill = fdr_p_value < 0.05)) +
  geom_col(color = "black", linewidth = LINE_05PT, width = 0.62) +
  geom_vline(xintercept = -log10(0.05), linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = COL_BLUE_LIGHT), guide = "none") +
  labs(x = expression(-log[10](FDR~q)~"for trend"), y = NULL) + theme_pub()

fig5 <- (p_quartile | (p_qcases / p_qtrend)) + plot_annotation(tag_levels = "A")
save_plot(fig5, "Figure05_quartile_models", 13, 8)

p_spline <- ggplot(spline_curves, aes(x = raw_value, y = OR)) +
  geom_ribbon(aes(ymin = CI_low, ymax = CI_high), fill = COL_BLUE_LIGHT, alpha = 0.65) +
  geom_line(color = COL_PINK_DARK, linewidth = LINE_05PT) +
  geom_hline(yintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  facet_wrap(~exposure_label, scales = "free_x", ncol = 3) +
  scale_x_log10(labels = label_number()) +
  labs(x = "Urinary PAH concentration (ng/L; log scale)", y = "Odds ratio versus weighted median") +
  theme_pub()
save_plot(p_spline, "Figure06_natural_spline_dose_response", 13, 8)

p_mix <- ggplot(mixture_models, aes(x = effect, y = reorder(exposure_label, effect))) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.12, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(shape = 21, fill = COL_PINK, color = COL_PINK_DARK, size = 2.6) +
  geom_text(aes(label = paste0(OR_95CI, "; q=", fdr_show)), x = Inf, hjust = 1.02,
            size = 2.5, family = "Times New Roman") +
  scale_x_log10(expand = expansion(mult = c(0.12, 0.65))) +
  labs(x = "Survey-weighted odds ratio", y = NULL) + theme_pub()

p_multi <- ggplot(multi_pollutant, aes(x = effect, y = reorder(exposure_label, effect))) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.12, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(aes(fill = fdr_p_value < 0.05), shape = 21, color = COL_PINK_DARK, size = 2.6) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = "white"), guide = "none") +
  scale_x_log10() + labs(x = "Mutually adjusted odds ratio", y = NULL) + theme_pub()

p_vif <- ggplot(vif_table, aes(x = correlation_based_VIF, y = reorder(exposure_label, correlation_based_VIF), fill = correlation_based_VIF >= 10)) +
  geom_col(color = "black", linewidth = LINE_05PT, width = 0.62) +
  geom_vline(xintercept = 10, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = COL_BLUE_LIGHT), guide = "none") +
  labs(x = "Correlation-based VIF", y = NULL) + theme_pub()

fig7 <- (p_mix | p_multi | p_vif) + plot_annotation(tag_levels = "A")
save_plot(fig7, "Figure07_mixture_multipollutant", 15, 5.7)

creat_plot <- creatinine_ratio_models %>%
  transmute(analysis_label = "Creatinine-ratio exposure", exposure_label, effect, effect_low, effect_high, fdr_p_value)
outcome_plot <- outcome_sensitivity %>%
  transmute(analysis_label = outcome_label, exposure_label, effect, effect_low, effect_high, fdr_p_value)
sens_plot_data <- bind_rows(creat_plot, outcome_plot) %>%
  mutate(analysis_label = factor(analysis_label, levels = unique(analysis_label)))

p_outcome <- ggplot(sens_plot_data, aes(x = effect, y = exposure_label, color = analysis_label)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.08,
                 position = position_dodge(width = 0.65), linewidth = LINE_05PT) +
  geom_point(position = position_dodge(width = 0.65), size = 1.7) +
  scale_x_log10() +
  scale_color_manual(values = c(COL_BLUE_DARK, COL_PINK_DARK, "#8B6FB3", "#5BA38B")) +
  labs(x = "Odds ratio per doubling", y = NULL, color = NULL) +
  theme_pub() + theme(legend.position = "bottom")

outcome_q <- sens_plot_data %>%
  mutate(neglog10q = -log10(pmax(fdr_p_value, .Machine$double.xmin))) %>%
  ggplot(aes(x = neglog10q, y = exposure_label, fill = analysis_label)) +
  geom_col(position = "dodge", color = "black", linewidth = LINE_05PT) +
  geom_vline(xintercept = -log10(0.05), linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  scale_fill_manual(values = c(COL_BLUE, COL_PINK, "#B7A4D7", "#8CCAB7")) +
  labs(x = expression(-log[10](FDR~q)), y = NULL, fill = NULL) +
  theme_pub() + theme(legend.position = "bottom")

fig8 <- (p_outcome / outcome_q) + plot_annotation(tag_levels = "A")
save_plot(fig8, "Figure08_outcome_creatinine_sensitivity", 13, 9)

population_plot_data <- bind_rows(population_sensitivity, era_sensitivity) %>%
  mutate(subset = factor(subset, levels = unique(subset)))

p_population <- ggplot(population_plot_data, aes(x = effect, y = exposure_label, color = subset)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.06,
                 position = position_dodge(width = 0.72), linewidth = LINE_05PT) +
  geom_point(position = position_dodge(width = 0.72), size = 1.5) +
  scale_x_log10() +
  scale_color_manual(values = c(COL_BLUE_DARK, COL_PINK_DARK, "#8B6FB3", "#5BA38B", "#D08A4E", "#6A9FB5")) +
  labs(x = "Odds ratio per doubling", y = NULL, color = NULL) +
  theme_pub() + theme(legend.position = "bottom")
save_plot(p_population, "Figure09_population_period_sensitivity", 13, 7.5)

loo_plot_data <- leave_one_cycle_out %>%
  mutate(
    excluded_cycle = factor(excluded_cycle, levels = levels(main_vars$cycle)),
    exposure_label = factor(exposure_label, levels = rev(unname(pah_labels[pah_vars]))),
    logOR = log(effect)
  )

p_loo_heat <- ggplot(loo_plot_data, aes(x = excluded_cycle, y = exposure_label, fill = logOR)) +
  geom_tile(color = "white", linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%.2f", effect)), size = 2.7, family = "Times New Roman") +
  scale_fill_gradient2(low = COL_BLUE, mid = "white", high = COL_PINK, midpoint = 0) +
  labs(x = "Excluded cycle", y = NULL, fill = "log(OR)") +
  theme_pub() + theme(axis.text.x = element_text(angle = 35, hjust = 1))

p_loo_naph <- loo_plot_data %>%
  filter(exposure == "log2_URXP01") %>%
  ggplot(aes(x = effect, y = excluded_cycle)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.12,
                 color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(aes(fill = fdr_p_value < 0.05), shape = 21, color = COL_PINK_DARK, size = 2.5) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = "white"), guide = "none") +
  scale_x_log10() + labs(x = "1-hydroxynaphthalene OR per doubling", y = "Excluded cycle") + theme_pub()

fig10 <- (p_loo_heat | p_loo_naph) + plot_annotation(tag_levels = "A")
save_plot(fig10, "Figure10_leave_one_cycle_out", 14, 6.2)

p_cycle_gm <- ggplot(cycle_weighted_summary, aes(x = cycle, y = geometric_mean, color = group, group = group)) +
  geom_errorbar(aes(ymin = geometric_mean_low, ymax = geometric_mean_high), width = 0.12, linewidth = LINE_05PT) +
  geom_line(linewidth = LINE_05PT) + geom_point(size = 1.7) +
  facet_wrap(~exposure_label, scales = "free_y", ncol = 3) +
  scale_y_log10(labels = label_number()) +
  scale_color_manual(values = c("Non-PD" = COL_BLUE_DARK, "PD proxy" = COL_PINK_DARK)) +
  labs(x = NULL, y = "Survey-weighted geometric mean (ng/L)", color = NULL) +
  theme_pub() + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")

p_cycle_pd <- ggplot(cycle_pd_distribution, aes(x = cycle, y = weighted_percent, group = 1)) +
  geom_ribbon(aes(ymin = pmax(0, weighted_percent - 1.96 * se_percent),
                  ymax = weighted_percent + 1.96 * se_percent),
              fill = COL_BLUE_LIGHT, alpha = 0.65) +
  geom_line(color = COL_PINK_DARK, linewidth = LINE_05PT) +
  geom_point(color = COL_PINK_DARK, size = 1.8) +
  labs(x = NULL, y = "Weighted PD proxy percent") +
  theme_pub() + theme(axis.text.x = element_text(angle = 35, hjust = 1))

fig11 <- (p_cycle_gm / p_cycle_pd) + plot_annotation(tag_levels = "A")
save_plot(fig11, "Figure11_cycle_specific_descriptives", 13, 10)

primary_for_summary <- primary_model %>%
  select(exposure_label, effect, effect_low, effect_high, fdr_p_value)
p_summary_forest <- ggplot(primary_for_summary, aes(x = effect, y = reorder(exposure_label, effect))) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.12, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(aes(fill = fdr_p_value < 0.05), shape = 21, color = COL_PINK_DARK, size = 2.7) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = "white"), guide = "none") +
  scale_x_log10() + labs(x = "Primary survey-weighted OR", y = NULL) + theme_pub()

fig12 <- ((p_flow | p_cor) / (p_summary_forest | p_loo_naph)) + plot_annotation(tag_levels = "A")
save_plot(fig12, "Figure12_integrated_summary", 13, 9)

log_msg("All publication figures saved")

# -----------------------------------------------------------------------------
# Audit outputs, session information, and manifest
# -----------------------------------------------------------------------------

warning_audit <- bind_rows(
  single_pah_models %>% select(analysis, model, outcome, exposure, n, cases, warning),
  creatinine_ratio_models %>% select(analysis, model, outcome, exposure, n, cases, warning),
  mixture_models %>% select(analysis, model, outcome, exposure, n, cases, warning),
  multi_pollutant %>% select(analysis, model, outcome, exposure, n, cases, warning),
  outcome_sensitivity %>% select(analysis, model, outcome, exposure, n, cases, warning),
  population_sensitivity %>% select(analysis, model, outcome, exposure, n, cases, warning),
  era_sensitivity %>% select(analysis, model, outcome, exposure, n, cases, warning),
  leave_one_cycle_out %>% select(analysis, model, outcome, exposure, n, cases, warning)
) %>%
  filter(!is.na(warning) & warning != "")
write_table(warning_audit, "TableS02_model_warning_audit.csv")

writeLines(capture.output(sessionInfo()), file.path(AUDIT_DIR, "R_sessionInfo.txt"), useBytes = TRUE)

critical_summary <- list(
  created = as.character(Sys.time()),
  analytic_n = sum(dat$analytic_main),
  main_proxy_cases = sum(dat$pd_main_num[dat$analytic_main]),
  cycles = levels(droplevels(dat$cycle[dat$analytic_main])),
  weight_mapping = list(D_F = "WTSB2YR/7", G_J = "WTSA2YR/7"),
  creatinine_mapping = list(D_H = "PAH.URXUCR", I_J = "ALB_CR.URXUCR"),
  psu_definition = "interaction(cycle, SDMVSTRA, SDMVPSU)",
  strata_definition = "interaction(cycle, SDMVSTRA)",
  design_df = survey::degf(design_main),
  primary_results = primary_model %>%
    select(exposure_label, exposure_label_cn, effect, effect_low, effect_high, p_value, fdr_p_value) %>%
    as.data.frame(),
  mixture_results = mixture_models %>%
    select(exposure_label, effect, effect_low, effect_high, p_value, fdr_p_value) %>%
    as.data.frame(),
  warning_rows = nrow(warning_audit),
  ethics_note = paste(
    "The outcome is an antiparkinson medication-category prescription proxy, not clinical PD diagnosis.",
    "The target frame 81,026 is not the regression denominator.",
    "Cross-sectional associations do not establish causality."
  )
)
write_json(critical_summary, file.path(AUDIT_DIR, "critical_results_summary.json"),
           pretty = TRUE, auto_unbox = TRUE, na = "null")

manifest <- list(
  created = as.character(Sys.time()),
  r_version = R.version.string,
  root = ROOT,
  script = SCRIPT_FILE,
  raw_dir = RAW_DIR,
  supplemental_raw = list.files(SUPP_DIR, full.names = TRUE),
  drug_inventory = DRUG_INVENTORY,
  input_cycles = cycles,
  table_files = list.files(TABLE_DIR, full.names = TRUE),
  figure_files = list.files(FIGURE_DIR, full.names = TRUE),
  data_files = list.files(DATA_DIR, full.names = TRUE),
  audit_files = list.files(AUDIT_DIR, full.names = TRUE),
  analysis_caveats = c(
    "Prescription-category proxy outcome is not a clinical PD diagnosis.",
    "Complete-case domain contains sparse proxy cases relative to model coefficients.",
    "Harmonized alcohol use is a sensitivity covariate because questionnaire wording changed in 2017-2018.",
    "Mixture proxies are survey-compatible dimension-reduction summaries, not WQS/BKMR causal mixture estimates.",
    "All results are cross-sectional associations."
  )
)
write_json(manifest, file.path(AUDIT_DIR, "analysis_manifest.json"),
           pretty = TRUE, auto_unbox = TRUE, na = "null")

log_msg("Corrected seven-cycle R analysis complete")
