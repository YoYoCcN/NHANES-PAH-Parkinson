# Copyright (c) 2026 Cao Zhuohua
# SPDX-License-Identifier: MIT

options(stringsAsFactors = FALSE)
options(warn = 1)
options(survey.lonely.psu = "adjust")
options(encoding = "UTF-8")

.script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) "")
if (is.null(.script_file) || !nzchar(.script_file)) {
  .script_args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(.script_args)) .script_file <- sub("^--file=", "", .script_args[[1]])
}
if (is.null(.script_file) || !nzchar(.script_file)) .script_file <- file.path(getwd(), "R", "05_run_temporal_effect_modification.R")
SCRIPT_FILE <- normalizePath(.script_file, winslash = "/", mustWork = FALSE)
.script_dir <- dirname(SCRIPT_FILE)
source(file.path(.script_dir, "00_config.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(survey)
  library(ggplot2)
  library(scales)
  library(ragg)
  library(jsonlite)
  library(digest)
})

TABLE_DIR <- file.path(table_dir, "temporal_trend")
FIGURE_DIR <- file.path(figure_dir, "temporal_trend")
AUDIT_DIR <- file.path(audit_dir, "temporal_trend")
PROTOCOL_FILE <- file.path(
  AUDIT_DIR, "temporal_effect_modification_protocol_locked.json"
)
SOURCE_DATA <- file.path(derived_dir, "NHANES_2005_2018_corrected_PAH_design_base.csv")
LOG_FILE <- file.path(LOG_DIR, "temporal_effect_modification_analysis.log")
COMPLETE_MARKER <- file.path(AUDIT_DIR, "TEMPORAL_TREND_ANALYSIS_COMPLETE.ok")
LOCK_DIR <- file.path(ROOT, ".temporal_trend_analysis_running")

ensure_runtime_dirs()
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(AUDIT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

if (!dir.create(LOCK_DIR, showWarnings = FALSE)) {
  owner_file <- file.path(LOCK_DIR, "owner.txt")
  owner <- if (file.exists(owner_file)) paste(readLines(owner_file, warn = FALSE), collapse = "; ") else "unknown"
  stop("Temporal analysis lock exists: ", owner)
}
writeLines(
  c(paste0("pid=", Sys.getpid()), paste0("started=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"))),
  file.path(LOCK_DIR, "owner.txt")
)
.lock_guard <- new.env(parent = emptyenv())
.lock_guard$path <- LOCK_DIR
reg.finalizer(.lock_guard, function(e) unlink(e$path, recursive = TRUE, force = TRUE), onexit = TRUE)

if (file.exists(LOG_FILE)) file.remove(LOG_FILE)
if (file.exists(COMPLETE_MARKER)) file.remove(COMPLETE_MARKER)

log_msg <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", paste0(..., collapse = ""))
  cat(line, "\n")
  cat(line, "\n", file = LOG_FILE, append = TRUE)
}

write_table <- function(data, filename) {
  readr::write_csv(data, file.path(TABLE_DIR, filename), na = "")
}

safe_q <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p)
  if (any(ok)) out[ok] <- p.adjust(p[ok], method = "BH")
  out
}

as_flag <- function(x) {
  if (is.logical(x)) return(replace_na(x, FALSE))
  toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES")
}

capture_warning <- function(expr) {
  warning_text <- character()
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(w) {
      warning_text <<- c(warning_text, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warning = paste(unique(warning_text), collapse = "; "))
}

combine_warning <- function(...) {
  text <- unlist(list(...), use.names = FALSE)
  text <- unique(text[!is.na(text) & nzchar(text)])
  paste(text, collapse = "; ")
}

fmt_ci <- function(value, low, high, digits = 3) {
  ifelse(
    is.finite(value) & is.finite(low) & is.finite(high),
    sprintf(paste0("%.", digits, "f (%.", digits, "f-%.", digits, "f)"), value, low, high),
    "NA"
  )
}

fmt_p <- function(value) {
  ifelse(is.na(value), "NA", ifelse(value < 0.001, "<0.001", sprintf("%.3f", value)))
}

weighted_mean_fixed <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

weighted_sd_fixed <- function(x, w) {
  mu <- weighted_mean_fixed(x, w)
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!is.finite(mu) || sum(ok) < 2) return(NA_real_)
  sqrt(sum(w[ok] * (x[ok] - mu)^2) / sum(w[ok]))
}

expected_protocol <- "PAH_PD_temporal_effect_modification_v1.0_20260730"
if (!file.exists(PROTOCOL_FILE)) {
  protocol_template <- list(
    protocol_version = expected_protocol,
    locked_at = as.character(Sys.time()),
    locked_before_temporal_model_fitting = TRUE,
    status = "post_hoc_result_aware_extension_not_preregistered",
    source_data = "results-derived/NHANES_2005_2018_corrected_PAH_design_base.csv",
    source_analysis = c("03_run_primary_analysis.R", "04_run_sparse_event_sensitivity.R"),
    outcome = "antiparkinson medication-category prescription proxy; not a clinically validated Parkinson disease diagnosis",
    calendar_time = list(
      cycle_midpoints = c(2006, 2008, 2010, 2012, 2014, 2016, 2018),
      time_2yr = "(cycle midpoint - 2012) / 2; values -3 to 3",
      effect_modification_function = "one-degree-of-freedom linear exposure-by-time_2yr product"
    ),
    interpretation_limits = c(
      "No causal claim",
      "No claim of clinically diagnosed Parkinson disease",
      "Temporal interaction may reflect prescribing, assay, LOD, cohort-composition, selection, or residual-confounding changes",
      "All temporal analyses are post hoc and result-aware"
    )
  )
  jsonlite::write_json(protocol_template, PROTOCOL_FILE, pretty = TRUE, auto_unbox = TRUE)
}
protocol <- jsonlite::read_json(PROTOCOL_FILE, simplifyVector = TRUE)
if (!identical(protocol$protocol_version, expected_protocol) ||
    !isTRUE(protocol$locked_before_temporal_model_fitting)) {
  stop("Temporal protocol integrity gate failed.")
}
if (!file.exists(SOURCE_DATA)) stop("Source design-base CSV is missing: ", SOURCE_DATA)

log_msg("Protocol verified; reading corrected design-base CSV")
dat <- readr::read_csv(SOURCE_DATA, show_col_types = FALSE, progress = FALSE)
dat$analytic_main <- as_flag(dat$analytic_main)

cycle_levels <- c(
  "2005-2006", "2007-2008", "2009-2010", "2011-2012",
  "2013-2014", "2015-2016", "2017-2018"
)
cycle_midpoint_map <- c(
  "2005-2006" = 2006, "2007-2008" = 2008, "2009-2010" = 2010,
  "2011-2012" = 2012, "2013-2014" = 2014, "2015-2016" = 2016,
  "2017-2018" = 2018
)

exposure_vars <- c("log2_URXP01", "log2_URXP03", "log2_URXP04", "log2_URXP06", "log2_URXP10")
exposure_labels <- c(
  log2_URXP01 = "1-hydroxynaphthalene",
  log2_URXP03 = "3-hydroxyfluorene",
  log2_URXP04 = "2-hydroxyfluorene",
  log2_URXP06 = "1-hydroxyphenanthrene",
  log2_URXP10 = "1-hydroxypyrene"
)
exposure_labels_cn <- c(
  log2_URXP01 = "1-羟基萘",
  log2_URXP03 = "3-羟基芴",
  log2_URXP04 = "2-羟基芴",
  log2_URXP06 = "1-羟基菲",
  log2_URXP10 = "1-羟基芘"
)

dat <- dat %>%
  mutate(
    SEQN = as.character(as.integer(SEQN)),
    cycle = factor(as.character(cycle), levels = cycle_levels),
    cycle_midpoint = unname(cycle_midpoint_map[as.character(cycle)]),
    time_2yr = (cycle_midpoint - 2012) / 2,
    strata_id = factor(strata_id),
    psu_id = factor(psu_id),
    sex = factor(as.character(sex), levels = c("Female", "Male")),
    smoking_status = factor(as.character(smoking_status), levels = c("Never", "Former", "Current")),
    race4 = factor(
      case_when(
        RIDRETH1 == 3 ~ "Non-Hispanic White",
        RIDRETH1 == 4 ~ "Non-Hispanic Black",
        RIDRETH1 %in% c(1, 2) ~ "Hispanic",
        RIDRETH1 == 5 ~ "Other",
        TRUE ~ NA_character_
      ),
      levels = c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic", "Other")
    ),
    education2 = factor(
      case_when(
        DMDEDUC2 %in% c(1, 2, 3) ~ "High school or less",
        DMDEDUC2 %in% c(4, 5) ~ "More than high school",
        TRUE ~ NA_character_
      ),
      levels = c("More than high school", "High school or less")
    ),
    cycle_era3 = factor(
      case_when(
        cycle %in% cycle_levels[1:3] ~ "2005-2010",
        cycle %in% cycle_levels[4:5] ~ "2011-2014",
        cycle %in% cycle_levels[6:7] ~ "2015-2018",
        TRUE ~ NA_character_
      ),
      levels = c("2005-2010", "2011-2014", "2015-2018")
    ),
    age_c10 = (RIDAGEYR - 50) / 10,
    pd_main_num = as.integer(pd_main_num)
  )

required_columns <- c(
  "SEQN", "analytic_main", "cycle", "cycle_midpoint", "time_2yr",
  "strata_id", "psu_id", "wt_pah_14yr", "pd_main_num", exposure_vars,
  "age_c10", "sex", "race4", "education2", "smoking_status", "log2_urine_creatinine"
)
missing_columns <- setdiff(required_columns, names(dat))
if (length(missing_columns)) stop("Missing required columns: ", paste(missing_columns, collapse = ", "))

main_dat <- dat %>% filter(analytic_main)
if (STRICT_VALIDATION &&
    (nrow(main_dat) != expected_reference$analytic_n ||
     sum(main_dat$pd_main_num == 1, na.rm = TRUE) != expected_reference$primary_proxy_cases)) {
  stop(
    "Main-domain integrity gate failed: expected N=", expected_reference$analytic_n,
    " and cases=", expected_reference$primary_proxy_cases, "; observed N=",
    nrow(main_dat), ", cases=", sum(main_dat$pd_main_num == 1, na.rm = TRUE)
  )
}
if (!identical(sort(unique(as.character(main_dat$cycle))), cycle_levels)) {
  stop("Cycle integrity gate failed.")
}
if (!isTRUE(all.equal(sort(unique(main_dat$time_2yr)), as.numeric(-3:3)))) {
  stop("time_2yr integrity gate failed.")
}
if (any(!complete.cases(main_dat[, required_columns]))) {
  stop("Main-domain complete-case gate failed for temporal model variables.")
}
if (any(!is.finite(main_dat$wt_pah_14yr) | main_dat$wt_pah_14yr <= 0)) {
  stop("Invalid survey weights in analytic_main.")
}

design_all <- survey::svydesign(
  ids = ~psu_id,
  strata = ~strata_id,
  weights = ~wt_pah_14yr,
  data = dat,
  nest = TRUE
)
design_main <- subset(design_all, analytic_main)
if (STRICT_VALIDATION && survey::degf(design_main) != expected_reference$design_df) {
  stop("Survey-design degrees-of-freedom gate failed: observed ", survey::degf(design_main))
}

cycle_information <- main_dat %>%
  group_by(cycle, cycle_midpoint, time_2yr) %>%
  summarise(
    n = n(),
    proxy_cases = sum(pd_main_num == 1),
    strata = n_distinct(strata_id),
    psus = n_distinct(psu_id),
    survey_weight_sum = sum(wt_pah_14yr),
    .groups = "drop"
  ) %>%
  mutate(design_df_within_cycle = psus - strata)

feasibility <- tibble::tribble(
  ~method, ~status, ~nonintercept_coefficients, ~events_per_coefficient, ~role, ~reason,
  "Continuous PAH x time interaction", "Fitted", 14L, 107 / 14, "Primary", "One-df linear change in the PAH OR; nonlinear baseline calendar-time function retained",
  "Three-era PAH interaction", "Fitted", 15L, 107 / 15, "Secondary", "Two-df joint heterogeneity test with 34-37 proxy cases per era",
  "Seven-cycle categorical interaction", "Not fitted", 23L, 107 / 23, "Excluded", "Approximately 4.65 events per coefficient and six interaction terms",
  "Separate fully adjusted cycle models", "Not fitted", NA_integer_, NA_real_, "Excluded", "Only 10-22 proxy cases in each cycle",
  "Random cycle slope", "Not fitted", NA_integer_, NA_real_, "Excluded", "Only seven cycles; variance estimate would be unstable",
  "Change-point or joinpoint", "Not fitted", NA_integer_, NA_real_, "Excluded", "Seven time points do not support reliable breakpoint selection"
)

continuous_covariates <- c(
  "age_c10", "I(age_c10^2)", "sex", "race4", "education2", "smoking_status"
)
time_spline_text <- "splines::ns(time_2yr, knots = 0, Boundary.knots = c(-3, 3))"

empty_continuous_row <- function(model, source_exposure, fitted_exposure, label, label_cn,
                                 formula_text, n, cases, warning_text) {
  tibble(
    analysis = "continuous_time_interaction",
    model = model,
    source_exposure = source_exposure,
    exposure = fitted_exposure,
    exposure_label = label,
    exposure_label_cn = label_cn,
    formula = formula_text,
    n = n,
    cases = cases,
    design_df = NA_real_,
    residual_df = NA_real_,
    coefficients_n = NA_integer_,
    events_per_coefficient = NA_real_,
    beta_interaction = NA_real_,
    se_interaction = NA_real_,
    ROR_per_2yr = NA_real_,
    ROR_low = NA_real_,
    ROR_high = NA_real_,
    p_interaction = NA_real_,
    p_interaction_wald = NA_real_,
    OR_at_2012 = NA_real_,
    OR_at_2012_low = NA_real_,
    OR_at_2012_high = NA_real_,
    converged = FALSE,
    warning = warning_text
  )
}

linear_contrast <- function(fit, values, df = NULL) {
  beta <- coef(fit)
  variance <- vcov(fit)
  contrast <- setNames(rep(0, length(beta)), names(beta))
  missing_terms <- setdiff(names(values), names(beta))
  if (length(missing_terms)) stop("Contrast term(s) missing: ", paste(missing_terms, collapse = ", "))
  contrast[names(values)] <- values
  estimate <- sum(contrast * beta)
  se <- sqrt(as.numeric(t(contrast) %*% variance %*% contrast))
  if (is.null(df)) df <- max(1, fit$df.residual)
  tcrit <- qt(0.975, df)
  p <- 2 * pt(-abs(estimate / se), df = df)
  tibble(
    beta = estimate,
    se = se,
    effect = exp(estimate),
    effect_low = exp(estimate - tcrit * se),
    effect_high = exp(estimate + tcrit * se),
    p_value = p,
    ci_df = df
  )
}

fit_continuous_interaction <- function(design, fitted_exposure, source_exposure,
                                       label, label_cn, model, include_creatinine = TRUE) {
  covariates <- continuous_covariates
  if (include_creatinine) covariates <- c(covariates, "log2_urine_creatinine")
  interaction_term <- paste0(fitted_exposure, ":time_2yr")
  formula_text <- paste0(
    "pd_main_num ~ ", fitted_exposure, " + ", time_spline_text, " + ",
    interaction_term, " + ", paste(covariates, collapse = " + ")
  )
  n <- nrow(design$variables)
  cases <- sum(design$variables$pd_main_num == 1, na.rm = TRUE)
  captured <- capture_warning(
    survey::svyglm(as.formula(formula_text), design = design, family = quasibinomial())
  )
  fit <- captured$value
  if (inherits(fit, "error")) {
    return(list(
      row = empty_continuous_row(
        model, source_exposure, fitted_exposure, label, label_cn, formula_text,
        n, cases, combine_warning(captured$warning, conditionMessage(fit))
      ),
      fit = NULL
    ))
  }
  coefficient_names <- names(coef(fit))
  if (!all(c(fitted_exposure, interaction_term) %in% coefficient_names)) {
    return(list(
      row = empty_continuous_row(
        model, source_exposure, fitted_exposure, label, label_cn, formula_text,
        n, cases, combine_warning(captured$warning, "Required exposure or interaction coefficient is absent")
      ),
      fit = fit
    ))
  }
  coefficient_table <- summary(fit)$coefficients
  p_column <- grep("^Pr\\(", colnames(coefficient_table), value = TRUE)[1]
  interaction_beta <- unname(coefficient_table[interaction_term, "Estimate"])
  interaction_se <- unname(coefficient_table[interaction_term, "Std. Error"])
  p_interaction <- unname(coefficient_table[interaction_term, p_column])
  residual_df <- max(1, fit$df.residual)
  tcrit <- qt(0.975, residual_df)
  wald_capture <- capture_warning(
    survey::regTermTest(fit, as.formula(paste0("~", interaction_term)), method = "Wald")
  )
  p_wald <- if (inherits(wald_capture$value, "error")) {
    NA_real_
  } else {
    as.numeric(wald_capture$value$p)[1]
  }
  at_2012 <- linear_contrast(fit, setNames(1, fitted_exposure), residual_df)
  coefficients_n <- sum(is.finite(coef(fit))) - 1L
  row <- tibble(
    analysis = "continuous_time_interaction",
    model = model,
    source_exposure = source_exposure,
    exposure = fitted_exposure,
    exposure_label = label,
    exposure_label_cn = label_cn,
    formula = formula_text,
    n = n,
    cases = cases,
    design_df = survey::degf(design),
    residual_df = fit$df.residual,
    coefficients_n = coefficients_n,
    events_per_coefficient = cases / coefficients_n,
    beta_interaction = interaction_beta,
    se_interaction = interaction_se,
    ROR_per_2yr = exp(interaction_beta),
    ROR_low = exp(interaction_beta - tcrit * interaction_se),
    ROR_high = exp(interaction_beta + tcrit * interaction_se),
    p_interaction = p_interaction,
    p_interaction_wald = p_wald,
    OR_at_2012 = at_2012$effect,
    OR_at_2012_low = at_2012$effect_low,
    OR_at_2012_high = at_2012$effect_high,
    converged = isTRUE(fit$converged),
    warning = combine_warning(
      captured$warning,
      wald_capture$warning,
      if (inherits(wald_capture$value, "error")) conditionMessage(wald_capture$value) else ""
    )
  )
  list(row = row, fit = fit)
}

derive_time_specific_or <- function(fit, source_exposure, fitted_exposure, label, label_cn,
                                    model, time_values, year_values) {
  interaction_term <- paste0(fitted_exposure, ":time_2yr")
  map2_dfr(time_values, year_values, function(time_value, year_value) {
    contrast <- linear_contrast(
      fit,
      setNames(c(1, time_value), c(fitted_exposure, interaction_term)),
      max(1, fit$df.residual)
    )
    contrast %>%
      mutate(
        model = model,
        source_exposure = source_exposure,
        exposure = fitted_exposure,
        exposure_label = label,
        exposure_label_cn = label_cn,
        time_2yr = time_value,
        cycle_midpoint = year_value,
        .before = 1
      )
  })
}

log_msg("Fitting five primary continuous-time interaction models")
primary_objects <- setNames(vector("list", length(exposure_vars)), exposure_vars)
for (exposure in exposure_vars) {
  primary_objects[[exposure]] <- fit_continuous_interaction(
    design_main,
    fitted_exposure = exposure,
    source_exposure = exposure,
    label = exposure_labels[[exposure]],
    label_cn = exposure_labels_cn[[exposure]],
    model = "Primary: DAG quadratic age + creatinine",
    include_creatinine = TRUE
  )
}
primary_results <- bind_rows(lapply(primary_objects, `[[`, "row")) %>%
  mutate(
    interaction_fdr_q = safe_q(p_interaction),
    ROR_95CI = fmt_ci(ROR_per_2yr, ROR_low, ROR_high),
    OR_2012_95CI = fmt_ci(OR_at_2012, OR_at_2012_low, OR_at_2012_high)
  )
if (any(!is.finite(primary_results$beta_interaction)) || any(!primary_results$converged)) {
  stop("One or more primary temporal interaction models failed.")
}

cycle_time_values <- -3:3
cycle_year_values <- seq(2006, 2018, by = 2)
curve_time_values <- seq(-3, 3, length.out = 121)
curve_year_values <- 2012 + 2 * curve_time_values
primary_cycle_or <- map_dfr(exposure_vars, function(exposure) {
  derive_time_specific_or(
    primary_objects[[exposure]]$fit, exposure, exposure,
    exposure_labels[[exposure]], exposure_labels_cn[[exposure]],
    "Primary: DAG quadratic age + creatinine",
    cycle_time_values, cycle_year_values
  )
}) %>%
  left_join(primary_results %>% select(source_exposure, interaction_fdr_q), by = "source_exposure") %>%
  mutate(OR_95CI = fmt_ci(effect, effect_low, effect_high))
primary_curve <- map_dfr(exposure_vars, function(exposure) {
  derive_time_specific_or(
    primary_objects[[exposure]]$fit, exposure, exposure,
    exposure_labels[[exposure]], exposure_labels_cn[[exposure]],
    "Primary: DAG quadratic age + creatinine",
    curve_time_values, curve_year_values
  )
}) %>%
  left_join(
    primary_results %>% select(source_exposure, ROR_per_2yr, ROR_low, ROR_high, interaction_fdr_q),
    by = "source_exposure"
  )

log_msg("Fitting same-sample no-creatinine sensitivity")
core_objects <- setNames(vector("list", length(exposure_vars)), exposure_vars)
for (exposure in exposure_vars) {
  core_objects[[exposure]] <- fit_continuous_interaction(
    design_main, exposure, exposure,
    exposure_labels[[exposure]], exposure_labels_cn[[exposure]],
    "DAG quadratic age; no creatinine", FALSE
  )
}
core_results <- bind_rows(lapply(core_objects, `[[`, "row")) %>%
  mutate(interaction_fdr_q = safe_q(p_interaction), ROR_95CI = fmt_ci(ROR_per_2yr, ROR_low, ROR_high))

log_msg("Computing fixed within-cycle weighted PAH standardization")
standardization_constants <- map_dfr(cycle_levels, function(cycle_name) {
  cycle_data <- main_dat %>% filter(cycle == cycle_name)
  map_dfr(exposure_vars, function(exposure) {
    mu <- weighted_mean_fixed(cycle_data[[exposure]], cycle_data$wt_pah_14yr)
    sigma <- weighted_sd_fixed(cycle_data[[exposure]], cycle_data$wt_pah_14yr)
    tibble(
      cycle = cycle_name,
      cycle_midpoint = cycle_midpoint_map[[cycle_name]],
      source_exposure = exposure,
      exposure_label = exposure_labels[[exposure]],
      exposure_label_cn = exposure_labels_cn[[exposure]],
      n = nrow(cycle_data),
      proxy_cases = sum(cycle_data$pd_main_num == 1),
      weighted_mean_log2 = mu,
      weighted_sd_log2 = sigma,
      weighted_geometric_mean = 2^mu,
      constants_treated_as_fixed = TRUE
    )
  })
})
if (any(!is.finite(standardization_constants$weighted_sd_log2) |
        standardization_constants$weighted_sd_log2 <= 0)) {
  stop("Within-cycle standardization constants are invalid.")
}
for (exposure in exposure_vars) {
  z_name <- paste0("zcycle_", str_remove(exposure, "^log2_"))
  constants <- standardization_constants %>% filter(source_exposure == exposure)
  mu_map <- setNames(constants$weighted_mean_log2, constants$cycle)
  sd_map <- setNames(constants$weighted_sd_log2, constants$cycle)
  cycle_character <- as.character(dat$cycle)
  dat[[z_name]] <- (dat[[exposure]] - unname(mu_map[cycle_character])) / unname(sd_map[cycle_character])
}
zcycle_vars <- paste0("zcycle_", str_remove(exposure_vars, "^log2_"))
if (any(!complete.cases(dat[dat$analytic_main, zcycle_vars]))) {
  stop("Cycle-standardized PAH variables contain missing values in analytic_main.")
}
design_std_all <- survey::svydesign(
  ids = ~psu_id, strata = ~strata_id, weights = ~wt_pah_14yr,
  data = dat, nest = TRUE
)
design_std_main <- subset(design_std_all, analytic_main)
standardized_objects <- setNames(vector("list", length(exposure_vars)), exposure_vars)
for (index in seq_along(exposure_vars)) {
  source_exposure <- exposure_vars[[index]]
  fitted_exposure <- zcycle_vars[[index]]
  standardized_objects[[source_exposure]] <- fit_continuous_interaction(
    design_std_main, fitted_exposure, source_exposure,
    exposure_labels[[source_exposure]], exposure_labels_cn[[source_exposure]],
    "Within-cycle weighted 1-SD PAH", TRUE
  )
}
standardized_results <- bind_rows(lapply(standardized_objects, `[[`, "row")) %>%
  mutate(interaction_fdr_q = safe_q(p_interaction), ROR_95CI = fmt_ci(ROR_per_2yr, ROR_low, ROR_high))

log_msg("Fitting three-era interaction models")
era_covariates <- c(
  "age_c10", "I(age_c10^2)", "sex", "race4", "education2",
  "smoking_status", "log2_urine_creatinine"
)

fit_era_interaction <- function(design, exposure, label, label_cn) {
  formula_text <- paste0(
    "pd_main_num ~ ", exposure, " * cycle_era3 + ", paste(era_covariates, collapse = " + ")
  )
  captured <- capture_warning(
    survey::svyglm(as.formula(formula_text), design = design, family = quasibinomial())
  )
  fit <- captured$value
  n <- nrow(design$variables)
  cases <- sum(design$variables$pd_main_num == 1)
  if (inherits(fit, "error")) {
    test <- tibble(
      model = "Three-era interaction", exposure = exposure, exposure_label = label,
      exposure_label_cn = label_cn, formula = formula_text, n = n, cases = cases,
      design_df = NA_real_, residual_df = NA_real_, coefficients_n = NA_integer_,
      events_per_coefficient = NA_real_, interaction_df = 2L,
      Wald_F = NA_real_, p_heterogeneity = NA_real_, converged = FALSE,
      warning = combine_warning(captured$warning, conditionMessage(fit))
    )
    return(list(test = test, estimates = tibble(), fit = NULL))
  }
  coefficient_names <- names(coef(fit))
  interaction_terms <- grep(
    paste0("(^", exposure, ":cycle_era3)|(^cycle_era3.*:", exposure, "$)"),
    coefficient_names, value = TRUE
  )
  if (length(interaction_terms) != 2L) {
    stop("Expected two era interaction terms for ", exposure, "; found ", length(interaction_terms))
  }
  interaction_beta <- coef(fit)[interaction_terms]
  interaction_variance <- vcov(fit)[interaction_terms, interaction_terms, drop = FALSE]
  wald_chisq <- as.numeric(t(interaction_beta) %*% solve(interaction_variance) %*% interaction_beta)
  residual_df <- max(1, fit$df.residual)
  wald_f <- wald_chisq / length(interaction_terms)
  p_heterogeneity <- pf(wald_f, length(interaction_terms), residual_df, lower.tail = FALSE)
  coefficients_n <- sum(is.finite(coef(fit))) - 1L
  test <- tibble(
    model = "Three-era interaction", exposure = exposure, exposure_label = label,
    exposure_label_cn = label_cn, formula = formula_text, n = n, cases = cases,
    design_df = survey::degf(design), residual_df = fit$df.residual,
    coefficients_n = coefficients_n, events_per_coefficient = cases / coefficients_n,
    interaction_df = length(interaction_terms), Wald_F = wald_f,
    p_heterogeneity = p_heterogeneity, converged = isTRUE(fit$converged),
    warning = captured$warning
  )
  era_levels <- levels(design$variables$cycle_era3)
  estimates <- map_dfr(era_levels, function(era_name) {
    values <- setNames(1, exposure)
    if (era_name != era_levels[[1]]) {
      candidate_terms <- c(
        paste0(exposure, ":cycle_era3", era_name),
        paste0("cycle_era3", era_name, ":", exposure)
      )
      term <- intersect(candidate_terms, coefficient_names)
      if (length(term) != 1L) stop("Era contrast term missing for ", exposure, " and ", era_name)
      values <- c(values, setNames(1, term))
    }
    contrast <- linear_contrast(fit, values, residual_df)
    contrast %>%
      mutate(
        exposure = exposure, exposure_label = label, exposure_label_cn = label_cn,
        era = era_name, n = sum(design$variables$cycle_era3 == era_name),
        cases = sum(design$variables$pd_main_num[design$variables$cycle_era3 == era_name] == 1),
        .before = 1
      )
  })
  list(test = test, estimates = estimates, fit = fit)
}

era_objects <- setNames(vector("list", length(exposure_vars)), exposure_vars)
for (exposure in exposure_vars) {
  era_objects[[exposure]] <- fit_era_interaction(
    design_main, exposure, exposure_labels[[exposure]], exposure_labels_cn[[exposure]]
  )
}
era_tests <- bind_rows(lapply(era_objects, `[[`, "test")) %>%
  mutate(heterogeneity_fdr_q = safe_q(p_heterogeneity))
era_estimates <- bind_rows(lapply(era_objects, `[[`, "estimates")) %>%
  group_by(era) %>%
  mutate(association_fdr_q_within_era = safe_q(p_value)) %>%
  ungroup() %>%
  mutate(
    association_fdr_q_global_15 = safe_q(p_value),
    OR_95CI = fmt_ci(effect, effect_low, effect_high)
  )
if (nrow(era_estimates) != 15L || any(!era_tests$converged)) {
  stop("Three-era interaction integrity gate failed.")
}

log_msg("Constructing 1st/99th percentile weight-trimming design")
q01 <- as.numeric(quantile(main_dat$wt_pah_14yr, 0.01, type = 7))
q99 <- as.numeric(quantile(main_dat$wt_pah_14yr, 0.99, type = 7))
trimmed_raw <- pmin(pmax(main_dat$wt_pah_14yr, q01), q99)
trim_scale <- sum(main_dat$wt_pah_14yr) / sum(trimmed_raw)
trimmed_scaled <- trimmed_raw * trim_scale
dat$wt_pah_14yr_trim_1_99 <- dat$wt_pah_14yr
dat$wt_pah_14yr_trim_1_99[which(dat$analytic_main)] <- trimmed_scaled
trim_audit <- tibble(
  lower_cutoff = q01,
  upper_cutoff = q99,
  below_lower_n = sum(main_dat$wt_pah_14yr < q01),
  above_upper_n = sum(main_dat$wt_pah_14yr > q99),
  rescale_factor = trim_scale,
  original_weight_sum = sum(main_dat$wt_pah_14yr),
  trimmed_scaled_weight_sum = sum(trimmed_scaled)
)
design_trim_all <- survey::svydesign(
  ids = ~psu_id, strata = ~strata_id, weights = ~wt_pah_14yr_trim_1_99,
  data = dat, nest = TRUE
)
design_trim_main <- subset(design_trim_all, analytic_main)
trim_objects <- setNames(vector("list", length(exposure_vars)), exposure_vars)
for (exposure in exposure_vars) {
  trim_objects[[exposure]] <- fit_continuous_interaction(
    design_trim_main, exposure, exposure,
    exposure_labels[[exposure]], exposure_labels_cn[[exposure]],
    "Weights trimmed 1st/99th", TRUE
  )
}
trim_results <- bind_rows(lapply(trim_objects, `[[`, "row")) %>%
  mutate(interaction_fdr_q = safe_q(p_interaction), ROR_95CI = fmt_ci(ROR_per_2yr, ROR_low, ROR_high))

model_sensitivity <- bind_rows(
  primary_results %>% mutate(sensitivity_model = "Primary + creatinine"),
  core_results %>% mutate(sensitivity_model = "DAG core; no creatinine"),
  trim_results %>% mutate(sensitivity_model = "Weights trimmed 1st/99th")
) %>%
  group_by(source_exposure) %>%
  mutate(
    primary_beta = beta_interaction[sensitivity_model == "Primary + creatinine"][1],
    primary_ROR = ROR_per_2yr[sensitivity_model == "Primary + creatinine"][1],
    delta_beta_vs_primary = beta_interaction - primary_beta,
    percent_ROR_change_vs_primary = 100 * (ROR_per_2yr / primary_ROR - 1)
  ) %>%
  ungroup()

log_msg("Fitting 35 leave-one-cycle temporal interaction models")
leave_cycle_parts <- vector("list", length(cycle_levels))
for (cycle_index in seq_along(cycle_levels)) {
  omitted_cycle <- cycle_levels[[cycle_index]]
  des_i <- design_main[as.character(design_main$variables$cycle) != omitted_cycle, ]
  rows_i <- map_dfr(exposure_vars, function(exposure) {
    fit_continuous_interaction(
      des_i, exposure, exposure,
      exposure_labels[[exposure]], exposure_labels_cn[[exposure]],
      "Leave one cycle out", TRUE
    )$row
  })
  leave_cycle_parts[[cycle_index]] <- rows_i %>%
    mutate(
      omitted_cycle = .env$omitted_cycle,
      omitted_cycle_midpoint = unname(cycle_midpoint_map[[.env$omitted_cycle]])
    )
}
leave_one_cycle <- bind_rows(leave_cycle_parts) %>%
  group_by(omitted_cycle) %>%
  mutate(interaction_fdr_q = safe_q(p_interaction)) %>%
  ungroup() %>%
  left_join(
    primary_results %>%
      select(source_exposure, baseline_beta = beta_interaction, baseline_ROR = ROR_per_2yr),
    by = "source_exposure"
  ) %>%
  mutate(
    delta_beta = beta_interaction - baseline_beta,
    percent_ROR_change = 100 * (ROR_per_2yr / baseline_ROR - 1)
  )

leave_one_cycle_summary <- leave_one_cycle %>%
  group_by(source_exposure, exposure_label, exposure_label_cn) %>%
  group_modify(~{
    data <- .x
    finite_data <- data %>% filter(is.finite(beta_interaction))
    influential <- finite_data %>% slice_max(abs(delta_beta), n = 1, with_ties = FALSE)
    tibble(
      omitted_cycles = nrow(data),
      baseline_beta = first(data$baseline_beta),
      baseline_ROR = first(data$baseline_ROR),
      ROR_min = min(finite_data$ROR_per_2yr),
      ROR_median = median(finite_data$ROR_per_2yr),
      ROR_max = max(finite_data$ROR_per_2yr),
      max_abs_delta_beta = max(abs(finite_data$delta_beta)),
      max_abs_percent_ROR_change = max(abs(finite_data$percent_ROR_change)),
      most_influential_omitted_cycle = influential$omitted_cycle[[1]],
      nominal_p_lt_0_05_count = sum(data$p_interaction < 0.05, na.rm = TRUE),
      FDR_q_lt_0_05_count = sum(data$interaction_fdr_q < 0.05, na.rm = TRUE),
      direction_same_percent = 100 * mean(sign(data$beta_interaction) == sign(data$baseline_beta), na.rm = TRUE),
      failed_fit_count = sum(!is.finite(data$beta_interaction))
    )
  }) %>%
  ungroup()

log_msg("Fitting 535 leave-one-proxy-case temporal interaction models")
case_inventory <- main_dat %>%
  filter(pd_main_num == 1) %>%
  select(SEQN, cycle, wt_pah_14yr) %>%
  arrange(SEQN)
if (STRICT_VALIDATION &&
    (nrow(case_inventory) != expected_reference$primary_proxy_cases ||
     n_distinct(case_inventory$SEQN) != expected_reference$primary_proxy_cases)) {
  stop("Proxy-case inventory gate failed.")
}
case_inventory <- case_inventory %>%
  mutate(weight_percentile_among_cases = 100 * rank(wt_pah_14yr, ties.method = "max") / n())

leave_case_parts <- vector("list", nrow(case_inventory))
for (case_index in seq_len(nrow(case_inventory))) {
  omitted <- case_inventory[case_index, ]
  des_i <- design_main[as.character(design_main$variables$SEQN) != omitted$SEQN, ]
  rows_i <- map_dfr(exposure_vars, function(exposure) {
    fit_continuous_interaction(
      des_i, exposure, exposure,
      exposure_labels[[exposure]], exposure_labels_cn[[exposure]],
      "Leave one proxy case out", TRUE
    )$row
  })
  leave_case_parts[[case_index]] <- rows_i %>%
    mutate(
      deleted_seqn = omitted$SEQN,
      deleted_cycle = as.character(omitted$cycle),
      deleted_weight = omitted$wt_pah_14yr,
      deleted_weight_percentile_among_cases = omitted$weight_percentile_among_cases
    )
  if (case_index %% 10L == 0L || case_index == nrow(case_inventory)) {
    log_msg("Leave-one-case progress: ", case_index, "/", nrow(case_inventory))
  }
}
leave_one_case <- bind_rows(leave_case_parts) %>%
  group_by(deleted_seqn) %>%
  mutate(interaction_fdr_q = safe_q(p_interaction)) %>%
  ungroup() %>%
  left_join(
    primary_results %>%
      select(source_exposure, baseline_beta = beta_interaction, baseline_ROR = ROR_per_2yr),
    by = "source_exposure"
  ) %>%
  mutate(
    delta_beta = beta_interaction - baseline_beta,
    percent_ROR_change = 100 * (ROR_per_2yr / baseline_ROR - 1)
  )

leave_one_case_summary <- leave_one_case %>%
  group_by(source_exposure, exposure_label, exposure_label_cn) %>%
  group_modify(~{
    data <- .x
    finite_data <- data %>% filter(is.finite(beta_interaction))
    influential <- finite_data %>% slice_max(abs(delta_beta), n = 1, with_ties = FALSE)
    tibble(
      omitted_cases = nrow(data),
      baseline_beta = first(data$baseline_beta),
      baseline_ROR = first(data$baseline_ROR),
      ROR_min = min(finite_data$ROR_per_2yr),
      ROR_median = median(finite_data$ROR_per_2yr),
      ROR_max = max(finite_data$ROR_per_2yr),
      max_abs_delta_beta = max(abs(finite_data$delta_beta)),
      max_abs_percent_ROR_change = max(abs(finite_data$percent_ROR_change)),
      most_influential_seqn = influential$deleted_seqn[[1]],
      most_influential_cycle = influential$deleted_cycle[[1]],
      most_influential_weight_percentile = influential$deleted_weight_percentile_among_cases[[1]],
      nominal_p_lt_0_05_count = sum(data$p_interaction < 0.05, na.rm = TRUE),
      FDR_q_lt_0_05_count = sum(data$interaction_fdr_q < 0.05, na.rm = TRUE),
      FDR_q_lt_0_05_percent = 100 * mean(data$interaction_fdr_q < 0.05, na.rm = TRUE),
      direction_same_percent = 100 * mean(sign(data$beta_interaction) == sign(data$baseline_beta), na.rm = TRUE),
      failed_fit_count = sum(!is.finite(data$beta_interaction))
    )
  }) %>%
  ungroup()

warning_audit <- bind_rows(
  primary_results %>% transmute(source = "Primary continuous interaction", model, source_exposure, warning),
  core_results %>% transmute(source = "No-creatinine sensitivity", model, source_exposure, warning),
  standardized_results %>% transmute(source = "Cycle-standardized sensitivity", model, source_exposure, warning),
  era_tests %>% transmute(source = "Three-era interaction", model, source_exposure = exposure, warning),
  trim_results %>% transmute(source = "Weight trimming", model, source_exposure, warning),
  leave_one_cycle %>% transmute(source = paste0("Leave cycle ", omitted_cycle), model, source_exposure, warning),
  leave_one_case %>% transmute(source = paste0("Leave case ", deleted_seqn), model, source_exposure, warning)
) %>%
  filter(!is.na(warning) & nzchar(warning)) %>%
  distinct()

write_table(feasibility, "TableT01_protocol_feasibility.csv")
write_table(cycle_information, "TableT02_cycle_information.csv")
write_table(primary_results, "TableT03_primary_continuous_time_interaction.csv")
write_table(primary_cycle_or, "TableT04_primary_OR_by_cycle.csv")
write_table(core_results, "TableT05_no_creatinine_interaction.csv")
write_table(era_tests, "TableT06_three_era_heterogeneity_tests.csv")
write_table(era_estimates, "TableT07_three_era_specific_OR.csv")
write_table(trim_audit, "TableT08_weight_trimming_audit.csv")
write_table(model_sensitivity, "TableT09_raw_model_sensitivity.csv")
write_table(standardization_constants, "TableT10_cycle_standardization_constants.csv")
write_table(standardized_results, "TableT11_cycle_standardized_interaction.csv")
write_table(leave_one_cycle, "TableT12_leave_one_cycle_full.csv")
write_table(leave_one_cycle_summary, "TableT13_leave_one_cycle_summary.csv")
write_table(leave_one_case, "TableT14_leave_one_case_full.csv")
write_table(leave_one_case_summary, "TableT15_leave_one_case_summary.csv")
write_table(warning_audit, "TableT16_warning_audit.csv")

LINE_05PT <- 0.5 * 25.4 / 72
COL_BLUE <- "#6A9FD1"
COL_BLUE_DARK <- "#315F89"
COL_PINK <- "#DF8EA6"
COL_PINK_DARK <- "#A24F69"
COL_NEUTRAL <- "#5D5D5D"
COL_GRID <- "#E2E5E8"

font_path <- NA_character_
if (requireNamespace("systemfonts", quietly = TRUE)) {
  font_path <- tryCatch(systemfonts::match_fonts("Times New Roman")$path[[1]], error = function(e) NA_character_)
}
if (is.na(font_path) || !nzchar(font_path) || !file.exists(font_path)) {
  stop("Times New Roman could not be resolved; figures were not exported with a substituted font.")
}

theme_pub <- function(base_size = 9.5) {
  theme_bw(base_size = base_size, base_family = "Times New Roman") +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = LINE_05PT),
      axis.line = element_blank(),
      axis.ticks = element_line(color = "black", linewidth = LINE_05PT),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      strip.background = element_rect(fill = "white", color = "black", linewidth = LINE_05PT),
      strip.text = element_text(face = "bold", color = "black"),
      legend.key = element_blank(),
      legend.background = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = COL_GRID, linewidth = LINE_05PT),
      plot.margin = margin(6, 8, 6, 8)
    )
}

exposure_order <- unname(exposure_labels[exposure_vars])

curve_annotation <- primary_results %>%
  transmute(
    exposure_label,
    label = paste0("ROR=", sprintf("%.2f", ROR_per_2yr), "; q=", fmt_p(interaction_fdr_q)),
    x = Inf,
    y = Inf
  )
p_curve <- primary_curve %>%
  mutate(exposure_label = factor(exposure_label, levels = exposure_order)) %>%
  ggplot(aes(x = cycle_midpoint, y = effect)) +
  geom_hline(yintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_ribbon(aes(ymin = effect_low, ymax = effect_high), fill = COL_BLUE, alpha = 0.32) +
  geom_line(color = COL_PINK_DARK, linewidth = 0.65) +
  geom_point(
    data = primary_cycle_or,
    aes(x = cycle_midpoint, y = effect),
    inherit.aes = FALSE,
    shape = 21, fill = COL_PINK, color = COL_PINK_DARK,
    size = 2.0, stroke = LINE_05PT
  ) +
  geom_text(
    data = curve_annotation,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 1.05, vjust = 1.25,
    family = "Times New Roman", size = 3.0
  ) +
  facet_wrap(~exposure_label, ncol = 3, scales = "free_y") +
  scale_x_continuous(breaks = c(2006, 2010, 2014, 2018)) +
  labs(x = "NHANES cycle midpoint", y = "Survey-weighted OR per exposure doubling") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

primary_forest_data <- primary_results %>%
  mutate(
    exposure_label = reorder(exposure_label, ROR_per_2yr),
    result_label = paste0(ROR_95CI, "; q=", fmt_p(interaction_fdr_q))
  )
p_primary_forest <- ggplot(primary_forest_data, aes(x = ROR_per_2yr, y = exposure_label)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = ROR_low, xmax = ROR_high), height = 0.12, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(
    aes(fill = interaction_fdr_q < 0.05), shape = 21,
    color = COL_PINK_DARK, size = 3.0, stroke = LINE_05PT
  ) +
  geom_text(
    aes(label = result_label), x = Inf, hjust = 1.02,
    family = "Times New Roman", size = 3.0
  ) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = "white"), guide = "none") +
  scale_x_log10(expand = expansion(mult = c(0.12, 0.62))) +
  labs(x = "Ratio of PAH odds ratios per 2-year cycle", y = NULL) +
  theme_pub()

era_plot_data <- era_estimates %>%
  mutate(
    exposure_label = factor(exposure_label, levels = rev(exposure_order)),
    era = factor(era, levels = c("2005-2010", "2011-2014", "2015-2018"))
  )
p_era <- ggplot(era_plot_data, aes(x = effect, y = exposure_label, color = era, shape = era)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(
    aes(xmin = effect_low, xmax = effect_high),
    height = 0.07, position = position_dodge(width = 0.58), linewidth = LINE_05PT
  ) +
  geom_point(position = position_dodge(width = 0.58), size = 2.5, stroke = LINE_05PT) +
  scale_x_log10() +
  scale_color_manual(
    values = c("2005-2010" = COL_BLUE_DARK, "2011-2014" = COL_PINK, "2015-2018" = COL_PINK_DARK),
    name = NULL
  ) +
  scale_shape_manual(values = c("2005-2010" = 16, "2011-2014" = 17, "2015-2018" = 15), name = NULL) +
  labs(x = "Survey-weighted OR per exposure doubling", y = NULL) +
  theme_pub() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 1, byrow = TRUE), shape = guide_legend(nrow = 1, byrow = TRUE))

loo_cycle_plot_data <- leave_one_cycle %>%
  mutate(
    exposure_label = factor(exposure_label, levels = exposure_order),
    omitted_cycle = factor(omitted_cycle, levels = rev(cycle_levels))
  )
loo_cycle_baseline <- primary_results %>%
  transmute(exposure_label = factor(exposure_label, levels = exposure_order), baseline_ROR = ROR_per_2yr)
p_loo_cycle <- ggplot(loo_cycle_plot_data, aes(x = ROR_per_2yr, y = omitted_cycle)) +
  geom_vline(
    data = loo_cycle_baseline,
    aes(xintercept = baseline_ROR),
    color = COL_PINK_DARK, linewidth = LINE_05PT
  ) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = ROR_low, xmax = ROR_high), height = 0.10, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(shape = 21, fill = COL_PINK, color = COL_PINK_DARK, size = 2.2, stroke = LINE_05PT) +
  facet_wrap(~exposure_label, ncol = 3, scales = "free_x") +
  scale_x_log10() +
  labs(x = "ROR after deleting one NHANES cycle", y = "Omitted cycle") +
  theme_pub(base_size = 9.0)

loo_case_range_data <- leave_one_case_summary %>%
  mutate(exposure_label = factor(exposure_label, levels = rev(exposure_order)))
p_loo_case_range <- ggplot(loo_case_range_data, aes(y = exposure_label)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = ROR_min, xmax = ROR_max), height = 0.12, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(
    aes(x = baseline_ROR), shape = 21, fill = COL_PINK,
    color = COL_PINK_DARK, size = 3.0, stroke = LINE_05PT
  ) +
  scale_x_log10() +
  labs(x = "Range after deleting one proxy case; dot = full-sample ROR", y = NULL) +
  theme_pub()

top_case_ids <- leave_one_case %>%
  group_by(deleted_seqn) %>%
  summarise(max_abs_delta = max(abs(delta_beta), na.rm = TRUE), .groups = "drop") %>%
  slice_max(max_abs_delta, n = 20, with_ties = FALSE) %>%
  arrange(max_abs_delta) %>%
  pull(deleted_seqn)
case_heat_data <- leave_one_case %>%
  filter(deleted_seqn %in% top_case_ids) %>%
  mutate(
    case_label = paste0(deleted_seqn, " (", deleted_cycle, ")"),
    case_label = factor(case_label, levels = paste0(top_case_ids, " (", case_inventory$cycle[match(top_case_ids, case_inventory$SEQN)], ")")),
    exposure_label = factor(exposure_label, levels = exposure_order)
  )
if (nrow(case_heat_data) != 100L || any(!is.finite(case_heat_data$delta_beta))) {
  stop("Case-influence heatmap integrity gate failed.")
}
heat_limit <- max(abs(case_heat_data$delta_beta))
p_case_heat <- ggplot(case_heat_data, aes(x = exposure_label, y = case_label, fill = delta_beta)) +
  geom_tile(color = "white", linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%+.3f", delta_beta)), family = "Times New Roman", size = 2.6) +
  scale_fill_gradient2(
    low = COL_BLUE_DARK, mid = "white", high = COL_PINK_DARK,
    midpoint = 0, limits = c(-heat_limit, heat_limit), name = expression(Delta*beta)
  ) +
  labs(x = NULL, y = "Deleted public NHANES SEQN (cycle)") +
  theme_pub(base_size = 8.6) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "right")

sensitivity_plot_data <- model_sensitivity %>%
  mutate(
    exposure_label = factor(exposure_label, levels = rev(exposure_order)),
    sensitivity_model = factor(
      sensitivity_model,
      levels = c("Primary + creatinine", "DAG core; no creatinine", "Weights trimmed 1st/99th")
    )
  )
p_sensitivity <- ggplot(
  sensitivity_plot_data,
  aes(x = ROR_per_2yr, y = exposure_label, color = sensitivity_model, shape = sensitivity_model)
) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(
    aes(xmin = ROR_low, xmax = ROR_high),
    height = 0.06, position = position_dodge(width = 0.62), linewidth = LINE_05PT
  ) +
  geom_point(position = position_dodge(width = 0.62), size = 2.4, stroke = LINE_05PT) +
  scale_x_log10() +
  scale_color_manual(
    values = c(
      "Primary + creatinine" = COL_PINK_DARK,
      "DAG core; no creatinine" = COL_BLUE,
      "Weights trimmed 1st/99th" = COL_BLUE_DARK
    ),
    name = NULL
  ) +
  scale_shape_manual(
    values = c("Primary + creatinine" = 17, "DAG core; no creatinine" = 16, "Weights trimmed 1st/99th" = 15),
    name = NULL
  ) +
  labs(x = "Ratio of PAH odds ratios per 2-year cycle", y = NULL) +
  theme_pub() +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 1, byrow = TRUE), shape = guide_legend(nrow = 1, byrow = TRUE))

standardized_forest_data <- standardized_results %>%
  mutate(
    exposure_label = reorder(exposure_label, ROR_per_2yr),
    result_label = paste0(ROR_95CI, "; q=", fmt_p(interaction_fdr_q))
  )
p_standardized <- ggplot(standardized_forest_data, aes(x = ROR_per_2yr, y = exposure_label)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = ROR_low, xmax = ROR_high), height = 0.12, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(
    aes(fill = interaction_fdr_q < 0.05), shape = 21,
    color = COL_PINK_DARK, size = 3.0, stroke = LINE_05PT
  ) +
  geom_text(aes(label = result_label), x = Inf, hjust = 1.02, family = "Times New Roman", size = 3.0) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = "white"), guide = "none") +
  scale_x_log10(expand = expansion(mult = c(0.12, 0.62))) +
  labs(x = "ROR per 2-year cycle for a within-cycle 1-SD PAH association", y = NULL) +
  theme_pub()

figure_specs <- tibble::tribble(
  ~figure_id, ~filename, ~width, ~height,
  "Temporal01", "Temporal01_model_based_OR_trajectories", 11.0, 7.4,
  "Temporal02", "Temporal02_interaction_ROR_forest", 7.8, 4.9,
  "Temporal03", "Temporal03_three_era_OR_forest", 8.4, 5.3,
  "Temporal04", "Temporal04_leave_one_cycle_ROR", 11.0, 7.4,
  "Temporal05", "Temporal05_leave_one_case_ROR_range", 7.8, 4.9,
  "Temporal06", "Temporal06_case_influence_heatmap", 10.8, 8.3,
  "Temporal07", "Temporal07_raw_model_sensitivity_ROR", 8.6, 5.3,
  "Temporal08", "Temporal08_cycle_standardized_ROR", 8.0, 5.0
)
plots <- list(
  Temporal01 = p_curve,
  Temporal02 = p_primary_forest,
  Temporal03 = p_era,
  Temporal04 = p_loo_cycle,
  Temporal05 = p_loo_case_range,
  Temporal06 = p_case_heat,
  Temporal07 = p_sensitivity,
  Temporal08 = p_standardized
)

save_figure <- function(plot, filename, width, height) {
  paths <- c(
    PNG = file.path(FIGURE_DIR, paste0(filename, ".png")),
    TIFF = file.path(FIGURE_DIR, paste0(filename, ".tiff")),
    PDF = file.path(FIGURE_DIR, paste0(filename, ".pdf"))
  )
  ggsave(
    paths[["PNG"]], plot, width = width, height = height, units = "in",
    dpi = 400, device = ragg::agg_png, background = "white", limitsize = FALSE
  )
  ggsave(
    paths[["TIFF"]], plot, width = width, height = height, units = "in",
    dpi = 600, device = ragg::agg_tiff, compression = "lzw",
    background = "white", limitsize = FALSE
  )
  ggsave(
    paths[["PDF"]], plot, width = width, height = height, units = "in",
    device = grDevices::cairo_pdf, family = "Times New Roman", bg = "white", limitsize = FALSE
  )
  if (any(!file.exists(paths)) || any(file.info(paths)$size <= 0)) {
    stop("Figure export failed for ", filename)
  }
  paths
}

log_msg("Exporting eight temporal-analysis figures in PNG, TIFF, and PDF")
figure_manifest_parts <- vector("list", nrow(figure_specs))
for (index in seq_len(nrow(figure_specs))) {
  spec <- figure_specs[index, ]
  paths <- save_figure(plots[[spec$figure_id]], spec$filename, spec$width, spec$height)
  figure_manifest_parts[[index]] <- tibble(
    figure_id = spec$figure_id,
    output_basename = spec$filename,
    format = names(paths),
    output_path = normalizePath(unname(paths), winslash = "/", mustWork = TRUE),
    bytes = as.numeric(file.info(unname(paths))$size),
    sha256 = vapply(unname(paths), digest::digest, character(1), file = TRUE, algo = "sha256"),
    width_inches = spec$width,
    height_inches = spec$height,
    dpi = c(400L, 600L, NA_integer_),
    font_family = "Times New Roman",
    border_linewidth_points = 0.5,
    top_title = FALSE
  )
}
figure_manifest <- bind_rows(figure_manifest_parts)
readr::write_csv(figure_manifest, file.path(AUDIT_DIR, "temporal_figure_manifest.csv"), na = "")
if (nrow(figure_manifest) != 24L || n_distinct(figure_manifest$figure_id) != 8L) {
  stop("Figure manifest gate failed.")
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else NA_character_
script_path <- if (!is.na(script_path) && file.exists(script_path)) {
  normalizePath(script_path, winslash = "/", mustWork = TRUE)
  } else {
    SCRIPT_FILE
  }

table_paths <- sort(list.files(TABLE_DIR, pattern = "\\.csv$", full.names = TRUE))
table_manifest <- tibble(
  file = basename(table_paths),
  path = normalizePath(table_paths, winslash = "/", mustWork = TRUE),
  bytes = as.numeric(file.info(table_paths)$size),
  sha256 = vapply(table_paths, digest::digest, character(1), file = TRUE, algo = "sha256")
)
readr::write_csv(table_manifest, file.path(AUDIT_DIR, "temporal_table_manifest.csv"), na = "")

critical_results <- list(
  status = "post_hoc_result_aware_extension_not_preregistered",
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
  analytic_n = nrow(main_dat),
  proxy_cases = sum(main_dat$pd_main_num == 1),
  design_df = survey::degf(design_main),
  primary_interactions = primary_results %>%
    select(source_exposure, exposure_label, ROR_per_2yr, ROR_low, ROR_high,
           p_interaction, interaction_fdr_q, coefficients_n, events_per_coefficient),
  primary_fdr_signals = sum(primary_results$interaction_fdr_q < 0.05, na.rm = TRUE),
  era_heterogeneity_fdr_signals = sum(era_tests$heterogeneity_fdr_q < 0.05, na.rm = TRUE),
  warnings = nrow(warning_audit),
  interpretation = c(
    "The interaction outcome is an antiparkinson medication-category prescription proxy, not clinical PD.",
    "ROR is the multiplicative change in the per-doubling PAH OR for each two-year cycle.",
    "Temporal interaction does not establish biological effect modification or causality.",
    "Non-significance does not establish temporal stability."
  )
)
jsonlite::write_json(
  critical_results,
  file.path(AUDIT_DIR, "temporal_critical_results.json"),
  pretty = TRUE, auto_unbox = TRUE, digits = 16, na = "null"
)

analysis_manifest <- list(
  protocol_version = expected_protocol,
  completed_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
  source_data = normalizePath(SOURCE_DATA, winslash = "/", mustWork = TRUE),
  source_data_sha256 = digest::digest(file = SOURCE_DATA, algo = "sha256"),
  protocol_file = normalizePath(PROTOCOL_FILE, winslash = "/", mustWork = TRUE),
  protocol_sha256 = digest::digest(file = PROTOCOL_FILE, algo = "sha256"),
  analysis_script = script_path,
  analysis_script_sha256 = if (!is.na(script_path)) digest::digest(file = script_path, algo = "sha256") else NA_character_,
  analytic_n = nrow(main_dat),
  proxy_cases = sum(main_dat$pd_main_num == 1),
  cycles = cycle_levels,
  design_df = survey::degf(design_main),
  primary_models = nrow(primary_results),
  era_models = nrow(era_tests),
  leave_one_cycle_models = nrow(leave_one_cycle),
  leave_one_case_models = nrow(leave_one_case),
  output_tables = nrow(table_manifest),
  output_figure_files = nrow(figure_manifest),
  warning_records = nrow(warning_audit),
  statistical_randomness = "none; all calculations deterministic"
)
jsonlite::write_json(
  analysis_manifest,
  file.path(AUDIT_DIR, "temporal_analysis_manifest.json"),
  pretty = TRUE, auto_unbox = TRUE, digits = 16, na = "null"
)
writeLines(capture.output(sessionInfo()), file.path(AUDIT_DIR, "R_sessionInfo_temporal.txt"), useBytes = TRUE)

if (nrow(primary_results) != 5L || nrow(primary_cycle_or) != 35L ||
    nrow(era_tests) != 5L || nrow(era_estimates) != 15L ||
    nrow(leave_one_cycle) != 35L || nrow(leave_one_case) != 535L ||
    any(!file.exists(figure_manifest$output_path)) || any(file.info(figure_manifest$output_path)$size <= 0)) {
  stop("Final temporal-analysis acceptance gate failed.")
}

writeLines(
  c(
    "TEMPORAL_TREND_ANALYSIS_COMPLETE",
    paste0("completed_at=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
    paste0("protocol_version=", expected_protocol),
    paste0("analytic_n=", nrow(main_dat)),
    paste0("proxy_cases=", sum(main_dat$pd_main_num == 1)),
    paste0("primary_fdr_signals=", sum(primary_results$interaction_fdr_q < 0.05, na.rm = TRUE)),
    paste0("era_heterogeneity_fdr_signals=", sum(era_tests$heterogeneity_fdr_q < 0.05, na.rm = TRUE)),
    paste0("warning_records=", nrow(warning_audit)),
    "clinical_PD_claim=false",
    "causal_claim=false"
  ),
  COMPLETE_MARKER
)

log_msg("Temporal effect-modification analysis completed successfully")
cat("Primary FDR signals:", sum(primary_results$interaction_fdr_q < 0.05, na.rm = TRUE), "\n")
cat("Era heterogeneity FDR signals:", sum(era_tests$heterogeneity_fdr_q < 0.05, na.rm = TRUE), "\n")
cat("Tables:", normalizePath(TABLE_DIR, winslash = "/", mustWork = TRUE), "\n")
cat("Figures:", normalizePath(FIGURE_DIR, winslash = "/", mustWork = TRUE), "\n")
cat("Audit:", normalizePath(AUDIT_DIR, winslash = "/", mustWork = TRUE), "\n")
