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
if (is.null(.script_file) || !nzchar(.script_file)) .script_file <- file.path(getwd(), "R", "04_run_sparse_event_sensitivity.R")
SCRIPT_FILE <- normalizePath(.script_file, winslash = "/", mustWork = FALSE)
.script_dir <- dirname(SCRIPT_FILE)
source(file.path(.script_dir, "00_config.R"))

LOCK_DIR <- file.path(ROOT, ".sparse_sensitivity_running")
if (!dir.create(LOCK_DIR, showWarnings = FALSE)) {
  owner_file <- file.path(LOCK_DIR, "owner.txt")
  owner <- if (file.exists(owner_file)) paste(readLines(owner_file, warn = FALSE), collapse = "; ") else "owner unknown"
  stop("Sparse-event sensitivity analysis is already running, or a stale lock exists: ", owner)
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
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(survey)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(ragg)
  library(jsonlite)
})

set.seed(20260728)

LOG_FILE <- file.path(LOG_DIR, "sparse_event_influence_sensitivity.log")
PROTOCOL_FILE <- file.path(AUDIT_DIR, "sparse_event_sensitivity_protocol_locked_20260728.json")
ANALYSIS_COMPLETE <- file.path(AUDIT_DIR, "SPARSE_SENSITIVITY_ANALYSIS_COMPLETE.ok")

ensure_runtime_dirs()
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)
if (file.exists(ANALYSIS_COMPLETE)) file.remove(ANALYSIS_COMPLETE)

log_msg <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", paste0(..., collapse = ""))
  cat(line, "\n")
  cat(line, "\n", file = LOG_FILE, append = TRUE)
}

write_table <- function(x, filename) {
  readr::write_csv(x, file.path(TABLE_DIR, filename), na = "")
}

safe_q <- function(x) {
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)
  if (any(ok)) out[ok] <- p.adjust(x[ok], method = "BH")
  out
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

as_flag <- function(x) {
  if (is.logical(x)) return(replace_na(x, FALSE))
  toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES")
}

kish_ess <- function(w) {
  w <- w[is.finite(w) & w > 0]
  if (!length(w)) return(NA_real_)
  sum(w)^2 / sum(w^2)
}

fmt_ci <- function(or, low, high) {
  ifelse(is.finite(or) & is.finite(low) & is.finite(high),
         sprintf("%.2f (%.2f-%.2f)", or, low, high), "NA")
}

pah_vars <- c("URXP01", "URXP03", "URXP04", "URXP06", "URXP10")
exposure_vars <- paste0("log2_", pah_vars)
pah_labels <- c(
  log2_URXP01 = "1-hydroxynaphthalene",
  log2_URXP03 = "3-hydroxyfluorene",
  log2_URXP04 = "2-hydroxyfluorene",
  log2_URXP06 = "1-hydroxyphenanthrene",
  log2_URXP10 = "1-hydroxypyrene"
)
pah_labels_cn <- c(
  log2_URXP01 = "1-羟基萘",
  log2_URXP03 = "3-羟基芴",
  log2_URXP04 = "2-羟基芴",
  log2_URXP06 = "1-羟基菲",
  log2_URXP10 = "1-羟基芘"
)

original_rhs <- paste(
  "RIDAGEYR + sex + race + education + smoking_status + BMXBMI +",
  "log2_urine_creatinine + cycle"
)
dag_core_rhs <- paste(
  "age_c10 + I(age_c10^2) + sex + race4 + education2 +",
  "smoking_status + cycle_era3"
)
dag_linear_cr_rhs <- paste(
  "age_c10 + sex + race4 + education2 + smoking_status +",
  "cycle_era3 + log2_urine_creatinine"
)
dag_quad_cr_rhs <- paste(dag_core_rhs, "+ log2_urine_creatinine")
dag_spline_cr_rhs <- paste(
  "splines::ns(age_c10, df=2) + sex + race4 + education2 +",
  "smoking_status + cycle_era3 + log2_urine_creatinine"
)

protocol_core <- list(
  protocol_version = "PAH_PD_sparse_sensitivity_v1.0_20260728",
  status = "post_hoc_result_aware_sensitivity_not_preregistered",
  source_analysis = "03_run_primary_analysis.R",
  source_data = "NHANES_2005_2018_corrected_PAH_design_base.csv",
  outcome = "antiparkinson medication-category prescription proxy; not clinical PD diagnosis",
  estimand = "cross-sectional survey-weighted odds ratio per doubling of urinary PAH concentration",
  dag_minimal_set = c(
    "age: centered per 10 years plus quadratic term",
    "sex",
    "collapsed race/ethnicity: NH White, NH Black, Hispanic, Other; structural proxy, not biology",
    "collapsed education: high school or less versus more than high school",
    "smoking: never, former, current",
    "calendar period: three eras"
  ),
  measurement_covariate = "log2 urine creatinine is evaluated separately from the causal minimal set",
  excluded_from_minimal_set = list(
    BMI = "temporally ambiguous and potentially affected by prodromal/established PD",
    alcohol = "temporally ambiguous and questionnaire harmonization changes in 2017-2018",
    current_income = "can be affected by disability and has missingness; not treated as a mandatory confounder"
  ),
  model_formulas = list(
    original = original_rhs,
    dag_core = dag_core_rhs,
    dag_linear_plus_creatinine = dag_linear_cr_rhs,
    dag_quadratic_plus_creatinine = dag_quad_cr_rhs,
    dag_spline_df2_plus_creatinine = dag_spline_cr_rhs
  ),
  multiplicity = "Benjamini-Hochberg FDR within each five-PAH model family",
  same_sample_nested = "pairwise complete-case domains for alcohol and income; base and augmented model use identical participants",
  deletion = list(
    leave_one_case = "all 107 proxy cases and all five PAHs under DAG quadratic plus creatinine model",
    leave_one_psu = "all observed PSUs for 1-hydroxynaphthalene under DAG quadratic plus creatinine; lonely PSU adjust; coefficient perturbation only"
  ),
  weight_trimming = "unweighted 1st and 99th percentiles of the main-domain 14-year PAH weights; Winsorized and rescaled to original total",
  inference_limits = c(
    "No causal claim",
    "No clinical PD validation",
    "No claim that EPV or Kish ESS is a definitive information metric under complex sampling",
    "No standard Firth model because it would not preserve the declared survey design and variance estimator"
  )
)

if (!file.exists(PROTOCOL_FILE)) {
  write_json(
    c(list(locked_at = as.character(Sys.time()), locked_before_model_fitting = TRUE), protocol_core),
    PROTOCOL_FILE, pretty = TRUE, auto_unbox = TRUE
  )
} else {
  existing_protocol <- read_json(PROTOCOL_FILE, simplifyVector = FALSE)
  if (!identical(existing_protocol$protocol_version, protocol_core$protocol_version)) {
    stop("Existing protocol version does not match the script protocol version")
  }
}

log_msg("Protocol locked; loading corrected design-base data")

source_data_path <- file.path(DATA_DIR, "NHANES_2005_2018_corrected_PAH_design_base.csv")
dat <- readr::read_csv(source_data_path, show_col_types = FALSE, progress = FALSE)
dat$analytic_main <- as_flag(dat$analytic_main)

cycle_levels <- c("2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018")
dat <- dat %>%
  mutate(
    SEQN = as.character(SEQN),
    strata_id = factor(strata_id),
    psu_id = factor(psu_id),
    cycle = factor(as.character(cycle), levels = cycle_levels),
    sex = factor(as.character(sex), levels = c("Female", "Male")),
    race = factor(
      as.character(race),
      levels = c("Non-Hispanic White", "Non-Hispanic Black", "Mexican American", "Other Hispanic", "Other race")
    ),
    education = factor(
      as.character(education),
      levels = c("College graduate or above", "Some college/AA", "High school/GED", "Less than high school")
    ),
    smoking_status = factor(as.character(smoking_status), levels = c("Never", "Former", "Current")),
    alcohol_monthly = factor(as.character(alcohol_monthly), levels = c("No", "Yes")),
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
    pd_main_num = as.integer(pd_main_num),
    case_label = factor(if_else(pd_main_num == 1, "PD proxy case", "Non-case"), levels = c("Non-case", "PD proxy case"))
  )

main_dat <- dat %>% filter(analytic_main)
if (STRICT_VALIDATION &&
    (nrow(main_dat) != expected_reference$analytic_n ||
     sum(main_dat$pd_main_num == 1, na.rm = TRUE) != expected_reference$primary_proxy_cases)) {
  stop("Integrity gate failed: expected main N=", expected_reference$analytic_n,
       " and proxy cases=", expected_reference$primary_proxy_cases,
       "; observed N=", nrow(main_dat), ", cases=", sum(main_dat$pd_main_num == 1, na.rm = TRUE))
}

required_dag <- c("age_c10", "sex", "race4", "education2", "smoking_status", "cycle_era3", "log2_urine_creatinine")
if (any(!complete.cases(main_dat[, required_dag]))) {
  stop("Integrity gate failed: DAG variables contain missing values in analytic_main")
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
  stop("Integrity gate failed: expected survey design df=109; observed ", survey::degf(design_main))
}

empty_fit_row <- function(model, exposure, formula_text, n, cases, warning_text) {
  tibble(
    model = model,
    exposure = exposure,
    exposure_label = unname(pah_labels[[exposure]]),
    exposure_label_cn = unname(pah_labels_cn[[exposure]]),
    formula = formula_text,
    n = n,
    cases = cases,
    design_df = NA_real_,
    residual_df = NA_real_,
    ci_df = NA_real_,
    coefficients_n = NA_integer_,
    events_per_coefficient = NA_real_,
    beta = NA_real_,
    se = NA_real_,
    effect = NA_real_,
    effect_low = NA_real_,
    effect_high = NA_real_,
    p_value = NA_real_,
    converged = FALSE,
    warning = warning_text
  )
}

fit_one <- function(design, exposure, rhs, model) {
  formula_text <- paste("pd_main_num ~", exposure, "+", rhs)
  n <- nrow(design$variables)
  cases <- sum(design$variables$pd_main_num == 1, na.rm = TRUE)
  captured <- capture_warning(
    survey::svyglm(as.formula(formula_text), design = design, family = quasibinomial())
  )
  fit <- captured$value
  if (inherits(fit, "error")) {
    return(list(
      row = empty_fit_row(model, exposure, formula_text, n, cases,
                          paste(c(captured$warning, conditionMessage(fit)), collapse = "; ")),
      fit = NULL
    ))
  }
  coef_table <- summary(fit)$coefficients
  if (!exposure %in% rownames(coef_table)) {
    return(list(
      row = empty_fit_row(model, exposure, formula_text, n, cases,
                          paste0("Exposure coefficient absent; ", captured$warning)),
      fit = fit
    ))
  }
  p_col <- grep("^Pr\\(", colnames(coef_table), value = TRUE)[1]
  beta <- unname(coef_table[exposure, "Estimate"])
  se <- unname(coef_table[exposure, "Std. Error"])
  design_df <- max(1, survey::degf(design))
  residual_df <- max(1, fit$df.residual)
  tcrit <- qt(0.975, residual_df)
  coefficients_n <- sum(is.finite(coef(fit))) - 1L
  row <- tibble(
    model = model,
    exposure = exposure,
    exposure_label = unname(pah_labels[[exposure]]),
    exposure_label_cn = unname(pah_labels_cn[[exposure]]),
    formula = formula_text,
    n = n,
    cases = cases,
    design_df = design_df,
    residual_df = fit$df.residual,
    ci_df = residual_df,
    coefficients_n = coefficients_n,
    events_per_coefficient = cases / max(1, coefficients_n),
    beta = beta,
    se = se,
    effect = exp(beta),
    effect_low = exp(beta - tcrit * se),
    effect_high = exp(beta + tcrit * se),
    p_value = unname(coef_table[exposure, p_col]),
    converged = isTRUE(fit$converged),
    warning = captured$warning
  )
  list(row = row, fit = fit)
}

wald_term_p <- function(fit, term_formula) {
  if (is.null(fit)) return(NA_real_)
  result <- capture_warning(survey::regTermTest(fit, term_formula, method = "Wald"))$value
  if (inherits(result, "error")) return(NA_real_)
  as.numeric(result$p)[1]
}

model_specs <- tibble::tribble(
  ~model, ~rhs, ~interpretation,
  "Original full Model 3", original_rhs, "Original 20-parameter comparison model",
  "DAG core: quadratic age", dag_core_rhs, "Minimal causal adjustment set; creatinine excluded from causal set",
  "DAG + creatinine: linear age", dag_linear_cr_rhs, "Age functional-form comparison",
  "DAG + creatinine: quadratic age", dag_quad_cr_rhs, "Primary sparse-event robustness model",
  "DAG + creatinine: age spline df=2", dag_spline_cr_rhs, "Low-df age functional-form sensitivity"
)

log_msg("Fitting original and DAG-defined model families")
model_objects <- list()
model_comparison <- map_dfr(seq_len(nrow(model_specs)), function(i) {
  spec <- model_specs[i, ]
  map_dfr(exposure_vars, function(exposure) {
    object <- fit_one(design_main, exposure, spec$rhs, spec$model)
    model_objects[[paste(spec$model, exposure, sep = "||")]] <<- object$fit
    object$row %>% mutate(interpretation = spec$interpretation)
  })
}) %>%
  group_by(model) %>%
  mutate(fdr_p_value = safe_q(p_value)) %>%
  ungroup() %>%
  mutate(OR_95CI = fmt_ci(effect, effect_low, effect_high))
write_table(model_comparison, "TableS05_DAG_model_comparison.csv")

case_weights <- main_dat$wt_pah_14yr[main_dat$pd_main_num == 1]
all_weights <- main_dat$wt_pah_14yr
case_kish <- kish_ess(case_weights)
all_kish <- kish_ess(all_weights)

parameter_burden <- model_comparison %>%
  filter(exposure == "log2_URXP01") %>%
  transmute(
    model,
    formula,
    n,
    cases,
    coefficients_n,
    events_per_coefficient,
    all_sample_kish_ess = all_kish,
    case_weight_kish_ess = case_kish,
    kish_case_ess_per_coefficient = case_kish / coefficients_n,
    note = case_when(
      model == "Original full Model 3" ~ "Reference model from the corrected analysis",
      model == "DAG core: quadratic age" ~ "Creatinine is not counted as a causal confounder",
      model == "DAG + creatinine: quadratic age" ~ "Primary deletion and trimming model",
      TRUE ~ "Age functional-form sensitivity"
    )
  )
write_table(parameter_burden, "TableS04_DAG_model_parameter_burden.csv")

dag_protocol <- tibble::tribble(
  ~variable_group, ~coding, ~role, ~included_in_dag_core, ~rationale, ~limitation,
  "Age", "(age-50)/10 and squared term", "Confounder", TRUE, "Strong determinant of PAH patterns and PD proxy", "Quadratic form remains an approximation",
  "Sex", "Female/Male", "Confounder/proxy", TRUE, "Associated with toxicant exposure and PD", "Binary public NHANES coding does not capture gender diversity",
  "Race/ethnicity", "NH White; NH Black; Hispanic; Other", "Structural proxy", TRUE, "Captures social and environmental patterning", "Must not be interpreted as biological causation; residual structural confounding remains",
  "Education", "More than high school vs high school or less", "Lifecourse SES proxy", TRUE, "Predates most late-life PD outcomes and relates to exposure", "Category collapse trades detail for stability",
  "Smoking", "Never; Former; Current", "Confounder", TRUE, "Major PAH source and associated with PD proxy", "Self-report and coarse categories leave residual confounding",
  "Calendar period", "2005-2010; 2011-2014; 2015-2018", "Temporal confounder/proxy", TRUE, "Accounts parsimoniously for exposure and prescribing changes", "Three eras may not capture nonlinear cycle-specific changes",
  "Urine creatinine", "log2 mg/dL", "Measurement/dilution covariate", FALSE, "Evaluated as a precision and dilution adjustment, not a causal confounder", "Can depend on muscle mass and disease; adjustment may itself introduce bias",
  "BMI", "Continuous kg/m2", "Ambiguous", FALSE, "Not required in the locked minimal set", "May confound, mediate, or follow prodromal disease",
  "Alcohol", "At least monthly", "Ambiguous sensitivity covariate", FALSE, "Evaluated only in same-sample nested models", "Question wording changed and behavior may follow prodromal disease",
  "Current income", "Income-to-poverty ratio", "Ambiguous sensitivity covariate", FALSE, "Evaluated only in same-sample nested models", "Missingness and possible reverse causation through disability"
)
write_table(dag_protocol, "TableS03_posthoc_protocol_and_DAG.csv")

dag_edges <- tibble::tribble(
  ~from, ~to, ~edge_type, ~interpretation,
  "Age", "Urinary PAH", "confounding", "Age-related exposure patterning",
  "Age", "PD proxy", "confounding", "Strong age dependence of PD and medication use",
  "Sex", "Urinary PAH", "confounding", "Exposure patterning",
  "Sex", "PD proxy", "confounding", "PD sex distribution",
  "Race/ethnicity", "Education/SES", "structural", "Structural inequality proxy",
  "Race/ethnicity", "Urinary PAH", "structural", "Environmental and occupational patterning",
  "Race/ethnicity", "PD proxy", "structural", "Healthcare and diagnosis/prescribing patterning",
  "Education/SES", "Smoking", "confounding", "Health behavior patterning",
  "Education/SES", "Urinary PAH", "confounding", "Environmental and occupational patterning",
  "Education/SES", "PD proxy", "confounding", "Healthcare and disease patterning",
  "Smoking", "Urinary PAH", "confounding", "Major PAH source",
  "Smoking", "PD proxy", "confounding", "Association with PD proxy",
  "Calendar period", "Urinary PAH", "temporal", "Secular exposure changes",
  "Calendar period", "PD proxy", "temporal", "Secular prescribing/ascertainment changes",
  "Urinary PAH", "PD proxy", "target", "Cross-sectional association of interest",
  "Urine dilution", "Measured urinary PAH", "measurement", "Concentration dilution process",
  "Urine dilution", "Urine creatinine", "measurement", "Creatinine as imperfect dilution proxy"
)
write_table(dag_edges, "TableS03b_DAG_edges.csv")

age_tests <- map_dfr(exposure_vars, function(exposure) {
  fit <- model_objects[[paste("DAG + creatinine: quadratic age", exposure, sep = "||")]]
  p <- wald_term_p(fit, ~I(age_c10^2))
  row <- model_comparison %>%
    filter(model == "DAG + creatinine: quadratic age", exposure == .env$exposure)
  row %>%
    transmute(
      exposure,
      exposure_label,
      exposure_label_cn,
      n,
      cases,
      quadratic_age_Wald_p = p,
      beta_exposure = beta,
      OR_exposure = effect,
      interpretation = "One-df survey Wald test for the quadratic age term; not a test of PAH nonlinearity"
    )
}) %>%
  mutate(quadratic_age_Wald_q = safe_q(quadratic_age_Wald_p))
write_table(age_tests, "TableS06_age_function_Wald_tests.csv")

log_msg("Fitting pairwise same-sample nested alcohol and income comparisons")
nested_definitions <- tibble::tribble(
  ~covariate, ~extra_term, ~sample_label,
  "Alcohol", "alcohol_monthly", "Alcohol-complete pairwise domain",
  "Income", "INDFMPIR", "Income-complete pairwise domain"
)
nested_families <- tibble::tribble(
  ~model_family, ~base_rhs,
  "Original full structure", original_rhs,
  "DAG quadratic + creatinine", dag_quad_cr_rhs
)

nested_long_list <- list()
nested_change_list <- list()
pair_index <- 0L
for (j in seq_len(nrow(nested_definitions))) {
  nested_def <- nested_definitions[j, ]
  complete_keep <- if (nested_def$extra_term == "alcohol_monthly") {
    !is.na(design_main$variables$alcohol_monthly)
  } else {
    is.finite(design_main$variables$INDFMPIR)
  }
  pair_design <- design_main[complete_keep, ]
  for (k in seq_len(nrow(nested_families))) {
    family_def <- nested_families[k, ]
    for (exposure in exposure_vars) {
      pair_index <- pair_index + 1L
      pair_id <- sprintf("PAIR_%03d", pair_index)
      base <- fit_one(pair_design, exposure, family_def$base_rhs, "Base on identical sample")
      augmented <- fit_one(
        pair_design, exposure, paste(family_def$base_rhs, "+", nested_def$extra_term),
        paste0("Base + ", nested_def$covariate)
      )
      added_p <- wald_term_p(augmented$fit, as.formula(paste0("~", nested_def$extra_term)))
      nested_long_list[[length(nested_long_list) + 1L]] <- bind_rows(
        base$row %>% mutate(step = "Base", added_term_Wald_p = added_p),
        augmented$row %>% mutate(step = "Augmented", added_term_Wald_p = added_p)
      ) %>%
        mutate(
          pair_id = pair_id,
          covariate_added = nested_def$covariate,
          sample_label = nested_def$sample_label,
          model_family = family_def$model_family,
          .before = 1
        )
      b0 <- base$row$beta[[1]]
      b1 <- augmented$row$beta[[1]]
      nested_change_list[[length(nested_change_list) + 1L]] <- tibble(
        pair_id = pair_id,
        covariate_added = nested_def$covariate,
        sample_label = nested_def$sample_label,
        model_family = family_def$model_family,
        exposure = exposure,
        exposure_label = unname(pah_labels[[exposure]]),
        exposure_label_cn = unname(pah_labels_cn[[exposure]]),
        n = base$row$n[[1]],
        cases = base$row$cases[[1]],
        base_coefficients_n = base$row$coefficients_n[[1]],
        augmented_coefficients_n = augmented$row$coefficients_n[[1]],
        base_events_per_coefficient = base$row$events_per_coefficient[[1]],
        augmented_events_per_coefficient = augmented$row$events_per_coefficient[[1]],
        beta_base = b0,
        beta_augmented = b1,
        beta_difference = b1 - b0,
        percent_change_relative_to_abs_base = ifelse(is.finite(b0) & abs(b0) > 1e-10, 100 * (b1 - b0) / abs(b0), NA_real_),
        OR_base = base$row$effect[[1]],
        OR_augmented = augmented$row$effect[[1]],
        p_exposure_base = base$row$p_value[[1]],
        p_exposure_augmented = augmented$row$p_value[[1]],
        added_term_Wald_p = added_p,
        exact_same_sample = identical(base$row$n[[1]], augmented$row$n[[1]]) && identical(base$row$cases[[1]], augmented$row$cases[[1]])
      )
    }
  }
}
nested_long <- bind_rows(nested_long_list) %>%
  group_by(covariate_added, model_family, step) %>%
  mutate(fdr_p_value = safe_q(p_value)) %>%
  ungroup() %>%
  mutate(OR_95CI = fmt_ci(effect, effect_low, effect_high))
nested_changes <- bind_rows(nested_change_list) %>%
  group_by(covariate_added, model_family) %>%
  mutate(added_term_Wald_q_across_PAH_fits = safe_q(added_term_Wald_p)) %>%
  ungroup()
if (!all(nested_changes$exact_same_sample)) stop("Same-sample nested comparison gate failed")
write_table(nested_long, "TableS07_same_sample_nested_models.csv")
write_table(nested_changes, "TableS08_same_sample_nested_effect_changes.csv")

log_msg("Auditing survey-weight distribution and defining 1st/99th percentile trimming")
weight_probs <- c(0, 0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99, 1)
weight_quantiles <- map_dfr(c("All", "Cases", "Non-cases"), function(group_name) {
  x <- switch(
    group_name,
    All = main_dat$wt_pah_14yr,
    Cases = main_dat$wt_pah_14yr[main_dat$pd_main_num == 1],
    `Non-cases` = main_dat$wt_pah_14yr[main_dat$pd_main_num == 0]
  )
  tibble(
    record_type = "weight_quantile",
    group = group_name,
    percentile = weight_probs,
    value = as.numeric(quantile(x, probs = weight_probs, type = 7, names = FALSE)),
    n = length(x),
    cases = ifelse(group_name == "Cases", length(x), ifelse(group_name == "All", sum(main_dat$pd_main_num), 0)),
    note = "Unweighted empirical percentile of the 14-year PAH survey weight"
  )
})

q01 <- as.numeric(quantile(main_dat$wt_pah_14yr, 0.01, type = 7))
q99 <- as.numeric(quantile(main_dat$wt_pah_14yr, 0.99, type = 7))
main_trim_raw <- pmin(pmax(main_dat$wt_pah_14yr, q01), q99)
trim_scale <- sum(main_dat$wt_pah_14yr) / sum(main_trim_raw)
main_trim_scaled <- main_trim_raw * trim_scale

dat$wt_pah_14yr_trim_1_99 <- dat$wt_pah_14yr
main_position <- which(dat$analytic_main)
dat$wt_pah_14yr_trim_1_99[main_position] <- main_trim_scaled

trim_audit <- tibble(
  record_type = "trimming_summary",
  group = c("Lower tail", "Upper tail", "Overall", "Cases", "Non-cases"),
  percentile = c(0.01, 0.99, NA_real_, NA_real_, NA_real_),
  value = c(q01, q99, trim_scale, kish_ess(main_trim_scaled[main_dat$pd_main_num == 1]), kish_ess(main_trim_scaled[main_dat$pd_main_num == 0])),
  n = c(
    sum(main_dat$wt_pah_14yr < q01),
    sum(main_dat$wt_pah_14yr > q99),
    nrow(main_dat),
    sum(main_dat$pd_main_num == 1),
    sum(main_dat$pd_main_num == 0)
  ),
  cases = c(
    sum(main_dat$pd_main_num == 1 & main_dat$wt_pah_14yr < q01),
    sum(main_dat$pd_main_num == 1 & main_dat$wt_pah_14yr > q99),
    sum(main_dat$pd_main_num == 1),
    sum(main_dat$pd_main_num == 1),
    0
  ),
  note = c(
    "Weights below q01 are set to q01 before total-weight rescaling",
    "Weights above q99 are set to q99 before total-weight rescaling",
    "Value is the multiplicative rescaling factor",
    "Value is case-weight Kish ESS after trimming; descriptive only",
    "Value is non-case-weight Kish ESS after trimming; descriptive only"
  )
)
write_table(bind_rows(weight_quantiles, trim_audit), "TableS09_weight_distribution_and_trimming_audit.csv")

log_msg("Running leave-one-case sensitivity for all five PAHs")
dag_baseline <- model_comparison %>% filter(model == "DAG + creatinine: quadratic age")
baseline_beta <- setNames(dag_baseline$beta, dag_baseline$exposure)
baseline_or <- setNames(dag_baseline$effect, dag_baseline$exposure)
case_rows <- design_main$variables %>%
  as_tibble() %>%
  filter(pd_main_num == 1) %>%
  select(SEQN, cycle, psu_id, strata_id, wt_pah_14yr, all_of(exposure_vars)) %>%
  arrange(SEQN)
if (STRICT_VALIDATION &&
    (nrow(case_rows) != expected_reference$primary_proxy_cases ||
     n_distinct(case_rows$SEQN) != expected_reference$primary_proxy_cases)) {
  stop("Leave-one-case gate failed: expected ", expected_reference$primary_proxy_cases,
       " unique case identifiers")
}

loo_case_list <- vector("list", nrow(case_rows))
for (i in seq_len(nrow(case_rows))) {
  omitted <- case_rows[i, ]
  des_i <- design_main[as.character(design_main$variables$SEQN) != omitted$SEQN, ]
  rows_i <- map_dfr(exposure_vars, function(exposure) {
    result <- fit_one(des_i, exposure, dag_quad_cr_rhs, "DAG quadratic + creatinine; leave one case out")$row
    result %>%
      mutate(
        deleted_seqn = omitted$SEQN,
        deleted_cycle = as.character(omitted$cycle),
        deleted_psu_id = as.character(omitted$psu_id),
        deleted_strata_id = as.character(omitted$strata_id),
        deleted_weight = omitted$wt_pah_14yr,
        baseline_beta = baseline_beta[[exposure]],
        baseline_OR = baseline_or[[exposure]],
        delta_beta = beta - baseline_beta,
        percent_OR_change = 100 * (effect / baseline_OR - 1),
        .before = 1
      )
  }) %>%
    mutate(fdr_p_value = safe_q(p_value))
  loo_case_list[[i]] <- rows_i
  if (i %% 10L == 0L || i == nrow(case_rows)) log_msg("Leave-one-case progress: ", i, "/", nrow(case_rows))
}
leave_one_case <- bind_rows(loo_case_list) %>%
  mutate(
    deleted_weight_percentile = vapply(
      deleted_weight,
      function(x) mean(main_dat$wt_pah_14yr <= x),
      numeric(1)
    )
  )
write_table(leave_one_case, "TableS11_leave_one_case_full.csv")

leave_one_case_summary <- leave_one_case %>%
  group_by(exposure, exposure_label, exposure_label_cn) %>%
  arrange(desc(abs(delta_beta)), .by_group = TRUE) %>%
  summarise(
    omitted_cases = n(),
    baseline_beta = first(baseline_beta),
    baseline_OR = first(baseline_OR),
    OR_min = min(effect, na.rm = TRUE),
    OR_median = median(effect, na.rm = TRUE),
    OR_max = max(effect, na.rm = TRUE),
    beta_min = min(beta, na.rm = TRUE),
    beta_max = max(beta, na.rm = TRUE),
    max_abs_delta_beta = max(abs(delta_beta), na.rm = TRUE),
    max_abs_percent_OR_change = max(abs(percent_OR_change), na.rm = TRUE),
    most_influential_seqn = first(deleted_seqn),
    most_influential_cycle = first(deleted_cycle),
    most_influential_weight_percentile = first(deleted_weight_percentile),
    nominal_p_lt_0_05_count = sum(p_value < 0.05, na.rm = TRUE),
    FDR_q_lt_0_05_count = sum(fdr_p_value < 0.05, na.rm = TRUE),
    FDR_q_lt_0_05_percent = 100 * mean(fdr_p_value < 0.05, na.rm = TRUE),
    direction_same_percent = 100 * mean(sign(beta) == sign(baseline_beta), na.rm = TRUE),
    failed_fit_count = sum(!is.finite(beta)),
    .groups = "drop"
  )
write_table(leave_one_case_summary, "TableS12_leave_one_case_summary.csv")

log_msg("Computing case-level working-model diagnostics and deletion influence")
naph_fit <- model_objects[[paste("DAG + creatinine: quadratic age", "log2_URXP01", sep = "||")]]
naph_pred <- as.numeric(predict(naph_fit, type = "response"))
naph_pearson <- as.numeric(residuals(naph_fit, type = "pearson"))
naph_hat <- tryCatch(as.numeric(hatvalues(naph_fit)), error = function(e) rep(NA_real_, nrow(design_main$variables)))
naph_cook <- tryCatch(as.numeric(cooks.distance(naph_fit)), error = function(e) rep(NA_real_, nrow(design_main$variables)))
working_diag <- design_main$variables %>%
  as_tibble() %>%
  transmute(
    SEQN = as.character(SEQN),
    predicted_probability_working = naph_pred,
    pearson_residual_working = naph_pearson,
    leverage_working = naph_hat,
    cooks_distance_working = naph_cook
  )
naph_case_delete <- leave_one_case %>%
  filter(exposure == "log2_URXP01") %>%
  select(
    SEQN = deleted_seqn,
    naph_leave_one_case_OR = effect,
    naph_leave_one_case_p = p_value,
    naph_leave_one_case_q = fdr_p_value,
    naph_delta_beta = delta_beta,
    naph_percent_OR_change = percent_OR_change
  )
case_influence <- case_rows %>%
  mutate(
    weight_percentile = vapply(wt_pah_14yr, function(x) mean(main_dat$wt_pah_14yr <= x), numeric(1)),
    above_95th_weight = wt_pah_14yr > as.numeric(quantile(main_dat$wt_pah_14yr, 0.95)),
    above_99th_weight = wt_pah_14yr > q99,
    normalized_weight_to_main_mean = wt_pah_14yr / mean(main_dat$wt_pah_14yr)
  ) %>%
  left_join(working_diag, by = "SEQN") %>%
  left_join(naph_case_delete, by = "SEQN") %>%
  arrange(desc(abs(naph_delta_beta)))
write_table(case_influence, "TableS10_case_influence_diagnostics.csv")

log_msg("Running leave-one-PSU perturbation for 1-hydroxynaphthalene")
psu_inventory <- design_main$variables %>%
  as_tibble() %>%
  group_by(psu_id, strata_id) %>%
  summarise(
    deleted_n = n(),
    deleted_cases = sum(pd_main_num == 1),
    deleted_weight_sum = sum(wt_pah_14yr),
    deleted_weight_share_percent = 100 * deleted_weight_sum / sum(main_dat$wt_pah_14yr),
    .groups = "drop"
  ) %>%
  arrange(as.character(psu_id))

loo_psu_list <- vector("list", nrow(psu_inventory))
for (i in seq_len(nrow(psu_inventory))) {
  omitted <- psu_inventory[i, ]
  des_i <- design_main[as.character(design_main$variables$psu_id) != as.character(omitted$psu_id), ]
  result <- fit_one(
    des_i, "log2_URXP01", dag_quad_cr_rhs,
    "DAG quadratic + creatinine; leave one PSU out"
  )$row
  loo_psu_list[[i]] <- result %>%
    mutate(
      deleted_psu_id = as.character(omitted$psu_id),
      deleted_strata_id = as.character(omitted$strata_id),
      deleted_n = omitted$deleted_n,
      deleted_cases = omitted$deleted_cases,
      deleted_weight_sum = omitted$deleted_weight_sum,
      deleted_weight_share_percent = omitted$deleted_weight_share_percent,
      baseline_beta = baseline_beta[["log2_URXP01"]],
      baseline_OR = baseline_or[["log2_URXP01"]],
      delta_beta = beta - baseline_beta,
      percent_OR_change = 100 * (effect / baseline_OR - 1),
      lonely_psu_variance_method = "survey.lonely.psu=adjust; use as coefficient perturbation diagnostic",
      .before = 1
    )
  if (i %% 20L == 0L || i == nrow(psu_inventory)) log_msg("Leave-one-PSU progress: ", i, "/", nrow(psu_inventory))
}
leave_one_psu <- bind_rows(loo_psu_list)
write_table(leave_one_psu, "TableS13_leave_one_PSU_naphthalene_full.csv")

leave_one_psu_summary <- leave_one_psu %>%
  arrange(desc(abs(delta_beta))) %>%
  summarise(
    observed_PSU_count = n(),
    baseline_beta = first(baseline_beta),
    baseline_OR = first(baseline_OR),
    OR_min = min(effect, na.rm = TRUE),
    OR_median = median(effect, na.rm = TRUE),
    OR_max = max(effect, na.rm = TRUE),
    max_abs_delta_beta = max(abs(delta_beta), na.rm = TRUE),
    max_abs_percent_OR_change = max(abs(percent_OR_change), na.rm = TRUE),
    most_influential_psu = first(deleted_psu_id),
    most_influential_stratum = first(deleted_strata_id),
    cases_in_most_influential_psu = first(deleted_cases),
    weight_share_most_influential_percent = first(deleted_weight_share_percent),
    nominal_p_lt_0_05_count = sum(p_value < 0.05, na.rm = TRUE),
    nominal_p_lt_0_05_percent = 100 * mean(p_value < 0.05, na.rm = TRUE),
    direction_same_percent = 100 * mean(sign(beta) == sign(baseline_beta), na.rm = TRUE),
    failed_fit_count = sum(!is.finite(beta)),
    variance_caveat = "Deleting one PSU leaves a singleton in its stratum; lonely-PSU adjustment is used. Point-estimate spread is a stress test, not a valid replacement variance estimator."
  )
write_table(leave_one_psu_summary, "TableS14_leave_one_PSU_naphthalene_summary.csv")

log_msg("Fitting 1st/99th percentile weight-trimming sensitivity")
design_trim_all <- survey::svydesign(
  ids = ~psu_id,
  strata = ~strata_id,
  weights = ~wt_pah_14yr_trim_1_99,
  data = dat,
  nest = TRUE
)
design_trim_main <- subset(design_trim_all, analytic_main)

trimmed_models <- map_dfr(exposure_vars, function(exposure) {
  fit_one(design_trim_main, exposure, dag_quad_cr_rhs, "DAG quadratic + creatinine; weights trimmed 1st/99th")$row
}) %>%
  mutate(fdr_p_value = safe_q(p_value), weight_scheme = "Trimmed 1st/99th")
untrimmed_models <- dag_baseline %>% mutate(weight_scheme = "Original weights")
weight_trimming_models <- bind_rows(untrimmed_models, trimmed_models) %>%
  group_by(weight_scheme) %>%
  mutate(fdr_p_value = safe_q(p_value)) %>%
  ungroup() %>%
  group_by(exposure) %>%
  mutate(
    untrimmed_beta = beta[weight_scheme == "Original weights"][1],
    untrimmed_OR = effect[weight_scheme == "Original weights"][1],
    delta_beta_vs_untrimmed = beta - untrimmed_beta,
    percent_OR_change_vs_untrimmed = 100 * (effect / untrimmed_OR - 1)
  ) %>%
  ungroup() %>%
  mutate(OR_95CI = fmt_ci(effect, effect_low, effect_high))
write_table(weight_trimming_models, "TableS15_weight_trimming_models.csv")

# Publication graphics ---------------------------------------------------------
COL_BLUE <- "#6A9FD1"
COL_BLUE_LIGHT <- "#B6D4EC"
COL_BLUE_DARK <- "#315F89"
COL_PINK <- "#DF8EA6"
COL_PINK_LIGHT <- "#EFC1CE"
COL_PINK_DARK <- "#A24F69"
COL_NEUTRAL <- "#565656"
COL_GRAY <- "#D9D9D9"
LINE_05PT <- 0.5 * 25.4 / 72

theme_pub <- function(base_size = 9.5) {
  theme_bw(base_size = base_size, base_family = "Times New Roman") +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.grid.major = element_line(color = "#E8E8E8", linewidth = LINE_05PT * 0.75),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = LINE_05PT),
      axis.line = element_line(color = "black", linewidth = LINE_05PT),
      axis.ticks = element_line(color = "black", linewidth = LINE_05PT),
      strip.background = element_rect(fill = "white", color = "black", linewidth = LINE_05PT),
      strip.text = element_text(face = "bold", family = "Times New Roman"),
      legend.key = element_blank(),
      legend.background = element_blank(),
      text = element_text(family = "Times New Roman", color = "black"),
      plot.tag = element_text(face = "bold", family = "Times New Roman", size = 11)
    )
}

save_plot <- function(plot, stem, width, height) {
  png_path <- file.path(FIGURE_DIR, paste0(stem, ".png"))
  tiff_path <- file.path(FIGURE_DIR, paste0(stem, ".tiff"))
  pdf_path <- file.path(FIGURE_DIR, paste0(stem, ".pdf"))
  ggsave(png_path, plot = plot, device = ragg::agg_png, width = width, height = height, units = "in", dpi = 300, bg = "white")
  ggsave(tiff_path, plot = plot, device = ragg::agg_tiff, width = width, height = height, units = "in", dpi = 600, compression = "lzw", bg = "white")
  ggsave(pdf_path, plot = plot, device = grDevices::cairo_pdf, width = width, height = height, units = "in", bg = "white", family = "Times New Roman")
}

log_msg("Rendering Figures 13-19")

dag_nodes <- tibble::tribble(
  ~node, ~x, ~y, ~group,
  "Age", 0, 4.2, "adjust",
  "Sex", 0, 3.4, "adjust",
  "Race/ethnicity\n(structural proxy)", 0, 2.6, "adjust",
  "Education/SES", 0, 1.8, "adjust",
  "Smoking", 0, 1.0, "adjust",
  "Calendar period", 0, 0.2, "adjust",
  "Urinary PAH", 2.5, 2.7, "exposure",
  "PD prescription\nproxy", 5.0, 2.7, "outcome",
  "Urine creatinine", 2.5, 0.8, "measurement",
  "BMI / alcohol / income", 5.0, 0.8, "excluded"
)
dag_plot_edges <- bind_rows(
  expand_grid(from = c("Age", "Sex", "Race/ethnicity\n(structural proxy)", "Education/SES", "Smoking", "Calendar period"), to = "Urinary PAH"),
  expand_grid(from = c("Age", "Sex", "Race/ethnicity\n(structural proxy)", "Education/SES", "Smoking", "Calendar period"), to = "PD prescription\nproxy"),
  tibble(from = "Urinary PAH", to = "PD prescription\nproxy"),
  tibble(from = "Urine creatinine", to = "Urinary PAH")
) %>%
  left_join(dag_nodes %>% select(from = node, x_from = x, y_from = y), by = "from") %>%
  left_join(dag_nodes %>% select(to = node, x_to = x, y_to = y), by = "to") %>%
  mutate(edge_group = case_when(
    from == "Urinary PAH" ~ "target",
    from == "Urine creatinine" ~ "measurement",
    TRUE ~ "adjust"
  ))

p_dag <- ggplot() +
  geom_segment(
    data = dag_plot_edges,
    aes(x = x_from + 0.22, y = y_from, xend = x_to - 0.35, yend = y_to, linetype = edge_group),
    color = COL_NEUTRAL, linewidth = LINE_05PT,
    arrow = grid::arrow(length = grid::unit(0.10, "inches"), type = "closed")
  ) +
  geom_label(
    data = dag_nodes,
    aes(x = x, y = y, label = node, fill = group),
    family = "Times New Roman", size = 3.0, label.size = LINE_05PT,
    label.padding = grid::unit(0.14, "lines")
  ) +
  scale_fill_manual(values = c(
    adjust = COL_BLUE_LIGHT, exposure = COL_PINK, outcome = COL_BLUE,
    measurement = COL_PINK_LIGHT, excluded = "white"
  ), guide = "none") +
  scale_linetype_manual(values = c(adjust = "solid", target = "solid", measurement = "dashed"), guide = "none") +
  coord_cartesian(xlim = c(-0.8, 5.9), ylim = c(-0.25, 4.65), clip = "off") +
  theme_void(base_family = "Times New Roman") +
  theme(plot.margin = margin(8, 8, 8, 8), plot.tag = element_text(face = "bold", size = 11))

burden_plot_data <- parameter_burden %>%
  mutate(model_short = recode(
    model,
    `Original full Model 3` = "Original full",
    `DAG core: quadratic age` = "DAG core",
    `DAG + creatinine: linear age` = "DAG + Cr, linear age",
    `DAG + creatinine: quadratic age` = "DAG + Cr, quadratic age",
    `DAG + creatinine: age spline df=2` = "DAG + Cr, age spline"
  )) %>%
  mutate(model_short = factor(model_short, levels = rev(model_short)))
p_burden <- ggplot(burden_plot_data, aes(x = coefficients_n, y = model_short, fill = events_per_coefficient >= 8)) +
  geom_col(width = 0.62, color = "black", linewidth = LINE_05PT) +
  geom_text(aes(label = paste0("k=", coefficients_n, "; cases/k=", sprintf("%.2f", events_per_coefficient))),
            hjust = -0.03, family = "Times New Roman", size = 3.0) +
  scale_fill_manual(values = c(`TRUE` = COL_BLUE, `FALSE` = COL_PINK), guide = "none") +
  scale_x_continuous(limits = c(0, max(burden_plot_data$coefficients_n) * 1.65), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Non-intercept coefficients", y = NULL) + theme_pub()

fig13 <- (p_dag | p_burden) + plot_annotation(tag_levels = "A")
save_plot(fig13, "Figure13_DAG_and_parameter_burden", 14, 6.4)

model_palette <- c(
  "Original full Model 3" = COL_NEUTRAL,
  "DAG core: quadratic age" = COL_BLUE_DARK,
  "DAG + creatinine: linear age" = COL_BLUE,
  "DAG + creatinine: quadratic age" = COL_PINK_DARK,
  "DAG + creatinine: age spline df=2" = COL_PINK
)
comparison_plot <- model_comparison %>%
  mutate(
    exposure_label = factor(exposure_label, levels = unname(pah_labels)),
    model = factor(model, levels = model_specs$model)
  )
p_model_compare <- ggplot(comparison_plot, aes(x = effect, y = model, color = model)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.13, linewidth = LINE_05PT) +
  geom_point(aes(fill = fdr_p_value < 0.05), shape = 21, size = 2.2, stroke = LINE_05PT) +
  facet_wrap(~exposure_label, scales = "free_x", ncol = 3) +
  scale_x_log10() +
  scale_color_manual(values = model_palette, guide = "none") +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = "white"), guide = "none") +
  labs(x = "Survey-weighted odds ratio per doubling", y = NULL) + theme_pub()

p_age_test <- age_tests %>%
  mutate(neglog10p = -log10(pmax(quadratic_age_Wald_p, .Machine$double.xmin))) %>%
  ggplot(aes(x = neglog10p, y = reorder(exposure_label, neglog10p), fill = quadratic_age_Wald_p < 0.05)) +
  geom_col(width = 0.62, color = "black", linewidth = LINE_05PT) +
  geom_vline(xintercept = -log10(0.05), linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = COL_BLUE), guide = "none") +
  labs(x = expression(-log[10](P)~"for quadratic age term"), y = NULL) + theme_pub()

fig14 <- (p_model_compare / p_age_test) +
  plot_layout(heights = c(2.1, 1)) +
  plot_annotation(tag_levels = "A")
save_plot(fig14, "Figure14_DAG_and_age_function_models", 13.5, 10)

nested_heat <- nested_changes %>%
  mutate(
    comparison = paste(covariate_added, if_else(model_family == "Original full structure", "Original", "DAG"), sep = "\n"),
    exposure_label = factor(exposure_label, levels = rev(unname(pah_labels)))
  )
p_nested_heat <- ggplot(nested_heat, aes(x = comparison, y = exposure_label, fill = beta_difference)) +
  geom_tile(color = "white", linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%+.3f", beta_difference)), family = "Times New Roman", size = 3.0) +
  scale_fill_gradient2(low = COL_BLUE_DARK, mid = "white", high = COL_PINK_DARK,
                       midpoint = 0, name = expression(Delta*beta)) +
  labs(x = NULL, y = NULL) + theme_pub()

nested_naph <- nested_long %>%
  filter(exposure == "log2_URXP01") %>%
  mutate(
    comparison = paste(covariate_added, model_family, sep = "\n"),
    step = factor(step, levels = c("Base", "Augmented"))
  )
p_nested_naph <- ggplot(nested_naph, aes(x = step, y = effect, group = comparison, color = covariate_added)) +
  geom_hline(yintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_line(linewidth = LINE_05PT) +
  geom_errorbar(aes(ymin = effect_low, ymax = effect_high), width = 0.08, linewidth = LINE_05PT) +
  geom_point(size = 2.0) +
  facet_wrap(~comparison, ncol = 2) +
  scale_color_manual(values = c(Alcohol = COL_BLUE_DARK, Income = COL_PINK_DARK), guide = "none") +
  labs(x = NULL, y = "1-hydroxynaphthalene odds ratio") + theme_pub()

nested_burden <- nested_changes %>%
  filter(exposure == "log2_URXP01") %>%
  mutate(comparison = paste(covariate_added, if_else(model_family == "Original full structure", "Original", "DAG"), sep = "\n")) %>%
  select(comparison, base_events_per_coefficient, augmented_events_per_coefficient) %>%
  pivot_longer(-comparison, names_to = "step", values_to = "events_per_coefficient") %>%
  mutate(step = recode(step, base_events_per_coefficient = "Base", augmented_events_per_coefficient = "Augmented"))
p_nested_burden <- ggplot(nested_burden, aes(x = comparison, y = events_per_coefficient, fill = step)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62, color = "black", linewidth = LINE_05PT) +
  geom_hline(yintercept = 5, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  scale_fill_manual(values = c(Base = COL_BLUE, Augmented = COL_PINK), name = NULL) +
  labs(x = NULL, y = "Cases per coefficient") + theme_pub() +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")

fig15 <- (p_nested_heat | p_nested_naph | p_nested_burden) +
  plot_layout(widths = c(1.35, 1, 0.85)) +
  plot_annotation(tag_levels = "A")
save_plot(fig15, "Figure15_same_sample_nested_models", 16, 6.7)

weight_plot_data <- main_dat %>% mutate(log10_weight = log10(wt_pah_14yr))
p_weight_dist <- ggplot(weight_plot_data, aes(x = log10_weight)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40, fill = COL_BLUE_LIGHT, color = "black", linewidth = LINE_05PT) +
  geom_density(color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_rug(data = filter(weight_plot_data, pd_main_num == 1), color = COL_PINK_DARK, sides = "b", linewidth = LINE_05PT) +
  geom_vline(xintercept = log10(c(q01, q99)), linetype = 2, color = COL_PINK_DARK, linewidth = LINE_05PT) +
  labs(x = expression(log[10]("14-year PAH survey weight")), y = "Density") + theme_pub()

case_plot_data <- case_influence %>%
  mutate(label_top = if_else(rank(-abs(naph_delta_beta), ties.method = "first") <= 6, SEQN, NA_character_))
p_case_weight_influence <- ggplot(case_plot_data, aes(x = weight_percentile * 100, y = abs(naph_delta_beta))) +
  geom_vline(xintercept = c(95, 99), linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_point(aes(fill = above_99th_weight, size = abs(pearson_residual_working)), shape = 21, color = COL_PINK_DARK, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = label_top), family = "Times New Roman", size = 2.7, max.overlaps = Inf, min.segment.length = 0) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = COL_BLUE_LIGHT), guide = "none") +
  scale_size_continuous(range = c(1.5, 4.5), name = "|Pearson residual|\n(working model)") +
  labs(x = "Survey-weight percentile among analytic participants", y = expression(abs(Delta*beta)["leave-one-case"])) +
  theme_pub() + theme(legend.position = "bottom")

p_case_residual <- ggplot(case_plot_data, aes(x = predicted_probability_working, y = pearson_residual_working)) +
  geom_hline(yintercept = 0, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_point(aes(fill = abs(naph_delta_beta)), shape = 21, color = COL_BLUE_DARK, size = 2.1) +
  ggrepel::geom_text_repel(aes(label = label_top), family = "Times New Roman", size = 2.7, max.overlaps = Inf, min.segment.length = 0) +
  scale_fill_gradient(low = COL_BLUE_LIGHT, high = COL_PINK_DARK, name = expression(abs(Delta*beta))) +
  labs(x = "Predicted probability (working model)", y = "Pearson residual (working model)") +
  theme_pub() + theme(legend.position = "bottom")

fig16 <- (p_weight_dist | p_case_weight_influence | p_case_residual) + plot_annotation(tag_levels = "A")
save_plot(fig16, "Figure16_case_weight_and_influence_diagnostics", 16, 5.8)

loo_case_range <- leave_one_case_summary %>%
  mutate(exposure_label = factor(exposure_label, levels = rev(unname(pah_labels))))
p_loo_case_range <- ggplot(loo_case_range, aes(y = exposure_label)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = OR_min, xmax = OR_max), height = 0.13, color = COL_BLUE_DARK, linewidth = LINE_05PT) +
  geom_point(aes(x = baseline_OR), shape = 21, fill = COL_PINK, color = COL_PINK_DARK, size = 2.5) +
  scale_x_log10() +
  labs(x = "Range after deleting one proxy case; dot = full-sample OR", y = NULL) + theme_pub()

top_case_ids <- leave_one_case %>%
  group_by(deleted_seqn) %>%
  summarise(max_abs_delta = max(abs(delta_beta), na.rm = TRUE), .groups = "drop") %>%
  slice_max(max_abs_delta, n = 20, with_ties = FALSE) %>%
  pull(deleted_seqn)
loo_case_heat <- leave_one_case %>%
  filter(deleted_seqn %in% top_case_ids) %>%
  mutate(
    deleted_seqn = factor(deleted_seqn, levels = rev(top_case_ids)),
    exposure_label = factor(exposure_label, levels = unname(pah_labels))
  )
p_loo_case_heat <- ggplot(loo_case_heat, aes(x = exposure_label, y = deleted_seqn, fill = delta_beta)) +
  geom_tile(color = "white", linewidth = LINE_05PT) +
  scale_fill_gradient2(low = COL_BLUE_DARK, mid = "white", high = COL_PINK_DARK, midpoint = 0, name = expression(Delta*beta)) +
  labs(x = NULL, y = "Deleted public NHANES SEQN") +
  theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1))

p_loo_case_q <- ggplot(loo_case_range, aes(x = FDR_q_lt_0_05_percent, y = exposure_label)) +
  geom_col(width = 0.62, fill = COL_BLUE, color = "black", linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%.1f%%", FDR_q_lt_0_05_percent)), hjust = -0.05, family = "Times New Roman", size = 3.0) +
  scale_x_continuous(limits = c(0, 108), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = "Leave-one-case runs with within-run FDR q < 0.05", y = NULL) + theme_pub()

fig17 <- ((p_loo_case_range | p_loo_case_q) / p_loo_case_heat) +
  plot_layout(heights = c(0.8, 1.7)) +
  plot_annotation(tag_levels = "A")
save_plot(fig17, "Figure17_leave_one_case_sensitivity", 14.5, 10)

psu_plot_data <- leave_one_psu %>%
  arrange(effect) %>%
  mutate(order = row_number(), label_top = if_else(rank(-abs(delta_beta), ties.method = "first") <= 6, deleted_psu_id, NA_character_))
p_psu_order <- ggplot(psu_plot_data, aes(x = order, y = effect, color = factor(pmin(deleted_cases, 2)))) +
  geom_hline(yintercept = baseline_or[["log2_URXP01"]], color = COL_PINK_DARK, linewidth = LINE_05PT) +
  geom_hline(yintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_point(size = 1.7) +
  scale_color_manual(values = c(`0` = COL_BLUE_DARK, `1` = COL_PINK, `2` = COL_PINK_DARK), name = "Proxy cases\nin deleted PSU") +
  labs(x = "PSUs ordered by leave-one-PSU estimate", y = "1-hydroxynaphthalene OR") +
  theme_pub() + theme(legend.position = "bottom")

p_psu_weight <- ggplot(psu_plot_data, aes(x = deleted_weight_share_percent, y = abs(delta_beta))) +
  geom_point(aes(fill = deleted_cases > 0), shape = 21, color = COL_BLUE_DARK, size = 2.0) +
  ggrepel::geom_text_repel(aes(label = label_top), family = "Times New Roman", size = 2.6, max.overlaps = Inf, min.segment.length = 0) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = COL_BLUE_LIGHT), name = "Deleted PSU\ncontains case") +
  labs(x = "Deleted PSU share of analytic survey weight (%)", y = expression(abs(Delta*beta)["leave-one-PSU"])) +
  theme_pub() + theme(legend.position = "bottom")

p_psu_hist <- ggplot(psu_plot_data, aes(x = percent_OR_change)) +
  geom_histogram(bins = 35, fill = COL_BLUE_LIGHT, color = "black", linewidth = LINE_05PT) +
  geom_vline(xintercept = 0, color = COL_PINK_DARK, linewidth = LINE_05PT) +
  labs(x = "OR change after deleting one PSU (%)", y = "PSU count") + theme_pub()

fig18 <- (p_psu_order | p_psu_weight | p_psu_hist) + plot_annotation(tag_levels = "A")
save_plot(fig18, "Figure18_leave_one_PSU_sensitivity", 16, 5.8)

trim_plot_data <- weight_trimming_models %>%
  mutate(
    exposure_label = factor(exposure_label, levels = rev(unname(pah_labels))),
    weight_scheme = factor(weight_scheme, levels = c("Original weights", "Trimmed 1st/99th"))
  )
p_trim_forest <- ggplot(trim_plot_data, aes(x = effect, y = exposure_label, color = weight_scheme)) +
  geom_vline(xintercept = 1, linetype = 2, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_errorbarh(aes(xmin = effect_low, xmax = effect_high), height = 0.08,
                 position = position_dodge(width = 0.5), linewidth = LINE_05PT) +
  geom_point(position = position_dodge(width = 0.5), size = 2.0) +
  scale_x_log10() +
  scale_color_manual(values = c("Original weights" = COL_BLUE_DARK, "Trimmed 1st/99th" = COL_PINK_DARK), name = NULL) +
  labs(x = "Survey-weighted odds ratio per doubling", y = NULL) +
  theme_pub() + theme(legend.position = "bottom")

trim_change <- trim_plot_data %>% filter(weight_scheme == "Trimmed 1st/99th")
p_trim_change <- ggplot(trim_change, aes(x = percent_OR_change_vs_untrimmed, y = exposure_label, fill = percent_OR_change_vs_untrimmed >= 0)) +
  geom_col(width = 0.62, color = "black", linewidth = LINE_05PT) +
  geom_vline(xintercept = 0, color = COL_NEUTRAL, linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%+.2f%%", percent_OR_change_vs_untrimmed)),
            hjust = ifelse(trim_change$percent_OR_change_vs_untrimmed >= 0, -0.05, 1.05),
            family = "Times New Roman", size = 3.0) +
  scale_fill_manual(values = c(`TRUE` = COL_PINK, `FALSE` = COL_BLUE), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.20, 0.25))) +
  labs(x = "OR change after 1st/99th percentile trimming", y = NULL) + theme_pub()

ess_plot <- tibble(
  group = rep(c("All participants", "Proxy cases", "Non-cases"), each = 2),
  weight_scheme = rep(c("Original", "Trimmed 1st/99th"), 3),
  ESS = c(
    kish_ess(main_dat$wt_pah_14yr), kish_ess(main_trim_scaled),
    kish_ess(main_dat$wt_pah_14yr[main_dat$pd_main_num == 1]), kish_ess(main_trim_scaled[main_dat$pd_main_num == 1]),
    kish_ess(main_dat$wt_pah_14yr[main_dat$pd_main_num == 0]), kish_ess(main_trim_scaled[main_dat$pd_main_num == 0])
  )
)
p_trim_ess <- ggplot(ess_plot, aes(x = group, y = ESS, fill = weight_scheme)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62, color = "black", linewidth = LINE_05PT) +
  geom_text(aes(label = sprintf("%.1f", ESS)), position = position_dodge(width = 0.7), vjust = -0.2,
            family = "Times New Roman", size = 2.8) +
  scale_fill_manual(values = c(Original = COL_BLUE, `Trimmed 1st/99th` = COL_PINK), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Kish effective sample size (descriptive)") +
  theme_pub() + theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")

fig19 <- (p_trim_forest | p_trim_change | p_trim_ess) + plot_annotation(tag_levels = "A")
save_plot(fig19, "Figure19_weight_trimming_sensitivity", 16, 6.2)

warning_audit <- bind_rows(
  model_comparison %>% transmute(source = "DAG model comparison", model, exposure, warning),
  nested_long %>% transmute(source = "Same-sample nested", model, exposure, warning),
  leave_one_case %>% transmute(source = "Leave one case", model, exposure, warning),
  leave_one_psu %>% transmute(source = "Leave one PSU", model, exposure, warning),
  weight_trimming_models %>% transmute(source = "Weight trimming", model, exposure, warning)
) %>%
  filter(!is.na(warning) & warning != "")
write_table(warning_audit, "TableS16_sparse_sensitivity_warning_audit.csv")

writeLines(capture.output(sessionInfo()), file.path(AUDIT_DIR, "R_sessionInfo_sparse_sensitivity.txt"), useBytes = TRUE)

critical_results <- list(
  created = as.character(Sys.time()),
  protocol_file = PROTOCOL_FILE,
  post_hoc_result_aware = TRUE,
  analytic_n = nrow(main_dat),
  proxy_cases = sum(main_dat$pd_main_num),
  design_df = survey::degf(design_main),
  observed_psu = n_distinct(main_dat$psu_id),
  original_coefficients = parameter_burden$coefficients_n[parameter_burden$model == "Original full Model 3"],
  dag_primary_coefficients = parameter_burden$coefficients_n[parameter_burden$model == "DAG + creatinine: quadratic age"],
  original_cases_per_coefficient = parameter_burden$events_per_coefficient[parameter_burden$model == "Original full Model 3"],
  dag_primary_cases_per_coefficient = parameter_burden$events_per_coefficient[parameter_burden$model == "DAG + creatinine: quadratic age"],
  case_weight_kish_ess = case_kish,
  dag_primary_results = dag_baseline %>%
    select(exposure_label, exposure_label_cn, effect, effect_low, effect_high, p_value, fdr_p_value) %>%
    as.data.frame(),
  leave_one_case_summary = leave_one_case_summary %>% as.data.frame(),
  leave_one_psu_summary = leave_one_psu_summary %>% as.data.frame(),
  weight_trim_thresholds = list(q01 = q01, q99 = q99, rescale = trim_scale),
  warning_rows = nrow(warning_audit),
  ethics = c(
    "Prescription proxy is not diagnosed Parkinson disease.",
    "The sensitivity plan was locked before this supplement was fitted but after the original result was known.",
    "Deletion and trimming analyses assess numerical stability; they do not repair outcome misclassification or establish causality."
  )
)
write_json(
  critical_results,
  file.path(AUDIT_DIR, "sparse_event_sensitivity_critical_results.json"),
  pretty = TRUE, auto_unbox = TRUE, na = "null"
)

manifest <- list(
  created = as.character(Sys.time()),
  root = ROOT,
  r_version = R.version.string,
  script = SCRIPT_FILE,
  source_data = normalizePath(source_data_path, winslash = "/"),
  protocol = normalizePath(PROTOCOL_FILE, winslash = "/"),
  new_tables = list.files(TABLE_DIR, pattern = "^TableS(0[3-9]|1[0-6]).*\\.csv$", full.names = TRUE),
  new_figures = list.files(FIGURE_DIR, pattern = "^Figure1[3-9]_.*\\.(png|tiff|pdf)$", full.names = TRUE),
  analysis_complete_marker = ANALYSIS_COMPLETE,
  limitations = protocol_core$inference_limits
)
write_json(
  manifest,
  file.path(AUDIT_DIR, "sparse_event_sensitivity_manifest.json"),
  pretty = TRUE, auto_unbox = TRUE
)

writeLines(
  c(
    "SPARSE SENSITIVITY ANALYSIS COMPLETE",
    paste0("completed=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
    "report_and_visual_QA_pending=true"
  ),
  ANALYSIS_COMPLETE
)
log_msg("Sparse-event, influence, and weight-trimming sensitivity analysis complete")
