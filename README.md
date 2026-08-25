# NHANES PAH–Antiparkinson Medication Proxy Survey Analysis Workflow

This repository contains reproducible R code for acquiring public NHANES data
and analyzing urinary polycyclic aromatic hydrocarbons (PAHs) in relation to an
antiparkinson-medication prescription proxy. The repository is code-only;
raw XPT files, derived datasets, tables, figures, audit files, logs, and local R
libraries are generated at runtime and excluded from version control.

Copyright (c) 2026 Cao Zhuohua. Repository code is released under the MIT
License. NHANES data remain subject to CDC/NCHS terms.

## Scope

The workflow covers NHANES 2005–2006 through 2017–2018, comprising seven
two-year survey cycles and five urinary PAH metabolites. The primary analysis
uses the NHANES complex survey design and survey-weighted cross-sectional
regression.

The primary outcome is derived from the official `RXQ_DRUG` lookup and
`RXQ_RX` prescription records:

- **Primary proxy:** any drug-level or ingredient-level second-category field
  equal to `ANTIPARKINSON AGENTS`.
- **Drug-level sensitivity:** the drug-level second-category field alone equals
  `ANTIPARKINSON AGENTS`.
- **Dopaminergic sensitivity:** the drug-level third-category field identifies
  `DOPAMINERGIC ANTIPARKINSONISM`.

The outcome is therefore a prescription-based antiparkinson medication proxy,
not a clinically adjudicated Parkinson disease diagnosis.

## Reference Cohort Construction

The validated reference run produced the following unweighted counts:

| Layer | Participants | Primary proxy cases |
|---|---:|---:|
| Seven-cycle DEMO source population | 70,190 | 477 |
| Adults aged 20 years or older | 39,749 | 417 |
| Adult PAH/design-eligible domain | 12,513 | 133 |
| Reliable prescription records | 12,371 | 131 |
| Five PAHs complete | 11,655 | 110 |
| Urine creatinine complete | 11,650 | 110 |
| Main complete-case regression domain | 11,512 | 107 |

The workflow reconstructs these denominators directly from the public NHANES
files. Set `NHANES_PD_STRICT_VALIDATION=true` to check the main analytic-domain
size, proxy-case count, and survey-design degrees of freedom against the
validated reference run.

## Repository Layout

```text
R/
  00_config.R                          portable paths, cycles, options
  01_nhanes_acquisition_helpers.R      CDC downloader and drug classification
  02_download_nhanes_data.R            download and validate public XPT files
  03_run_primary_analysis.R            primary survey analysis and sensitivities
  04_run_sparse_event_sensitivity.R    sparse-event and influence diagnostics
  05_run_temporal_effect_modification.R calendar-time interaction analyses
  99_install_dependencies.R            install R dependencies
scripts/
  run_all.R                             end-to-end entry point
README.md
LICENSE
CITATION.cff
.gitignore
```

## Requirements

- R 4.3 or later. The workflow was developed with R 4.3.2 and syntax-checked
  with R 4.6.1.
- Internet access to official CDC/NCHS NHANES XPT endpoints for initial data
  acquisition.
- Local storage for runtime datasets and analysis outputs.

Install the required packages into the repository-local library:

```powershell
Rscript --vanilla R/99_install_dependencies.R
```

The installer uses CRAN and includes `haven`, `dplyr`, `tidyr`, `purrr`,
`readr`, `stringr`, `forcats`, `tibble`, `survey`, `ggplot2`, `patchwork`,
`scales`, `ggrepel`, `ragg`, `jsonlite`, `digest`, and `systemfonts`.

## Run The Workflow

From the repository root:

```powershell
Rscript --vanilla scripts/run_all.R
```

Stages can also be run separately:

```powershell
Rscript --vanilla R/02_download_nhanes_data.R
Rscript --vanilla R/03_run_primary_analysis.R
Rscript --vanilla R/04_run_sparse_event_sensitivity.R
Rscript --vanilla R/05_run_temporal_effect_modification.R
```

## Runtime Outputs

The workflow creates the following ignored directories:

```text
data/raw/          cycle-specific DEMO, PAH, RXQ_RX, SMQ, ALQ, BMX XPT files
data/supplement/   ALB_CR_I and ALB_CR_J XPT files
data/lookup/       official RXQ_DRUG.XPT
data/derived/      survey-design and analytic datasets
results/tables/    CSV analysis tables
results/figures/   analysis figures
results/audit/     manifests, protocols, checks, and session information
results/logs/      runtime logs
```

The acquisition stage validates the SAS XPORT signature and records source
URLs, file sizes, and SHA-256 hashes when `digest` is available. Invalid or
incomplete downloads stop the workflow.

## Portable Configuration

The project root is inferred from the script location. To use an external
runtime directory, set:

```powershell
$env:NHANES_PD_REPO_ROOT = "<runtime-directory>"
$env:NHANES_PD_R_LIB = "<R-library-directory>"
Rscript --vanilla scripts/run_all.R
```

Optional controls:

- `NHANES_PD_FORCE_DOWNLOAD=true` re-downloads official XPT files.
- `NHANES_PD_STRICT_VALIDATION=true` enables reference-run integrity checks.
- `NHANES_PD_DOWNLOAD_TIMEOUT=600` sets the download timeout in seconds.

## Data Acquisition

The downloader uses the official CDC/NCHS URL pattern:

```text
https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{file}.XPT
```

For each survey cycle, the workflow acquires `DEMO`, `PAH`, `RXQ_RX`, `SMQ`,
`ALQ`, and `BMX`. It also acquires `ALB_CR_I.XPT`, `ALB_CR_J.XPT`, and the
1988 `RXQ_DRUG.XPT` lookup. Medication categories are classified directly from
the official lookup fields at runtime.

## Survey Design And Statistical Analysis

The primary analysis uses the corrected pooled NHANES design:

- 2005–2006 through 2009–2010: `WTSB2YR / 7`.
- 2011–2012 through 2017–2018: `WTSA2YR / 7`.
- Strata: cycle-specific `SDMVSTRA`.
- PSU: cycle-specific combinations of cycle, `SDMVSTRA`, and `SDMVPSU`.
- The eligible survey design is constructed before analytic-domain restriction.
- `survey.lonely.psu = "adjust"` is set explicitly.
- Urinary PAHs are modeled as `log2` concentrations; regression coefficients
  therefore represent exposure doubling.
- Primary models use survey-weighted quasibinomial logistic regression adjusted
  for age, sex, race/ethnicity, education, smoking, BMI, log2 urinary
  creatinine, and NHANES cycle.
- Benjamini–Hochberg false-discovery-rate correction is applied within the
  specified five-metabolite analysis families.

Additional analyses include weighted quartiles and trend tests, natural
splines, mixture summaries, mutually adjusted PAH models, alternative proxy
definitions, population restrictions, alcohol and income extensions, and
leave-one-cycle-out analyses.

The sparse-event workflow evaluates model parameter burden, DAG-defined
adjustment sets, same-sample nested models, influential observations,
leave-one-case analyses, leave-one-PSU analyses, and 1st/99th-percentile survey
weight trimming.

The temporal workflow evaluates continuous PAH-by-calendar-time interactions,
three-era heterogeneity, leave-one-cycle analyses, within-cycle exposure
standardization, and survey-weight sensitivity. Fully categorical seven-cycle
interactions are omitted because the case-to-parameter ratio is low.

## Reproducibility And Validation

The workflow records acquisition metadata, source hashes, analytic-domain
counts, design diagnostics, model outputs, session information, and runtime
protocols under `results/audit/`.

Strict validation can be enabled with:

```powershell
$env:NHANES_PD_STRICT_VALIDATION = "true"
Rscript --vanilla scripts/run_all.R
```

This checks the principal reference quantities from the validated run,
including the 11,512-participant analytic domain, 107 primary proxy-positive
participants, and the expected survey-design degrees of freedom.

## License And Citation

The code is MIT-licensed and attributed to Cao Zhuohua. NHANES data are public
CDC/NCHS resources and remain governed by their source terms. `CITATION.cff`
provides software citation metadata.
