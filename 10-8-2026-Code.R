###########################################################################
# HLA Allelic Variation and COVID-19 Severity in a Kuwait-Based Population
# Code by Fahad Almsned 
###########################################################################

rm(list=ls())

# Load necessary packages without duplicates
library(dplyr)        # Data manipulation
library(readr)        # Reading CSV files
library(ggplot2)      # Plotting
library(tibble)       # Tibbles
library(upstartr)     # Data analysis utilities
library(tidyr)        # Data tidying
library(stringr)      # String manipulation
library(gtsummary)    # Summary tables with p-values
library(officer)      # Word document creation
library(flextable)    # Export tables
library(janitor)      # Data cleaning
library(MASS)         # ordinal logistic regression (polr)
library(nnet)         # multinom function
library(epitools)     # odds ratios and epidemiology tools
library(RcppParallel)
library(HIBAG)        # HLA prediction

# ==========================================================
# Table 1. Baseline Demographics of the Study Population
# ==========================================================

# Load data
meta <- read.csv("Meta.csv", stringsAsFactors = FALSE)

# Normalize column names
names(meta) <- names(meta) |> str_replace_all("\\\\.", "_")

# Validate required columns
required_cols <- c("Age", "Sex", "Blood_Group", "Rh_Sign", "Diagnosis")
missing_cols <- setdiff(required_cols, names(meta))
if (length(missing_cols) > 0) {
  stop(sprintf("Missing required columns: %s", paste(missing_cols, collapse = ", ")))
}

# Coerce types safely
meta <- meta %>%
  mutate(
    Age         = suppressWarnings(as.numeric(Age)),
    Sex      = ifelse(is.na(Sex) | trimws(Sex) == "", NA, Sex),
    Blood_Group = ifelse(is.na(Blood_Group) | trimws(Blood_Group) == "", NA, Blood_Group),
    Rh_Sign     = ifelse(is.na(Rh_Sign) | trimws(Rh_Sign) == "", NA, Rh_Sign),
    Diagnosis   = ifelse(is.na(Diagnosis) | trimws(Diagnosis) == "", NA, Diagnosis)
  )

# --- Create Patient vs. Control grouping variable ---
meta <- meta %>%
  mutate(
    Group = case_when(
      Diagnosis == "Healthy" ~ "Healthy Controls",
      !is.na(Diagnosis)      ~ "COVID-19 Patients",
      TRUE                   ~ NA_character_
    )
  )

# --- Combined Table 1 split by Group ---
tbl1 <- tbl_summary(
  data = meta,
  by = Group,
  include = c(Age, Sex, Blood_Group, Rh_Sign, Diagnosis),
  type = list(
    Age         ~ "continuous",
    Sex      ~ "categorical",
    Blood_Group ~ "categorical",
    Rh_Sign     ~ "categorical",
    Diagnosis   ~ "categorical"
  ),
  statistic = list(
    all_categorical() ~ "{n} ({p}%)",
    all_continuous()  ~ "{mean} ± {sd}; {median} ({p25}–{p75}); {min}–{max}"
  ),
  digits = everything() ~ 1,
  label = list(
    Age         ~ "Age (years)",
    Sex      ~ "Sex",
    Blood_Group ~ "ABO group",
    Rh_Sign     ~ "Rh sign",
    Diagnosis   ~ "Diagnosis"
  ),
  missing = "ifany",
  missing_text = "Missing"
) %>%
  add_n() %>%
  bold_labels()

# --- Export to Word ---
doc <- read_docx()
doc <- body_add_par(doc, "Table 1. Baseline Demographics", style = "heading 1")
doc <- body_add_flextable(doc, as_flex_table(tbl1))
print(doc, target = "Results/Table1_Demographics_meta.docx")

# --- Cleanup ---
rm(list = setdiff(ls(), "meta"))

# ============================================================
# Do males and females have different severities? (age-adjusted)
# ============================================================

# Clean + harmonize
meta <- meta %>%
  clean_names() %>%
  mutate(
    serial_identifier = str_to_upper(str_trim(serial_identifier)),
    sex            = na_if(str_to_title(str_trim(sex)), "Na"),
    diagnosis         = str_to_title(str_trim(diagnosis)),
    diagnosis         = factor(
      diagnosis,
      levels = c("Healthy","Recovered","Moderate","Severe","Icu"),
      labels = c("Healthy","Recovered","Moderate","Severe","ICU"),
      ordered = TRUE
    ),
    sex            = factor(sex, levels = c("Female","Male")),
    age               = suppressWarnings(as.numeric(age))
  )

# Keep rows with non-missing sex, diagnosis, and age (for adjusted analyses)
df <- meta %>% filter(!is.na(sex), !is.na(diagnosis))
df_age <- df %>% filter(!is.na(age))

# -------------------------------
# 1) Unadjusted cross-tab analyses
# -------------------------------
tab <- table(df$sex, df$diagnosis)
chisq_res <- suppressWarnings(chisq.test(tab))
need_fisher <- any(chisq_res$expected < 5)
if (need_fisher) fisher_res <- fisher.test(tab)

# Collapse to Hospitalized vs Non-hospitalized
df2 <- df %>%
  mutate(hosp = case_when(
    diagnosis %in% c("Moderate","Severe","ICU") ~ "Hospitalized",
    diagnosis %in% c("Healthy","Recovered") ~ "Non-hospitalized",
    TRUE ~ NA_character_
  )) %>%
  mutate(hosp = factor(hosp, levels = c("Non-hospitalized","Hospitalized")))

tab2 <- table(df2$sex, df2$hosp)
fisher2 <- fisher.test(tab2)

# gtsummary tables (unadjusted)
sex_severity_tbl <- tbl_cross(
  data = df,
  row = sex,
  col = diagnosis,
  percent = "row"
) %>%
  add_p(test = if (!need_fisher) "chisq.test" else "fisher.test") %>%
  modify_header(label = "**Sex**") %>%
  modify_spanning_header(c("stat_1","stat_2","stat_3","stat_4","stat_5") ~ "**Diagnosis**") %>%
  bold_labels()

hosp_tbl <- tbl_cross(
  data = df2,
  row = sex,
  col = hosp,
  percent = "row"
) %>%
  add_p(test = "fisher.test") %>%
  modify_header(label = "**Sex**") %>%
  modify_spanning_header(c("stat_1","stat_2") ~ "**Hospitalization Status**") %>%
  bold_labels()

# ----------------------------------------
# 2) Age-adjusted analyses (model-based)
# ----------------------------------------

# 2A) Multinomial logistic regression: outcome = diagnosis (ordered ignored by multinom), predictors = sex + age
# Choose a baseline category (Healthy as baseline if present)
df_age_mn <- df_age %>%
  mutate(diagnosis_mn = factor(diagnosis, ordered = FALSE)) %>%
  droplevels()

# Ensure baseline present; if 'Healthy' absent, baseline becomes first level present
if (!("Healthy" %in% levels(df_age_mn$diagnosis_mn))) {
  df_age_mn$diagnosis_mn <- relevel(df_age_mn$diagnosis_mn, ref = levels(df_age_mn$diagnosis_mn)[1])
} else {
  df_age_mn$diagnosis_mn <- relevel(df_age_mn$diagnosis_mn, ref = "Healthy")
}

mn_fit <- nnet::multinom(diagnosis_mn ~ sex + age, data = df_age_mn, trace = FALSE)

# Tidy multinomial output with exponentiated coefficients (relative risk ratios)
mn_tidy <- broom::tidy(mn_fit, conf.int = TRUE, exponentiate = TRUE)

# Create a neat table for sex effect across diagnosis categories (age-adjusted RRRs)
mn_sex <- mn_tidy %>%
  filter(grepl("^sex", term)) %>%
  mutate(
    contrast = case_when(
      term == "sexMale" ~ "Male vs Female",
      TRUE ~ term
    ),
    outcome = y.level
  ) %>%
  arrange(outcome)

mn_sex_tbl <- mn_sex %>%
  dplyr::mutate(
    estimate_ci = sprintf("%.2f (%.2f–%.2f)", .data$estimate, .data$conf.low, .data$conf.high)
  ) %>%
  dplyr::select(.data$outcome, .data$contrast, .data$estimate_ci, .data$p.value)

mn_sex_gts <- mn_sex_tbl %>%
  rename(
    Outcome = outcome,
    Contrast = contrast,
    `RRR (95% CI)` = estimate_ci,
    `p-value` = p.value
  ) %>%
  gtsummary::as_tibble() %>%
  flextable::regulartable() %>%
  flextable::autofit()

# 2B) Logistic regression (age-adjusted): outcome = Hospitalized (yes/no)
df2_age <- df_age %>%
  mutate(hosp = case_when(
    diagnosis %in% c("Moderate","Severe","ICU") ~ 1L,
    diagnosis %in% c("Healthy","Recovered") ~ 0L,
    TRUE ~ NA_integer_
  )) %>%
  filter(!is.na(hosp)) %>%
  mutate(hosp = factor(hosp, levels = c(0,1), labels = c("Non-hospitalized","Hospitalized")))

logit_fit <- glm(hosp ~ sex + age, data = df2_age, family = binomial())
logit_tidy <- broom::tidy(logit_fit, conf.int = TRUE, exponentiate = TRUE)

# Extract age-adjusted OR for Male vs Female
or_sex <- logit_tidy %>%
  filter(term == "sexMale") %>%
  transmute(
    contrast = "Male vs Female",
    OR = estimate,
    CI = sprintf("%.2f–%.2f", conf.low, conf.high),
    p.value = p.value
  )

or_sex_tbl <- or_sex %>%
  dplyr::mutate(`OR (95% CI)` = sprintf("%.2f (%s)", .data$OR, .data$CI)) %>%
  dplyr::select(.data$contrast, `OR (95% CI)`, .data$p.value) %>%
  dplyr::rename(
    Contrast = .data$contrast,
    `p-value` = .data$p.value
  ) %>%
  flextable::regulartable() %>%
  flextable::autofit()

# 2C) Age-stratified CMH tests (optional): create age strata and test Sex × Outcome controlling for age strata
# Define age bands (adjust as needed)
df_age_strata <- df %>%
  filter(!is.na(age)) %>%
  mutate(
    age_band = cut(
      age,
      breaks = c(-Inf, 39, 49, 59, 69, Inf),
      labels = c("<40", "40–49", "50–59", "60–69", "70+"),
      right = TRUE
    )
  )

# CMH for hospitalization (2x2xK)
df_age_strata2 <- df_age_strata %>%
  mutate(hosp = case_when(
    diagnosis %in% c("Moderate","Severe","ICU") ~ "Hospitalized",
    diagnosis %in% c("Healthy","Recovered") ~ "Non-hospitalized",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(hosp)) %>%
  droplevels()

tab_cmh <- xtabs(~ sex + hosp + age_band, data = df_age_strata2)
cmh_res <- mantelhaen.test(tab_cmh)

# ----------------------------------------
# 3) Publication-ready tables (age-adjusted, long/tidy) and export
# ----------------------------------------

# Helper to shrink a flextable nicely
shrink_ft <- function(ft, body_size = 9, header_size = 10, padding = 2){
  ft %>%
    flextable::fontsize(part = "all", size = body_size) %>%
    flextable::fontsize(part = "header", size = header_size) %>%
    flextable::padding(part = "all", padding = padding) %>%
    flextable::align(align = "center", part = "header") %>%
    flextable::autofit()
}

# Build a gtsummary table from the glm
logit_gt <- gtsummary::tbl_regression(
  logit_fit,
  exponentiate = TRUE,
  label = list(
    sex ~ "Sex (Male vs Female)",
    age    ~ "Age (years)"
  )
) %>%
  gtsummary::bold_labels() %>%
  gtsummary::add_global_p()

# Logistic model (ORs) long form
logit_tidy <- broom::tidy(logit_fit, conf.int = TRUE, exponentiate = TRUE)
logit_long <- logit_tidy %>%
  dplyr::mutate(
    Model      = "Logistic (Hospitalized)",
    Outcome    = "Hospitalized",
    Parameter  = dplyr::case_when(
      term == "sexMale" ~ "Sex (Male vs Female)",
      term == "age"        ~ "Age (years)",
      TRUE ~ term
    ),
    Effect     = "OR",
    `Estimate (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
    `p-value`  = ifelse(is.na(p.value), NA,
                        ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)))
  ) %>%
  dplyr::select(Model, Outcome, Parameter, Effect, `Estimate (95% CI)`, `p-value`)

# Multinomial model (RRRs) long form
mn_long <- mn_tidy %>%
  dplyr::mutate(
    Model      = "Multinomial (Diagnosis)",
    Outcome    = .data$y.level,
    Parameter  = dplyr::case_when(
      term == "sexMale" ~ "Sex (Male vs Female)",
      term == "age"        ~ "Age (years)",
      TRUE ~ term
    ),
    Effect     = "RRR",
    `Estimate (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
    `p-value`  = ifelse(is.na(p.value), NA,
                        ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)))
  ) %>%
  dplyr::select(Model, Outcome, Parameter, Effect, `Estimate (95% CI)`, `p-value`)

# Combine display table
results_display <- dplyr::bind_rows(logit_long, mn_long) %>%
  dplyr::arrange(Model, Outcome, Parameter)

# Create flextables with smaller font
ft_sex_dx  <- shrink_ft(as_flex_table(sex_severity_tbl), body_size = 9, header_size = 10)
ft_hosp       <- shrink_ft(as_flex_table(hosp_tbl),            body_size = 9, header_size = 10)
ft_logit      <- shrink_ft(gtsummary::as_flex_table(logit_gt), body_size = 9, header_size = 10)
ft_mn_long    <- shrink_ft(flextable::regulartable(results_display), body_size = 9, header_size = 10)

# Add footnotes describing tests
# Unadjusted Sex × Diagnosis: Chi-square or Fisher (depending on expected counts)
ft_sex_dx <- flextable::footnote(
  ft_sex_dx, part = "footer",
  value = as_paragraph("Row % and p-value from Chi-square test; Fisher’s exact test used if expected counts < 5.")
)

# Unadjusted Sex × Hospitalization: Fisher’s exact
ft_hosp <- flextable::footnote(
  ft_hosp, part = "footer",
  value = as_paragraph("Row % and p-value from Fisher’s exact test (2×2).")
)

# Logistic regression: ORs from age-adjusted model
ft_logit <- flextable::footnote(
  ft_logit, part = "footer",
  value = as_paragraph("Odds ratios (OR) with 95% CI from logistic regression adjusted for age.")
)

# Long/tidy table combining ORs and RRRs
ft_mn_long <- flextable::footnote(
  ft_mn_long, part = "footer",
  value = as_paragraph("ORs from age-adjusted logistic regression (Hospitalization); RRRs from age-adjusted multinomial regression (Diagnosis baseline category).")
)

# Export to Word
doc <- read_docx()
doc <- body_add_par(doc, "Table 2. Sex-Severity Association Analysis (Unadjusted)", style = "heading 1")
doc <- body_add_flextable(doc, ft_sex_dx)
doc <- body_add_par(doc, "")
doc <- body_add_par(doc, "B. Sex × Hospitalization Status", style = "heading 2")
doc <- body_add_flextable(doc, ft_hosp)
doc <- body_add_par(doc, "")

doc <- body_add_par(doc, "Table 3. Age-Adjusted Analyses", style = "heading 1")
doc <- body_add_par(doc, "C. Logistic Regression: Hospitalization ~ Sex + Age (ORs)", style = "heading 2")
doc <- body_add_flextable(doc, ft_logit)
doc <- body_add_par(doc, "")
doc <- body_add_par(doc, "D. Age-Adjusted Effects (Long/Tidy)", style = "heading 2")
doc <- body_add_flextable(doc, ft_mn_long)

print(doc, target = "Results/Table2_AgeAdjusted_SexSeverity_Long.docx")


# ===========================================================
# Table 3. Ordinal Logistic Regression: Age Predicting Severity
# ===========================================================

# Filter complete cases
df <- meta %>%
  filter(diagnosis %in% c("Recovered", "Moderate", "Severe", "ICU")) %>%
  filter(!is.na(age)) %>%
  mutate(diagnosis = factor(diagnosis,
                            levels = c("Recovered", "Moderate", "Severe", "ICU"),
                            ordered = TRUE)) %>%
  droplevels()

# Fit proportional odds (logit) model
ordinal_model <- MASS::polr(diagnosis ~ age, data = df, Hess = TRUE, method = "logistic")
sm <- summary(ordinal_model)

# Extract coefficient row for age safely
age_row <- sm$coefficients[rownames(sm$coefficients) == "age", , drop = FALSE]
beta_age   <- unname(age_row[1, "Value"])
se_age     <- unname(age_row[1, "Std. Error"])
z_age      <- unname(age_row[1, "t value"])
p_age      <- 2 * pnorm(abs(z_age), lower.tail = FALSE)

# OR and 95% CI for age
or_age     <- exp(beta_age)
ci_age     <- exp(beta_age + c(-1, 1) * 1.96 * se_age)

# AIC from fitted model
aic_val <- AIC(ordinal_model)

# Nicely formatted strings
fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
or_str <- sprintf("OR = %.3f", or_age)
ci_str <- sprintf("[%.3f, %.3f]", ci_age[1], ci_age[2])

# Results table (compact)
ordinal_results <- tibble::tibble(
  Parameter      = c("Age (per year)", "Model Fit"),
  Estimate       = c(or_str, sprintf("AIC = %.1f", aic_val)),
  `95% CI / Fit` = c(ci_str, sprintf("Deviance = %.1f", deviance(ordinal_model))),
  `p-value`      = c(fmt_p(p_age), "--"),
  Interpretation = c(
    sprintf("%.1f%% increase in odds per year", (or_age - 1) * 100),
    "Model comparison metric"
  )
)

# Intercepts (thresholds) table
# zeta holds intercepts; their SEs are not directly in sm$coefficients for polr,
# but are available via vcov. Compute SEs from vcov diagonals for zeta terms.
vc <- vcov(ordinal_model)
zeta_names <- names(ordinal_model$zeta)
zeta_est   <- as.numeric(ordinal_model$zeta)
# Indices of zeta parameters are the first k-1 entries in parameter vector
zeta_idx   <- seq_along(zeta_est)
zeta_se    <- sqrt(diag(vc))[zeta_idx]

intercepts_df <- tibble::tibble(
  `Severity Threshold` = zeta_names,
  Intercept            = round(zeta_est, 3),
  `Std. Error`         = round(zeta_se, 3),
  `z-value`            = round(zeta_est / zeta_se, 2)
)

# gtsummary table for the age coefficient (proportional odds)
age_ordinal_tbl <- gtsummary::tbl_regression(
  ordinal_model,
  exponentiate = TRUE,
  label = list(age ~ "Age (years)")
) %>%
  gtsummary::bold_labels() %>%
  gtsummary::modify_footnote(everything() ~ NA_character_) %>%
  gtsummary::modify_caption("Proportional-odds logistic regression (logit link)")

# Flextables with smaller font
shrink_ft <- function(ft, body_size = 9, header_size = 10, padding = 2){
  ft %>%
    flextable::fontsize(part = "all", size = body_size) %>%
    flextable::fontsize(part = "header", size = header_size) %>%
    flextable::padding(part = "all", padding = padding) %>%
    flextable::align(align = "center", part = "header") %>%
    flextable::autofit()
}

results_ft <- shrink_ft(flextable::regulartable(ordinal_results), body_size = 9, header_size = 10)
intercepts_ft <- shrink_ft(flextable::regulartable(intercepts_df), body_size = 9, header_size = 10)
age_tbl_ft <- shrink_ft(gtsummary::as_flex_table(age_ordinal_tbl), body_size = 9, header_size = 10)

# Add concise footnotes about the test/link
results_ft <- flextable::footnote(
  results_ft, part = "footer",
  value = flextable::as_paragraph("Proportional-odds logistic regression with logit link; OR per 1-year increase in age.")
)
intercepts_ft <- flextable::footnote(
  intercepts_ft, part = "footer",
  value = flextable::as_paragraph("Threshold (cutpoint) parameters separating adjacent severity categories.")
)

# Export to Word
doc <- read_docx()
doc <- body_add_par(doc, "Table 3. Ordinal Logistic Regression: Age Predicting Severity", style = "heading 1")
doc <- body_add_par(doc, "")
doc <- body_add_par(doc, "A. Model Results (Age Effect)", style = "heading 2")
doc <- body_add_flextable(doc, age_tbl_ft)
doc <- body_add_par(doc, "")
doc <- body_add_par(doc, "B. Summary and Fit", style = "heading 2")
doc <- body_add_flextable(doc, results_ft)
doc <- body_add_par(doc, "")
doc <- body_add_par(doc, "C. Severity Thresholds (Cutpoints)", style = "heading 2")
doc <- body_add_flextable(doc, intercepts_ft)

print(doc, target = "Results/Table3_Age_Ordinal_Regression.docx")

# Optional cleanup
rm(list = ls())

##########################################################################
# CORRECTED: HLA descriptive tables restricted to the SAME n = 356 cohort
# used by the HIBAG association block (Table 4/5).
# Terminology fix: "Gender" -> "Sex" throughout (column name, variable
# name, factor labels), per current manuscript convention.
##########################################################################

# ------------------------------------------------------------------
# 1) Raw HLA genotype file -> long format (Serial.identifier, L, A1, A2, Diagnosis)
#    Diagnosis here is the ID-letter mapping (I/S/M/J/R/U), same source
#    already used by Data_Frame_Ready_For_Analysis.csv / the HIBAG block.
# ------------------------------------------------------------------
df <- read.csv("AD-20230928-B328-AD-HLA.csv", stringsAsFactors = FALSE)

df <- df %>%
  rename(Serial.identifier = Sample.ID) %>%
  mutate(
    Serial.identifier = str_replace_all(Serial.identifier, "-?CoVKuw", ""),
    First_Letter = substr(Serial.identifier, 1, 1),
    serial_id = str_remove(Serial.identifier, "-CoVKuw$")
  ) %>%
  dplyr::select(.data$Serial.identifier, .data$serial_id, .data$Locus,
                .data$Allele.1, .data$Allele.2, .data$First_Letter) %>%
  dplyr::rename(L = Locus, A1 = Allele.1, A2 = Allele.2, Diagnosis = First_Letter)

class_mapping <- c(
  "I" = "ICU",
  "S" = "Moderate",   # originally "Minor", harmonised into Moderate
  "M" = "Moderate",
  "J" = "Severe",
  "R" = "Recovered",
  "U" = "Healthy"
)

df <- df %>%
  mutate(Diagnosis = class_mapping[Diagnosis]) %>%
  dplyr::filter(!is.na(Diagnosis), Diagnosis != "X")

write.csv(df, "Data_Frame_Ready_For_Analysis.csv", row.names = FALSE)

# ------------------------------------------------------------------
# 2) Meta.csv covariates -- SAME completeness filter as the HIBAG block
#    (non-missing age AND sex). This is the restriction that yields n = 356.
#    NOTE: assumes Meta.csv's column is now named "Sex" (not "Gender").
#    If the raw column header differs, adjust the mutate() below accordingly.
# ------------------------------------------------------------------
meta_cov <- read.csv("Meta.csv", stringsAsFactors = FALSE)
names(meta_cov) <- names(meta_cov) |> str_replace_all("\\.", "_")

meta_cov <- meta_cov %>%
  mutate(
    serial_id = str_remove(Serial_identifier, "-CoVKuw$"),
    age = suppressWarnings(as.numeric(Age)),
    sex = factor(Sex, levels = c("Female","Male")),
    blood_group = Blood_Group
  ) %>%
  dplyr::filter(!is.na(age), !is.na(sex)) %>%
  dplyr::select(serial_id, age, sex, blood_group) %>%
  dplyr::distinct(serial_id, .keep_all = TRUE)

# ------------------------------------------------------------------
# 3) Restrict genotype data to participants present in the covariate-complete
#    cohort (inner join on serial_id).
# ------------------------------------------------------------------
df <- df %>%
  dplyr::inner_join(meta_cov, by = "serial_id") %>%
  dplyr::filter(!is.na(Diagnosis), Diagnosis != "")

# Sanity check: should print 60 Healthy / 75 Recovered / 125 Moderate /
# 62 Severe / 34 ICU (n = 356), matching Table 4/5.
print(table(df$Diagnosis[!duplicated(df$serial_id)]))
cat("Total participants:", length(unique(df$serial_id)), "\n")

# ============================================================
# Per-locus, per-group call rate and missingness assessment
# ============================================================

required_cols <- c("Serial.identifier","L","A1","A2","Diagnosis")
stopifnot(exists("df"))
stopifnot(all(required_cols %in% names(df)))

shrink_ft <- function(ft, body_size = 6, header_size = 7, padding = 2){
  ft %>%
    flextable::fontsize(part = "all", size = body_size) %>%
    flextable::fontsize(part = "header", size = header_size) %>%
    flextable::padding(part = "all", padding = padding) %>%
    flextable::align(align = "center", part = "header") %>%
    flextable::autofit()
}

call_status <- df %>%
  mutate(
    n_called = (!is.na(A1) & A1 != "") + (!is.na(A2) & A2 != ""),
    call_type = dplyr::case_when(
      n_called == 2 ~ "Full",
      n_called == 1 ~ "Partial",
      TRUE ~ "Failed"
    )
  )

call_rate_by_locus_group <- call_status %>%
  dplyr::count(Diagnosis, L, call_type, name = "n") %>%
  dplyr::group_by(Diagnosis, L) %>%
  dplyr::mutate(
    locus_total = sum(n),
    pct = round(100 * n / locus_total, 1)
  ) %>%
  dplyr::ungroup() %>%
  tidyr::pivot_wider(names_from = call_type, values_from = c(n, pct), values_fill = 0) %>%
  dplyr::arrange(L, Diagnosis)

write.csv(call_rate_by_locus_group,
          "Supplementary Tables/Supplementary_Table2_CallRates_By_Locus_Group.csv",
          row.names = FALSE)

missing_assoc_by_locus <- call_status %>%
  mutate(missing_flag = ifelse(call_type == "Full", "Complete", "Incomplete")) %>%
  dplyr::group_by(L) %>%
  dplyr::group_modify(~{
    tab <- table(.x$Diagnosis, .x$missing_flag)
    test <- tryCatch({
      if (any(suppressWarnings(chisq.test(tab)$expected) < 5)) {
        fisher.test(tab, simulate.p.value = TRUE, B = 10000)
      } else {
        chisq.test(tab)
      }
    }, error = function(e) NULL)
    data.frame(p_value = if (!is.null(test)) test$p.value else NA_real_)
  }) %>%
  dplyr::ungroup()

write.csv(missing_assoc_by_locus,
          "Supplementary Tables/Supplementary_table3_Missingness_vs_Outcome.csv",
          row.names = FALSE)

call_rate_ft <- flextable::flextable(call_rate_by_locus_group) %>%
  flextable::theme_box() %>%
  shrink_ft()

# ============================================================
# Per-locus allele frequency (2N denominator), all alleles, by group, 95% CI
# ============================================================

allele_long <- df %>%
  dplyr::select(Serial.identifier, Diagnosis, L, A1, A2) %>%
  tidyr::pivot_longer(cols = c(A1, A2), names_to = "allele_copy", values_to = "allele") %>%
  dplyr::filter(!is.na(allele), allele != "")

allele_freq_per_locus_group <- allele_long %>%
  dplyr::count(Diagnosis, L, allele, name = "count") %>%
  dplyr::group_by(Diagnosis, L) %>%
  dplyr::mutate(
    two_n = sum(count),
    freq = count / two_n
  ) %>%
  dplyr::ungroup() %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    ci = list(binom.test(count, two_n)$conf.int),
    ci_low = round(100 * ci[[1]], 2),
    ci_high = round(100 * ci[[2]], 2),
    frequency_percent = round(100 * freq, 2)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Diagnosis, L, allele, count, two_n, frequency_percent, ci_low, ci_high) %>%
  dplyr::arrange(L, Diagnosis, dplyr::desc(frequency_percent))

write.csv(allele_freq_per_locus_group,
          "Supplementary Tables/Supplementary_Table4_AlleleFrequencies_AllLoci_ByGroup.csv",
          row.names = FALSE)

# ============================================================
# Per-locus comparison plot (Figure 1)
# ============================================================

top_per_locus_group <- allele_freq_per_locus_group %>%
  dplyr::group_by(L, Diagnosis) %>%
  dplyr::slice_max(frequency_percent, n = 5, with_ties = FALSE) %>%
  dplyr::ungroup()

fig_per_locus <- ggplot2::ggplot(
  top_per_locus_group,
  ggplot2::aes(x = reorder(allele, frequency_percent), y = frequency_percent, fill = Diagnosis)
) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8)) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = ci_low, ymax = ci_high),
    position = ggplot2::position_dodge(width = 0.8), width = 0.3
  ) +
  ggplot2::coord_flip() +
  ggplot2::facet_wrap(~ L, scales = "free_y") +
  ggplot2::labs(x = "Allele", y = "Frequency (%) [locus-specific 2N denominator]",
                title = "Per-Locus Allele Frequencies by Diagnosis Group") +
  ggplot2::theme_minimal()

ggplot2::ggsave("Results/Figure1_PerLocus_AlleleFrequencies.png", fig_per_locus,
                width = 12, height = 9, dpi = 300)



##########################################################################
# Are there HLA types that predispose to worse severities.               #
# Are there HLA types that are protective associated with milder disease #
##########################################################################

######################
# Association Tests  #
######################

##########################################################################
# UNIFIED HLA PIPELINE -- single genotype + clinical join, reused by
# EVERY downstream table/figure/test (Table 2, Table 3, Table 4, Figure 1,
# Table 5 primary, Table 6 sensitivity, Table 6b concordance).
#
# Root cause fixed here: the descriptive tables previously filtered only
# on non-missing age + sex (yielding n=364), while the HIBAG association
# block additionally required non-missing blood_group AND a valid
# clinical diagnosis category (yielding n=356). Applying BOTH criteria
# once, at the top, means every table in the manuscript is now built on
# the identical n=356 cohort -- no more drift between sections.
#
# Diagnosis source of truth: Meta.csv's clinical Diagnosis field ONLY.
# The raw genotyping file's ID-letter-derived Diagnosis (I/S/M/J/R/U) is
# NOT used anywhere below -- it was found to disagree with the clinical
# diagnosis by dozens of participants per group.
##########################################################################

# ------------------------------------------------------------------
# 1) Raw HLA genotype file -> long format (one row per participant x locus)
# ------------------------------------------------------------------
hla_df <- read.csv("AD-20230928-B328-AD-HLA.csv", stringsAsFactors = FALSE) %>%
  dplyr::rename(Serial.identifier = Sample.ID) %>%
  dplyr::mutate(
    Serial.identifier = str_replace_all(Serial.identifier, "-?CoVKuw", ""),
    serial_id = str_remove(Serial.identifier, "-CoVKuw$")
  ) %>%
  dplyr::filter(!is.na(Locus), !is.na(Allele.1), !is.na(Allele.2)) %>%
  dplyr::select(Serial.identifier, serial_id, L = Locus, A1 = Allele.1, A2 = Allele.2)

# ------------------------------------------------------------------
# 2) Clinical covariates + diagnosis from Meta.csv (sole source of truth)
# ------------------------------------------------------------------
meta <- read.csv("Meta.csv", stringsAsFactors = FALSE)
names(meta) <- names(meta) |> str_replace_all("\\.", "_")

meta <- meta %>%
  dplyr::mutate(
    serial_id   = str_remove(Serial_identifier, "-CoVKuw$"),
    age         = suppressWarnings(as.numeric(Age)),
    sex         = factor(str_to_title(str_trim(Sex)), levels = c("Female","Male")),
    blood_group = factor(Blood_Group),
    rh_sign     = Rh_Sign,
    Diagnosis   = str_to_title(str_trim(Diagnosis)),
    Diagnosis   = dplyr::recode(Diagnosis, "Icu" = "ICU")   # normalise casing only
  ) %>%
  dplyr::filter(Diagnosis %in% c("Healthy","Recovered","Moderate","Severe","ICU")) %>%
  dplyr::select(serial_id, age, sex, blood_group, rh_sign, Diagnosis) %>%
  dplyr::distinct(serial_id, .keep_all = TRUE)

# ------------------------------------------------------------------
# 3) SINGLE JOIN -- reused by every table/figure/test below.
#    Complete-case requirement: age, sex, blood_group, and a valid
#    clinical Diagnosis. This is the n=356 cohort.
# ------------------------------------------------------------------
df <- hla_df %>%
  dplyr::inner_join(meta, by = "serial_id") %>%
  dplyr::filter(!is.na(age), !is.na(sex), !is.na(blood_group), !is.na(Diagnosis)) %>%
  dplyr::mutate(outcome = as.integer(Diagnosis %in% c("ICU","Severe")))

write.csv(df, "Data_Frame_Ready_For_Analysis.csv", row.names = FALSE)

# Sanity check -- confirm this now reads n=356 with the expected breakdown
print(table(df$Diagnosis[!duplicated(df$serial_id)]))
cat("Total participants:", length(unique(df$serial_id)), "\n")

# ============================================================
# Table 2 / Table 3: Per-locus, per-group call rate and missingness
# ============================================================

shrink_ft <- function(ft, body_size = 6, header_size = 7, padding = 2){
  ft %>%
    flextable::fontsize(part = "all", size = body_size) %>%
    flextable::fontsize(part = "header", size = header_size) %>%
    flextable::padding(part = "all", padding = padding) %>%
    flextable::align(align = "center", part = "header") %>%
    flextable::autofit()
}

call_status <- df %>%
  dplyr::mutate(
    n_called = (!is.na(A1) & A1 != "") + (!is.na(A2) & A2 != ""),
    call_type = dplyr::case_when(
      n_called == 2 ~ "Full",
      n_called == 1 ~ "Partial",
      TRUE ~ "Failed"
    )
  )

call_rate_by_locus_group <- call_status %>%
  dplyr::count(Diagnosis, L, call_type, name = "n") %>%
  dplyr::group_by(Diagnosis, L) %>%
  dplyr::mutate(
    locus_total = sum(n),
    pct = round(100 * n / locus_total, 1)
  ) %>%
  dplyr::ungroup() %>%
  tidyr::pivot_wider(names_from = call_type, values_from = c(n, pct), values_fill = 0) %>%
  dplyr::arrange(L, Diagnosis)

write.csv(call_rate_by_locus_group,
          "Supplementary Tables/Supplementary_Table2_CallRates_By_Locus_Group.csv",
          row.names = FALSE)

missing_assoc_by_locus <- call_status %>%
  dplyr::mutate(missing_flag = ifelse(call_type == "Full", "Complete", "Incomplete")) %>%
  dplyr::group_by(L) %>%
  dplyr::group_modify(~{
    tab <- table(.x$Diagnosis, .x$missing_flag)
    test <- tryCatch({
      if (any(suppressWarnings(chisq.test(tab)$expected) < 5)) {
        fisher.test(tab, simulate.p.value = TRUE, B = 10000)
      } else {
        chisq.test(tab)
      }
    }, error = function(e) NULL)
    data.frame(p_value = if (!is.null(test)) test$p.value else NA_real_)
  }) %>%
  dplyr::ungroup()

write.csv(missing_assoc_by_locus,
          "Supplementary Tables/Supplementary_table3_Missingness_vs_Outcome.csv",
          row.names = FALSE)

call_rate_ft <- flextable::flextable(call_rate_by_locus_group) %>%
  flextable::theme_box() %>%
  shrink_ft()

# ============================================================
# Table 4: Per-locus allele frequency (2N denominator), 95% CI
# ============================================================

allele_long <- df %>%
  dplyr::select(Serial.identifier, Diagnosis, L, A1, A2) %>%
  tidyr::pivot_longer(cols = c(A1, A2), names_to = "allele_copy", values_to = "allele") %>%
  dplyr::filter(!is.na(allele), allele != "")

allele_freq_per_locus_group <- allele_long %>%
  dplyr::count(Diagnosis, L, allele, name = "count") %>%
  dplyr::group_by(Diagnosis, L) %>%
  dplyr::mutate(
    two_n = sum(count),
    freq = count / two_n
  ) %>%
  dplyr::ungroup() %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    ci = list(binom.test(count, two_n)$conf.int),
    ci_low = round(100 * ci[[1]], 2),
    ci_high = round(100 * ci[[2]], 2),
    frequency_percent = round(100 * freq, 2)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Diagnosis, L, allele, count, two_n, frequency_percent, ci_low, ci_high) %>%
  dplyr::arrange(L, Diagnosis, dplyr::desc(frequency_percent))

write.csv(allele_freq_per_locus_group,
          "Supplementary Tables/Supplementary_Table4_AlleleFrequencies_AllLoci_ByGroup.csv",
          row.names = FALSE)

# ============================================================
# Figure 1: Per-locus comparison plot
# ============================================================

top_per_locus_group <- allele_freq_per_locus_group %>%
  dplyr::group_by(L, Diagnosis) %>%
  dplyr::slice_max(frequency_percent, n = 5, with_ties = FALSE) %>%
  dplyr::ungroup()

fig_per_locus <- ggplot2::ggplot(
  top_per_locus_group,
  ggplot2::aes(x = reorder(allele, frequency_percent), y = frequency_percent, fill = Diagnosis)
) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8)) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = ci_low, ymax = ci_high),
    position = ggplot2::position_dodge(width = 0.8), width = 0.3
  ) +
  ggplot2::coord_flip() +
  ggplot2::facet_wrap(~ L, scales = "free_y") +
  ggplot2::labs(x = "Allele", y = "Frequency (%) [locus-specific 2N denominator]",
                title = "Per-Locus Allele Frequencies by Diagnosis Group") +
  ggplot2::theme_minimal()

ggplot2::ggsave("Results/Figure1_PerLocus_AlleleFrequencies.png", fig_per_locus,
                width = 12, height = 9, dpi = 300)

##########################################################################
# HIBAG association tests -- reuses the SAME df built above.
# No re-reading of raw files, no second join: eliminates the drift that
# previously produced 356 vs 364 vs three different Table 5 outputs.
##########################################################################

df_primary     <- df                              # Non-severe reference includes Healthy
df_sensitivity <- df[df$Diagnosis != "Healthy", ]  # Excludes Healthy controls

run_hla_assoc <- function(data, label, min_freq = 0.01) {
  
  stopifnot(all(c("serial_id","L","A1","A2","outcome","age","sex","blood_group") %in% names(data)))
  
  loci <- sort(unique(data$L))
  
  per_locus_results <- purrr::map_dfr(loci, function(loc) {
    
    data_loc <- dplyr::filter(data, L == loc)
    
    allele_long_loc <- data_loc %>%
      dplyr::select(serial_id, A1, A2) %>%
      tidyr::pivot_longer(cols = c(A1, A2), values_to = "allele") %>%
      dplyr::filter(!is.na(allele), allele != "")
    
    n_total <- nrow(data_loc) * 2
    if (n_total == 0) return(NULL)
    
    keep_alleles <- allele_long_loc %>%
      dplyr::count(allele) %>%
      dplyr::filter(n / n_total >= min_freq) %>%
      dplyr::pull(allele)
    
    if (length(keep_alleles) == 0) return(NULL)
    
    data_f <- data_loc %>%
      dplyr::filter(A1 %in% keep_alleles | A2 %in% keep_alleles)
    
    if (nrow(data_f) == 0) return(NULL)
    
    hla_obj <- hlaAllele(
      data_f$serial_id,
      H1 = data_f$A1, H2 = data_f$A2,
      locus = loc,
      assembly = "hg38"
    )
    
    res <- tryCatch(
      hlaAssocTest(hla_obj, outcome ~ h + age + sex + blood_group,
                   data = data_f, showOR = FALSE),
      error = function(e) {
        warning(sprintf("hlaAssocTest failed for locus %s: %s", loc, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(res)) return(NULL)
    
    res <- as.data.frame(res, stringsAsFactors = FALSE)
    bad <- which(is.na(colnames(res)) | colnames(res) == "")
    if (length(bad) > 0) colnames(res)[bad] <- paste0("V", bad)
    colnames(res) <- make.unique(colnames(res))
    
    res$h.OR     <- exp(res$h.est)
    res$h.OR.lci <- exp(res$`h.2.5%`)
    res$h.OR.uci <- exp(res$`h.97.5%`)
    
    res %>%
      tibble::as_tibble(rownames = "allele") %>%
      dplyr::mutate(
        locus   = loc,
        OR      = h.OR, CI_low = h.OR.lci, CI_high = h.OR.uci, p_value = h.pval,
        `OR (95% CI)` = sprintf("%.2f [%.2f, %.2f]", OR, CI_low, CI_high),
        Effect = dplyr::case_when(
          is.na(OR) ~ NA_character_,
          OR > 1 ~ "Risk",
          OR < 1 ~ "Protective",
          TRUE ~ "Neutral"
        )
      ) %>%
      dplyr::select(locus, allele, `OR (95% CI)`, OR, CI_low, CI_high, p_value, Effect)
  })
  
  per_locus_results %>%
    dplyr::mutate(
      FDR        = p.adjust(p_value, method = "BH"),
      Bonferroni = p.adjust(p_value, method = "bonferroni"),
      Model      = label
    ) %>%
    dplyr::select(Model, locus, allele, `OR (95% CI)`, OR, CI_low, CI_high,
                  p_value, FDR, Bonferroni, Effect) %>%
    dplyr::arrange(p_value)
}

# --- Primary analysis (Table 5): Non-Severe Reference includes Healthy ---
assoc_primary <- run_hla_assoc(df_primary, "Primary (Healthy included in reference)")
readr::write_csv(assoc_primary, "Supplementary Tables/Supplementary_Table5_HIBAG_Association_Results.csv")
print(assoc_primary, n = 20)

# --- Sensitivity analysis (Table 6): Non-Severe Reference excludes Healthy ---
assoc_sensitivity <- run_hla_assoc(df_sensitivity, "Sensitivity (Healthy excluded from reference)")
readr::write_csv(assoc_sensitivity, "Supplementary Tables/Supplementary_Table6_HIBAG_Sensitivity_Analysis.csv")
print(assoc_sensitivity, n = 20)

# --- Combined concordance table for manuscript reporting ---
concordance <- assoc_primary %>%
  dplyr::select(allele, OR_primary = OR, p_primary = p_value, FDR_primary = FDR) %>%
  dplyr::full_join(
    assoc_sensitivity %>% dplyr::select(allele, OR_sensitivity = OR, p_sensitivity = p_value, FDR_sensitivity = FDR),
    by = "allele"
  ) %>%
  dplyr::mutate(
    sig_primary     = p_primary < 0.05,
    sig_sensitivity = p_sensitivity < 0.05,
    concordant      = sig_primary == sig_sensitivity
  ) %>%
  dplyr::arrange(p_primary)

readr::write_csv(concordance, "Supplementary Tables/Supplementary_Table6b_Primary_vs_Sensitivity_Concordance.csv")

# ============================================================
# Table 4: Nominally significant alleles (P < 0.10), from Primary model
# ============================================================

alpha <- 0.1

assoc_sig_p <- assoc_primary %>%
  dplyr::filter(!is.na(p_value), p_value < alpha) %>%
  dplyr::arrange(p_value) %>%
  dplyr::select(allele, `OR (95% CI)`, OR, CI_low, CI_high, p_value, FDR, Effect)

#write_csv(assoc_sig_p, "Results/HIBAG_Assoc_Significant_byP.csv")
print(assoc_sig_p, n = 30)

ft_sig_p <- assoc_sig_p %>%
  flextable() %>%
  theme_box() %>%
  autofit()

ft_sig_p_small <- ft_sig_p %>%
  fontsize(part = "header", size = 9) %>%
  fontsize(part = "body",   size = 8) %>%
  padding(part = "all", padding = 2) %>%
  align(part = "header", align = "center") %>%
  autofit()

doc <- read_docx()
doc <- body_add_par(doc, "Significant HLA Associations (p < 0.1)", style = "heading 1")
doc <- body_add_flextable(doc, ft_sig_p_small)
print(doc, target = "Results/Table4_HIBAG_Assoc_Significant_byP.docx")

