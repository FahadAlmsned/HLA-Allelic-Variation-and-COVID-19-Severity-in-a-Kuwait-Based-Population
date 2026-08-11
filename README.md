# HLA Allelic Variation and COVID-19 Severity in a Kuwait-Based Population

This repository contains the analysis code, derived data tables, and figures supporting a study investigating human leukocyte antigen (HLA) allele frequencies and their association with COVID-19 clinical severity in a Kuwait-resident cohort.

## Overview

Human leukocyte antigen (HLA) polymorphisms are critical determinants of antiviral immunity, and prior evidence suggests their role in COVID-19 severity varies markedly across ethnic groups. This study characterises HLA allele frequencies at nine loci (A, B, C, DRB1, DRB3/4/5, DQA1, DQB1, DPA1, DPB1) in a Kuwait-resident population and tests their association with COVID-19 severity, adjusting for age, sex, and ABO blood group.

Participants were recruited from Jaber Al-Ahmad Al-Jaber Al-Sabah Hospital (Kuwait's primary COVID-19 referral centre), designated polyclinics, and the Public Health Headquarters between December 2020 and July 2021. Severity was classified using U.S. FDA case-severity definitions into Recovered, Moderate, Severe, and Critical/ICU strata, alongside Healthy controls.

**Key finding:** Age was a substantially more dominant determinant of COVID-19 severity than HLA genotype in this cohort. Several HLA alleles (e.g., HLA-C\*06:02:01, HLA-DQB1\*02:02:01, HLA-DRB1\*15:03:01) showed nominal association with severe/critical disease, but none survived correction for multiple testing. These findings are reported as hypothesis-generating candidates for replication in larger, independent, ancestry-adjusted cohorts, not as validated clinical determinants.

## Repository Structure

### Analysis Code
- `10-8-2026-Code.R` — R script implementing the full analysis pipeline: data cleaning, descriptive statistics, regression models (binary logistic, multinomial, ordinal proportional-odds), HLA allele-frequency estimation, and HIBAG-based association testing with FDR correction.

### Raw and Metadata Files
- `AD-20230928-B328-AD-HLA.csv` — raw HLA genotype calls.
- `Meta.csv` — participant demographic and clinical metadata (age, sex, ABO blood group, diagnostic stratum).

### Main-Text Tables
- `Table1_Demographics_meta.docx` — baseline demographic and clinical characteristics by diagnostic group (full clinical cohort).
- `Table2_AgeAdjusted_SexSeverity_Long.docx` — binary and multinomial logistic regression results (hospitalisation and severity-stratum outcomes, adjusted for age and sex).
- `Table3_Age_Ordinal_Regression.docx` — ordinal proportional-odds regression of age on severity continuum (Recovered → Moderate → Severe → Critical/ICU).
- `Table4_HIBAG_Assoc_Significant_byP.docx` — HLA alleles showing nominal association (P < 0.10) with severe/critical disease in the primary HIBAG model.

### Supplementary Tables
- `Supplementary_Table1_Clinical-Case-Definitions...` — FDA severity case definitions used to classify all participants (Moderate/Severe/Critical thresholds), adapted from FDA COVID-19 drug development guidance (February 2021).
- `Supplementary_Table2_CallRates_By_Locus_Group...` — HLA genotyping call rates by locus and diagnostic group.
- `Supplementary_table3_Missingness_vs_Outcome...` — association testing between genotyping missingness and clinical outcome, by locus.
- `Supplementary_Table4_AlleleFrequencies_AllLoci...` — full allele frequency tables (count, percentage, 95% CI) for all nine loci, stratified by diagnostic group.
- `Supplementary_Table5_HIBAG_Association_Results...` — complete HIBAG association results for all tested alleles (primary model), including exact P-values and FDR/Bonferroni-adjusted q-values.
- `Supplementary_Table6_HIBAG_Sensitivity_Analysis...` — sensitivity model results excluding Healthy controls from the reference group.
- `Supplementary_Table6b_Primary_vs_Sensitivity...` — concordance comparison between primary and sensitivity models.
- `Supplementary_Table7_Power_MDOR_verified.csv` — minimum detectable odds ratio (MDOR) calculations at 80% power across observed allele frequencies, before and after multiple-testing correction.

### Figures
- `Figure1_PerLocus_AlleleFrequencies.png` — per-locus allele frequency distributions by diagnostic group.

### Documentation
- `Captions.docx` — full table and figure captions for all main-text and supplementary items.

## Study Design Summary

- **Total recruited:** 625 participants (aged 11–96 years).
- **Final clinical cohort (post-exclusion):** 494 participants (419 COVID-19 patients, 75 healthy controls).
- **HLA analytic sample:** 364 participants with linked genotype and complete clinical/covariate data (60 Healthy, 77 Recovered, 125 Moderate, 66 Severe, 36 ICU). Genotype-linkage success was substantially lower in the ICU stratum (47%) than other strata, a differential-attrition pattern discussed in the manuscript's Discussion section.
- **Association testing:** HIBAG (R/Bioconductor v1.48.1), dominant-model logistic regression per locus, adjusted for age, sex, and ABO blood group; Benjamini–Hochberg FDR correction applied across 279 tested alleles.

## Requirements

Analyses were conducted in R (v4.6.1) via RStudio (2026.07.1). Key packages: `readr`, `dplyr`, `tidyr`, `tibble`, `stringr`, `janitor`, `gtsummary`, `flextable`, `officer`, `ggplot2`, `epitools`, `nnet`, `MASS`, `HIBAG` (Bioconductor 3.19). See `10-8-2026-Code.R` for the complete package list and version pins.

## Reproducing the Analysis

1. Clone this repository.
2. Ensure R (≥4.6.1) and required packages (listed above) are installed.
3. Place `AD-20230928-B328-AD-HLA.csv` and `Meta.csv` in the working directory.
4. Run `10-8-2026-Code.R` to reproduce all descriptive tables, regression models, and HIBAG association results.

## Data Availability

De-identified allele-frequency and association-testing datasets are provided in this repository. Individual-level clinical and genotype data that cannot be fully de-identified due to modest sample sizes in some diagnostic strata (e.g., ICU, n = 36) are available from the corresponding author upon reasonable request, subject to institutional data-sharing agreements and the ethical approval under which this study was conducted (Kuwait Ministry of Health Protocol No. 1525/2020).

## Limitations

Key limitations include modest statistical power for low-frequency alleles, absence of individual-level ancestry and vaccination data, hospital-based enrolment during an active pandemic, and differential genotype-linkage success across severity strata (particularly ICU). See the manuscript's Limitations and Discussion sections for full detail.

## Citation

Citation details will be added upon publication.

## Contact

For questions regarding this dataset or analysis, please contact the corresponding author (PI).
