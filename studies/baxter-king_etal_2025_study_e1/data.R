# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-1: the realized sample ----
# The UCLA COVID-19 Health and Politics Project, wave 3 (October 2020), fielded to Lucid
# respondents. Each respondent was told that a named person or institution endorses a COVID-19
# vaccine (one of seven endorsers) or nothing (control), and independently saw one of two
# framings of the vaccine-intention question, "Personal" (the respondent's own protection) or
# "Social" (protecting others). The deposited file has 14,906 respondents, the sample the
# paper's regressions use (the article's Table 1 prints 14,946). Every respondent has an arm
# (`Z`), a framing (`experiment_arm`), and a raking weight (`weights`), which carries the Lucid
# sample to the national margins and averages 1. The outcome Y is 1 for "very likely" or
# "somewhat likely" to get the vaccine and 0 otherwise.
#
# Assignment is a 2 x 8 factorial in which the framing is crossed with every arm, the control
# arm included (922 control respondents saw Personal and 924 Social). The arm sizes (1,819 to
# 1,920 per arm) and the framing split (7,437 and 7,469) are what independent draws produce:
# the arm-by-framing table has chi-squared 9.6 on 7 degrees of freedom (p = 0.21), the arm
# sizes alone 4.7 on 7 (p = 0.69). The model assignment factor is the 16 cells (`cell`).

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w3_endorse.rds"
output_dir <- "studies/baxter-king_etal_2025_study_e1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c(control = "Control", trump = "Trump", trumpfauci = "Trump + Fauci", fauci = "Fauci", spiritual = "Spiritual/Religious Leader",
  insurance = "Health Insurance", pharmacy = "Pharmacy", physician = "Personal Physician")
framings <- c(personal = "A (Personal)", social = "B (Social)")
endorsers <- setdiff(names(arms), "control")

# The deposit's seven-point party ID (`pid_7`) and its imputed covariates are the paper's adjustment set.
dat <-
  read_rds(path.expand(data_path)) |>
  mutate(
    Z = factor(names(arms)[match(as.character(Z), arms)], levels = names(arms)),
    framing = factor(names(framings)[match(as.character(experiment_arm), framings)], levels = names(framings)),
    cell = factor(str_c(Z, "_", framing), levels = str_c(rep(names(arms), each = 2), "_", rep(names(framings), 8))),
    pid_7 = as.numeric(demo_pid7),
    race = covariate_pre_lucid_race_hispanic_binned,
    age = covariate_pre_lucid_age,
    gender = covariate_pre_lucid_gender,
    income = covariate_pre_lucid_household_income_imputed_three_groups,
    education = covariate_pre_lucid_education_binned,
    worried = covariate_pre_ucla_covid_worried_about_continuous_0_1_imputed,
    risk_month = covariate_pre_ucla_covid_risk_month_continuous_0_1_imputed,
    risk_comparative = covariate_pre_ucla_covid_risk_comparative_continuous_0_1_imputed,
    risk_lifetime = covariate_pre_ucla_covid_risk_lifetime_continuous_0_1_imputed,
    flu_shot = covariate_pre_ucla_flu_last_year_yes_binary_imputed,
    Y = as.numeric(Y),
    unit = row_number()
  ) |>
  select(unit, weights, Z, framing, cell, Y, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot)
stopifnot(nrow(dat) == 14906, !anyNA(dat))

# The published Lin adjustment set (the deposit's `ols_formula_covariates`), as a formula for lm_lin().
lin_covariates <- ~ pid_7 + race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot
