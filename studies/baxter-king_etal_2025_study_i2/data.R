# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-2: Delta variant conversation, September 2021 ----
# The UCLA COVID-19 Health and Politics Project, wave 7 (September 2021), fielded to Lucid
# respondents who were not vaccinated. Each respondent was asked what they would do in a
# conversation with their doctor about getting vaccinated. The control wording asks the question
# without mention of the Delta variant; the treatment wording adds the information about the Delta
# variant (the deposit's `convo_exp_nodelta` and `convo_exp_delta`). The answers are four: let the
# doctor vaccinate you that same day, make an appointment to get vaccinated later and keep it,
# make an appointment and cancel it, and decline to be vaccinated. The deposited outcome is 1 for
# the first two (the respondent gets vaccinated) and 0 for the other two. The deposited file is
# `data_w7_doctordelta.rds` (8,692 respondents); the paper's regressions drop the 2 with a missing
# race and ethnicity, so they use 8,690 (4,354 control and 4,336 treatment). Each respondent has an
# arm (`Z`), a raking weight (`weights`, mean 0.92, from 0 to 5.3), and a seven-point party
# identification (`pid_7`).
#
# Assignment is not documented. `assignment_procedure()` is run in diagnose.R on the two arms and
# its chi-square is quoted on the page.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("R/assignment.R")

data_path <- "~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w7_doctordelta.rds"
output_dir <- "studies/baxter-king_etal_2025_study_i2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

file_dat <- read_rds(path.expand(data_path))
stopifnot(nrow(file_dat) == 8692)

# The deposit's seven-point party ID (`pid_7`) and its imputed covariates are the paper's adjustment set.
dat <-
  file_dat |>
  mutate(
    Z = factor(if_else(Z == "Control", "control", "treatment"), levels = c("control", "treatment")),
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
    Y = as.numeric(Y)
  ) |>
  select(weights, Z, Y, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot) |>
  # The paper's regressions drop respondents with a missing covariate (2 in I-2, both missing race).
  filter(!if_any(everything(), is.na)) |>
  mutate(unit = row_number(), .before = 1)
stopifnot(nrow(dat) == 8690, all(dat$Y %in% 0:1), sum(is.na(file_dat$covariate_pre_lucid_race_hispanic_binned)) == 2)

# The published Lin adjustment set (the deposit's `ols_formula`).
lin_covariates <- ~ pid_7 + race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot
