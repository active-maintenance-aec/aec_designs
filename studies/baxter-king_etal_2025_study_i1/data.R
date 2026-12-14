# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-1: contagiousness conversation, September 2021 ----
# The UCLA COVID-19 Health and Politics Project, wave 7 (September 2021), fielded to Lucid
# respondents who were not vaccinated. Each respondent was asked how a conversation about the
# contagiousness of COVID-19 would affect their decision to get vaccinated. The control wording
# gives limited information; the treatment wording gives detailed information. The conversation
# was attributed to one of three sources (a doctor, a friend, or the CDC), randomized
# independently of the information, so the deposit's `contagious_exp_assign` (A to F) names one of
# six cells (two information levels by three sources). The paper pools the sources: its
# regressions compare detailed with limited information, and a joint test that the source does
# not matter has p = 0.91 (the maintained reproduction's `text_guidance_information_claims.csv`).
# The deposited outcome is 1 if the respondent says the conversation would make them more likely to
# get vaccinated, and 0 for "It wouldn't affect my decision" and "Less likely". The deposited file
# is `data_w7_contagiousness.rds` (8,661 respondents); the paper's regressions drop the 2 with a
# missing race and ethnicity, so they use 8,659 (4,311 control and 4,348 treatment). Each respondent
# has an arm (`Z`), a source (`source`), a raking weight (`weights`, mean 0.92, from 0 to 5.3), and a
# seven-point party identification (`pid_7`).
#
# Assignment is not documented. `assignment_procedure()` is run in diagnose.R on the six cells and
# its chi-square is quoted on the page.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("R/assignment.R")

data_path <- "~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w7_contagiousness.rds"
output_dir <- "studies/baxter-king_etal_2025_study_i1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

file_dat <- read_rds(path.expand(data_path))
stopifnot(nrow(file_dat) == 8661)

# The deposit's seven-point party ID (`pid_7`) and its imputed covariates are the paper's adjustment set.
dat <-
  file_dat |>
  mutate(
    Z = factor(if_else(Z == "Control", "control", "treatment"), levels = c("control", "treatment")),
    source = factor(contagious_exp_arm, levels = c("CDC", "Doctor", "Friend")),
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
  select(weights, Z, source, Y, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot) |>
  # The paper's regressions drop respondents with a missing covariate (2 in I-1, both missing race).
  filter(!if_any(everything(), is.na)) |>
  mutate(unit = row_number(), .before = 1)
stopifnot(nrow(dat) == 8659, all(dat$Y %in% 0:1), sum(is.na(file_dat$covariate_pre_lucid_race_hispanic_binned)) == 2)

# The published Lin adjustment set (the deposit's `ols_formula`).
lin_covariates <- ~ pid_7 + race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot
