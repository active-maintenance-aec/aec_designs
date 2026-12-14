# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-3: CDC mask guidance, September 2021 ----
# The UCLA COVID-19 Health and Politics Project, wave 7 (September 2021), fielded to Lucid
# respondents. Each respondent was asked what everyone, vaccinated or not, should do about
# wearing masks inside public places, after a preamble that did or did not say what the CDC
# recommends. The control wording gives no source; the treatment wording adds that the CDC
# recommends the more restrictive policy ("Following CDC recommendations, everyone should continue
# to do this for a little while longer regardless of vaccination status"). The deposited outcome
# is 1 for either wording of the more restrictive policy (everyone should continue masking, with
# or without the CDC preamble) and 0 for the two other answers ("everyone should stop" and
# "vaccinated people don't need to"). The deposit carries the answer as four labels, two of which
# are one category with and without the preamble, so the outcome is binary. Y points the other way
# from G-1's (more restrictive here, less restrictive there), and the effect of the CDC preamble is
# smaller. The deposited file is `data_w7_cdcmask.rds` (32,943 respondents). The maintained
# reproduction's G-3 is this file; the deposit's own equivalence table swaps the labels of G-1 and
# G-3 (README, "The rows of the guidance equivalence table are swapped"). The paper's regressions
# drop the 10 respondents with a missing race and ethnicity, so they use 32,933 (16,490 control
# and 16,443 treatment); the declaration uses the same 32,933. Each respondent has an arm (`Z`), a
# raking weight (`weights`, mean 1.00, from 0 to 5.3), and a party identification (`pid_7`, seven
# points, and `party`, its collapse to Democrat, Independent, or Republican).
#
# Assignment is not documented. The arms are 16,496 control and 16,447 treatment in the file:
# simple random assignment at one half would give a difference at least that large 79 percent of
# the time, and complete assignment would give 16,471 or 16,472 in each arm. `assignment_procedure()`
# is run in diagnose.R and its chi-square is quoted on the page.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("R/assignment.R")

data_path <- "~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w7_cdcmask.rds"
output_dir <- "studies/baxter-king_etal_2025_study_g3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

file_dat <- read_rds(path.expand(data_path))
stopifnot(nrow(file_dat) == 32943)

# The deposit's seven-point party ID (`pid_7`) and its imputed covariates are the paper's adjustment set.
dat <-
  file_dat |>
  mutate(
    Z = factor(if_else(Z == "Control", "control", "treatment"), levels = c("control", "treatment")),
    party = factor(as.character(pid7_collapsed), levels = c("Democrat", "Independent", "Republican")),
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
  select(weights, Z, Y, party, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot) |>
  # The paper's regressions drop respondents with a missing covariate (10 in G-3, all missing race).
  filter(!if_any(everything(), is.na)) |>
  mutate(unit = row_number(), .before = 1)
stopifnot(nrow(dat) == 32933, all(dat$Y %in% 0:1), sum(is.na(file_dat$covariate_pre_lucid_race_hispanic_binned)) == 10)

# The published Lin adjustment set (the deposit's `ols_formula_covariates`), as formulas for lm_lin().
# Within a party, party ID is constant, so the within-party set drops it (`ols_formula_within_party`).
lin_covariates <- ~ pid_7 + race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot
