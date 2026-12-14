# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-5: holiday surge information for children, October 2022 ----
# The UCLA COVID-19 Health and Politics Project, wave 8 (October 2022), fielded to Lucid respondents
# who live with children who are not vaccinated. Each respondent was asked how likely they were to
# vaccinate the eligible, unvaccinated children in their household. The control wording asks the
# question alone; the treatment wording first gives information about the holiday surge (the
# deposit's `bivalent_exp_kid_vacc` is the question; the information text is not in the deposit).
# The answers are five (extremely likely, very likely, somewhat likely, not at all likely, not
# sure). The deposited outcome is 1 for the first three and 0 for the other two, so "not sure"
# counts as 0. The deposited file is `data_w8_child_vaccine.rds` (1,711 respondents, 893 control and
# 818 treatment), which is also the N of the paper's Table 3: no respondent drops from the
# regression. Each respondent has an arm (`Z`), a raking weight (`weights`, mean 1.04, from 0 to
# 5.0), and a seven-point party identification (`pid_7`).
#
# The wave 8 experiments I-3, I-4, and I-5 share one randomization: `bivalent_assignment` agrees
# across the three files for every respondent who is in more than one (1,707 of I-5's 1,711 are in
# I-3, and 266 are in both I-4 and I-5), and the deposit's file of every wave 8 respondent
# (`data_w8_bivalent_all.rds`) carries it for 10,700. Each experiment has its own sample, outcome,
# and estimators, so each is declared as its own study (see the page). Assignment is not
# documented. `assignment_procedure()` is run in diagnose.R on the experiment's arms and on all
# 10,700 assigned respondents, and both are quoted on the page.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("R/assignment.R")

data_path <- "~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w8_child_vaccine.rds"
output_dir <- "studies/baxter-king_etal_2025_study_i5/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

file_dat <- read_rds(path.expand(data_path))
stopifnot(nrow(file_dat) == 1711)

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
  # The paper's regressions drop respondents with a missing covariate (none in I-5: the covariates are the deposit's imputed versions).
  filter(!if_any(everything(), is.na)) |>
  mutate(unit = row_number(), .before = 1)
stopifnot(nrow(dat) == 1711, all(dat$Y %in% 0:1), nrow(dat) == nrow(file_dat), table(dat$Z) == c(893, 818))

# The published Lin adjustment set (the deposit's `ols_formula`).
lin_covariates <- ~ pid_7 + race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot
