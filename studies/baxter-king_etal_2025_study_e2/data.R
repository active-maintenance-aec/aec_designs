# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-2: the realized sample ----
# The UCLA COVID-19 Health and Politics Project, wave 5 (April 2021), fielded to Lucid respondents
# who were not vaccinated. Each respondent was told that a named person endorses a COVID-19 vaccine
# (one of eight endorsements: Trump, Trump and Fauci, Fauci, Obama, Biden, Biden and Fauci, Jorge
# Ramos, or LeBron James) or nothing (control), and was asked how likely they were to get the
# vaccine. The outcome Y is 1 for "very likely" or "somewhat likely" and 0 for "somewhat unlikely" or
# "very unlikely". Unlike E-1 there is no second factor. The deposited file is `data_w5_endorse.rds`
# (7,197 respondents, 787 to 847 per arm), which is also the sample the paper's regressions use (each
# regression uses the control group and one endorsement arm; none drops a respondent for a missing
# covariate). Every respondent has an arm (`Z`; the deposit stores it as a factor whose first level is
# Obama, so it is releveled here with control first), a raking weight (`weights`, mean 1.03, from 0
# to 5.0), and a seven-point party identification (`pid_7`).
#
# Assignment is not documented. `assignment_procedure()` is run in diagnose.R on the nine arm sizes
# at one ninth each, and its chi-square is quoted on the page. The paper's Table 1 N for E-2 is the
# deposit's N (the maintained reproduction's errata concern the article's total only).

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("R/assignment.R")

data_path <- "~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w5_endorse.rds"
output_dir <- "studies/baxter-king_etal_2025_study_e2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c(control = "Control", trump = "Trump", trumpfauci = "Trump + Fauci", fauci = "Fauci", obama = "Obama", biden = "Biden",
  bidenfauci = "Biden + Fauci", ramos = "Jorge Ramos", james = "Lebron James")
endorsers <- setdiff(names(arms), "control")

file_dat <- read_rds(path.expand(data_path))
stopifnot(nrow(file_dat) == 7197)

# The deposit's seven-point party ID (`pid_7`) and its imputed covariates are the paper's adjustment set.
dat <-
  file_dat |>
  mutate(
    Z = factor(names(arms)[match(as.character(Z), arms)], levels = names(arms)),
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
  select(unit, weights, Z, Y, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot)
stopifnot(nrow(dat) == 7197, !anyNA(dat), all(dat$Y %in% 0:1), !anyNA(dat$Z), all(table(dat$Z) > 700))

# The published Lin adjustment set (the deposit's `ols_formula_covariates`), as a formula for lm_lin().
lin_covariates <- ~ pid_7 + race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot
