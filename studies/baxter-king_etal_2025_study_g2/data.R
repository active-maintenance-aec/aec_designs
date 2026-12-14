# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-2: the realized sample ----
# The UCLA COVID-19 Health and Politics Project, wave 6 (June 2021), fielded to Lucid respondents
# who were unvaccinated. Each respondent read a short vignette about an activity (a concert, a
# restaurant, a sports team's game, or a trip), told either from a friend's point of view or in
# the first person ("solo"), in which a vaccine mandate either applied (`Z` is "Treatment") or did
# not ("Control"). The deposited outcome `Y` is 1 for "definitely" or "probably" would get
# vaccinated in that situation and 0 otherwise. The deposit also carries `Y2_go`, whether the
# respondent would go to the event, with Y = 1 only where Y2_go = 1; no published table, figure,
# or in-text claim uses it (it appears in no script of the deposit or of the maintained
# reproduction), so it is not declared.
#
# The deposited file is the paper's analysis file (`data_w6_vignette.rds`, 10,275 respondents),
# and its regressions use all of it: the table's per-cell Ns sum to 10,275, and the deposit's
# imputed covariates have no missing values. The inventory's 10,275 matches; the README's table
# of the article's Ns prints 10,298. Each respondent has a mandate arm (`Z`), an activity
# (`arm_activity`, identical to `scenario_exp_activity`), a version (`arm_anchor_self_friend`,
# identical to `scenario_exp_anchored`), and a raking weight (`weights`, mean 0.99, from 0.0002
# to 5.0) that carries the Lucid sample to the national margins.
#
# Assignment is not documented. It is a 2 x 4 x 2 factorial (mandate, activity, version), 16 cells
# of 589 to 708 respondents. `assignment_procedure()` is run in diagnose.R on the 16 cells at
# equal shares and its chi-square quoted on the page; the model's assignment factor is the 16
# cells (`cell`).

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("R/assignment.R")

data_path <- "~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w6_vignette.rds"
output_dir <- "studies/baxter-king_etal_2025_study_g2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

activities <- c("concert", "restaurant", "team", "trip")
versions <- c("friend", "solo")

# The reference control cell ----
# model_set() takes one condition as the control, and in the ex ante models every other control
# cell, and the control side of every mandate cell, starts from that cell's outcomes. The
# reference is the control cell whose weighted control mean (0.193, team and friend) is closest to
# the weighted mean over all control respondents (0.187); the eight control means run from 0.148
# to 0.230.
reference_cell <- "control_team_friend"

# The deposit's seven-point party ID (`pid_7`) and its imputed covariates are the paper's adjustment set.
file_dat <- read_rds(path.expand(data_path))
cell_levels <-
  expand_grid(Z = c("control", "mandate"), activity = activities, version = versions) |>
  mutate(cell = str_c(Z, "_", activity, "_", version)) |>
  pull(cell)
cell_levels <- c(reference_cell, setdiff(cell_levels, reference_cell))

dat <-
  file_dat |>
  mutate(
    Z = factor(if_else(Z == "Control", "control", "mandate"), levels = c("control", "mandate")),
    activity = factor(arm_activity, levels = activities),
    version = factor(arm_anchor_self_friend, levels = versions),
    cell = factor(str_c(Z, "_", activity, "_", version), levels = cell_levels),
    pid_7 = as.numeric(pid_7),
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
  select(unit, weights, Z, activity, version, cell, Y, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot)
stopifnot(nrow(dat) == 10275, !anyNA(dat), all(dat$Y %in% 0:1), !anyNA(dat$cell))
stopifnot(identical(as.character(file_dat$arm_activity), as.character(file_dat$scenario_exp_activity)),
  identical(as.character(file_dat$arm_anchor_self_friend), as.character(file_dat$scenario_exp_anchored)))

# The published Lin adjustment set (the deposit's `ols_formula`), as a formula for lm_lin().
lin_covariates <- ~ pid_7 + race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot
