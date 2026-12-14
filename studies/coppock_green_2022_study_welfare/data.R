# Coppock and Green (2022), the welfare wording experiment (Appendix Table C4): the realized samples ----
# The two Lucid surveys of Study 2, an original (1,087 respondents) and a replication (2,976), each
# embed a wording experiment on a question about welfare spending: half were asked whether the
# government spends too much, about the right amount, or too little on "welfare" (`welfare_welfare`),
# half on "aid to the poor" (`welfare_aid`); the deposit coalesces the two into one column. The wording
# is `Z_welfare` (a 0/1 character column, 1 the welfare wording, no missing values in either file), so
# every respondent has an arm; the control wording is "aid to the poor". Two further items follow the
# welfare question, asked identically in both arms: whether the government should reduce income
# inequality (`gov_reduce_ineq`, 1 to 7) and whether Medicaid is a good thing (`medicaid_good`, 0 or 1).
# The three outcomes are the paper's Table C4 columns: `welfare_good` (1 = too much, 2 = about right,
# 3 = too little), `gov_reduce_ineq`, and `medicaid_good`. The same surveys randomized the exemption
# wording of Study 2 (`Z_gays`) independently of this one; it is kept here only for the check on the
# crossing and is not declared.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_dir <- "~/git_projects/active_maintenance/coppock_green_2022/original"
output_dir <- "studies/coppock_green_2022_study_welfare/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("pid_7", "female", "educ_5", "age_5")
outcomes <- c("welfare_good", "gov_reduce_ineq", "medicaid_good")

pick_columns <- function(d, sample) {
  d |>
    transmute(
      sample = sample, Z_welfare, exemption = Z_gays, welfare_good, gov_reduce_ineq, medicaid_good,
      pid_7 = as.numeric(pid_7), female = as.numeric(female), educ_5 = as.numeric(educ_5), age_5 = as.numeric(factor(age_5))
    )
}

dat <-
  bind_rows(
    pick_columns(read_rds(file.path(data_dir, "study_2_lucid_clean.rds")), "original"),
    pick_columns(read_rds(file.path(data_dir, "studies_1_2_replications_lucid_cleaned.rds")), "replication")
  ) |>
  mutate(
    sample = factor(sample, levels = c("original", "replication")),
    Z = factor(c("control", "welfare")[as.numeric(Z_welfare) + 1], levels = c("control", "welfare")),
    unit = row_number(), .before = 1
  ) |>
  select(-Z_welfare)
