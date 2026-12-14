# Coppock and Green (2022), Study 4 (the consistency correction): the realized samples ----
# Two Lucid surveys, an original (1,087 respondents) and a replication (2,976), each embedding the
# correction experiment with other independent experiments. Every respondent first said whether
# they favor smaller or larger government (`gov_size`) and whether federal education spending
# should rise, fall, or stay (`educ_spend`). A respondent is screened in (`screened`, the
# deposit's trap_set = 1) when the two answers conflict: smaller government with more education
# spending, or larger government with less. The correction (`Z`, control or correction) was
# randomized across all respondents (about half each, independently of the other experiments in
# the survey); the question names suggest only inconsistent respondents were shown the
# correction question (educ_spend_check_1 and _2), so the correction can move only screened
# respondents. The outcome is average federal spending preferences (`spend`, the mean of five
# items, each -1, 0, or 1, so on [-1, 1]). The paper analyses only the screened respondents and
# splits them by `gov_size`, where the correction should push the two groups in opposite
# directions. 24 replication respondents have no assignment and no screen and drop out of the
# declared sample (2,952); two screened original respondents have no outcome.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_dir <- "~/git_projects/active_maintenance/coppock_green_2022/original"
output_dir <- "studies/coppock_green_2022_study_4/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("pid_7", "female", "educ_5", "age_5")

original <-
  read_rds(file.path(data_dir, "study_2_lucid_clean.rds")) |>
  mutate(sample = "original", gov = c("small", "large")[as.numeric(gov_size)], Z_correction = as.numeric(Z_correction), trap_set = as.numeric(trap_set), age_5 = as.numeric(factor(age_5)), educ_5 = as.numeric(educ_5)) |>
  select(sample, gov, Z_correction, trap_set, spend_outcomes_average, pid_7, female, educ_5, age_5)
replication <-
  read_rds(file.path(data_dir, "studies_1_2_replications_lucid_cleaned.rds")) |>
  mutate(
    sample = "replication", gov = c("Smaller government with fewer services" = "small", "Larger government with more services" = "large")[gov_size],
    age_5 = as.numeric(age_5), educ_5 = as.numeric(educ_5)
  ) |>
  select(sample, gov, Z_correction, trap_set, spend_outcomes_average, pid_7, female, educ_5, age_5)

dat <-
  bind_rows(original, replication) |>
  filter(!is.na(Z_correction), !is.na(trap_set)) |>
  transmute(
    sample = factor(sample, levels = c("original", "replication")),
    Z = factor(c("control", "correction")[Z_correction + 1], levels = c("control", "correction")),
    screened = trap_set, gov = factor(gov, levels = c("small", "large")), spend = spend_outcomes_average,
    pid_7, female, educ_5, age_5
  ) |>
  mutate(unit = row_number(), .before = 1)
