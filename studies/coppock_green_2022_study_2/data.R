# Coppock and Green (2022), Study 2 (the religious exemption prime): the realized samples ----
# Two Lucid surveys, an original (1,087 respondents, Coppock and Green's own Study 2) and a
# replication (2,976, the same instrument), each embedding the prime with other independent
# experiments (the welfare wording of Appendix C.2, the correction of Study 4, a filler). Every
# respondent was asked whether employers may refuse to hire gay men and lesbians for religious
# reasons; the question's wording is the treatment (`Z_gays`): the control wording is the
# deposit's `gays_hiring`, the exemption wording is `gays_religious` (one column, `gays_employers`,
# holds whichever respondent saw). Four church-state items (whether local officials may decline
# to issue marriage licenses, support for a marriage amendment, prayer at football games, and
# support for a prayer amendment) followed, the same for every respondent. `Z_gays` is a 0/1
# column with no missing values in either file, so every respondent has an arm.
#
# The five outcomes are renamed to the paper's Table 2 columns: employers (1 to 7, the target),
# officials (0 or 1), ssm_amend, prayer, and prayer_amend (1 to 7).

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_dir <- "~/git_projects/active_maintenance/coppock_green_2022/original"
output_dir <- "studies/coppock_green_2022_study_2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("pid_7", "female", "educ_5", "age_5")
outcomes <- c("employers", "officials", "ssm_amend", "prayer", "prayer_amend")

pick_columns <- function(d, sample) {
  d |>
    transmute(
      sample = sample, Z_gays,
      employers = gays_employers, officials = ssm_exempt, ssm_amend = ssm_ammend, prayer = prayer_football, prayer_amend = prayer_ammend,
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
    Z = factor(c("control", "exemption")[Z_gays + 1], levels = c("control", "exemption")),
    unit = row_number(), .before = 1
  ) |>
  select(-Z_gays)
