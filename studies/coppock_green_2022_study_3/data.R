# Coppock and Green (2022), Study 3 (inequality information): the realized samples ----
# Two samples read the same instrument, which gives respondents information about income
# inequality (the treatment) and asks whether they believe inequality has grown (`manip`, the
# paper's manipulation check, 0 or 1) and how much they justify the economic system (`esj`, the
# paper's economic system justification index in standard units). The original is Trump and White's
# (2018) TESS/GfK survey (1,020 respondents, half assigned the inequality information, half a
# control passage: `control` and `treatment`); the replication is the paper's own Lucid run
# (1,187 respondents, three arms: `pure_control`, which sees neither passage, `control`, and
# `treatment`). The published tables are unweighted, so the GfK weights are not carried.
#
# In the original only a random third were asked the economic system justification item: the
# deposit's three question versions (`tw_scale_1`, `tw_scale_2`, `tw_scale_3`) are non-missing for
# 339, 338, and 336 respondents, and `tw_scale_3`'s respondents are those with `ESJ_s`. Seven
# respondents (three control, four treatment) have no version recorded. The replication asked the
# item of everyone. `version` records the original's question version for the assignment check.
#
# The covariates are party identification, sex, education, and age, all asked before the
# treatment (the deposit's cleaned files carry them in the same coding in both samples).

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_dir <- "~/git_projects/active_maintenance/coppock_green_2022/original"
output_dir <- "studies/coppock_green_2022_study_3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("pid_7", "female", "educ_5", "age_5")
outcomes <- c("manip", "esj")

original <-
  read_rds(file.path(data_dir, "original_trump_white_clean.rds")) |>
  mutate(
    sample = "original",
    version = case_when(!is.na(tw_scale_1) ~ "version 1", !is.na(tw_scale_2) ~ "version 2", !is.na(tw_scale_3) ~ "version 3", .default = "none recorded")
  )
replication <- read_rds(file.path(data_dir, "replication_trump_white_clean.rds")) |> mutate(sample = "replication", version = "asked of everyone")

dat <-
  bind_rows(original, replication) |>
  transmute(
    sample = factor(sample, levels = c("original", "replication")),
    Z = factor(as.character(tw_Z), levels = c("control", "treatment", "pure_control")),
    version, manip = tw_manip_1, esj = ESJ_s,
    pid_7, female, educ_5 = as.numeric(educ_5), age_5 = as.numeric(factor(age_5))
  ) |>
  mutate(unit = row_number(), .before = 1)
