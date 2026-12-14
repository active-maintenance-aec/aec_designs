# Coppock, Green, and Porter (2026), Survey Study 1: the realized sample ----
# An MTurk panel of 1,674 respondents took a pre-treatment survey (the "_pre" columns) and, in a
# second wave, the assigned respondents saw one video (ten different Democratic campaign videos) or
# none and answered a post-treatment survey. 1,446 respondents were assigned an arm (`any_treat` is 0
# for 142 and 1 for 1,304); the other 228 have no arm, no video, and no post-treatment answer, and
# drop out of the declared sample (nothing in the deposit says why they were not assigned). Of the 1,446
# assigned, 1,434 answered the post-treatment party identification question (all 142 controls and
# 1,292 of the 1,304 treated), and the published regression uses those. The 12 who did not answer are
# fixed nonresponders: NA in every potential-outcome column. The outcome is `pid_7_post`, party
# identification on a seven-point scale (1 = strong Democrat, 7 = strong Republican), so a negative
# effect moves respondents toward the Democrats. The deposit's cleaned file is the maintained
# reproduction's input; the deposit ships no raw data, and no weights.
#
# Covariates are the pre-treatment party identification and six other pre-treatment measures
# (political interest, age, sex, education, race, and political knowledge), none missing.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_green_porter_2026"
output_dir <- "studies/coppock_green_porter_2026_study_s1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c("No video" = "control", "Issues (Firm A)" = "issues_a", "Performance (Firm A)" = "performance_a",
  "Charisma (Firm A)" = "charisma_a", "Social Identity (Firm A)" = "identity_a", "Generic (DNC)" = "generic_dnc",
  "Performance (Firm B)" = "performance_b", "Charisma (Firm B)" = "charisma_b", "Social Identity (Firm B)" = "identity_b",
  "Issues (Firm B, version 1)" = "issues_b1", "Issues (Firm B, version 2)" = "issues_b2")
covariates <- c("pid_7_pre", "follow_pol_pre", "age_pre", "female_pre", "educ_5_pre", "white_pre", "PK_score_pre")

# All 1,674 respondents of the study, kept to count the unassigned ----
survey <-
  read_rds(path.expand(file.path(archive, "original/clean_survey_experiments.rds"))) |>
  filter(study == "study_1_mturk")

# The declared units: the 1,446 respondents who were assigned an arm ----
dat <-
  survey |>
  filter(!is.na(any_treat)) |>
  mutate(
    unit = row_number(),
    Z = factor(as.character(Z_fac), levels = names(arms), labels = unname(arms)),
    Y = pid_7_post
  ) |>
  select(unit, Z, Y, any_treat, all_of(covariates))
stopifnot(nrow(dat) == 1446, !anyNA(dat[covariates]), !anyNA(dat$Z), sum(!is.na(dat$Y)) == 1434)
