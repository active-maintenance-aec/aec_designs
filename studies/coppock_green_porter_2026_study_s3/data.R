# Coppock, Green, and Porter (2026), Survey Study 3: one, two, or three videos, as run ----
# A panel (platform not stated in the deposit) of 5,103 respondents took a pre-treatment survey (the
# "_pre" columns). The 3,426 who came back for the second wave were assigned a number of treatment
# videos, zero to three, each assigned respondent seeing three videos in all: the treatment videos
# (drawn from six Democratic campaign videos) and placebo videos for the rest (`dosage_continuous`
# 0 is three placebos). The other 1,677 respondents (1,588 invited and silent, 89 not invited) have no arm, no
# video, and no post-treatment answer, and drop out of the declared sample. Of the 3,426 assigned,
# 3,424 answered the post-treatment party identification question (869 of 870 controls and all of the
# others), and the published regressions use those; the two who did not are fixed nonresponders: NA in
# every potential-outcome column. The outcome is `pid_7_post`, party identification on a seven-point scale (1 = strong
# Democrat, 7 = strong Republican), so a negative effect moves respondents toward the Democrats.
# `pid_7_post_3` is the third wave's answer, kept only to check the published Figure A.4 estimates
# (the estimates there are on the third wave). The deposit's cleaned file is the maintained
# reproduction's input; the deposit ships no raw data, and no weights.
#
# Covariates are the pre-treatment party identification and six other pre-treatment measures
# (political interest, age, sex, education, race, and political knowledge), none missing.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_green_porter_2026"
output_dir <- "studies/coppock_green_porter_2026_study_s3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c("0" = "control", "1" = "dose_1", "2" = "dose_2", "3" = "dose_3")
covariates <- c("pid_7_pre", "follow_pol_pre", "age_pre", "female_pre", "educ_5_pre", "white_pre", "PK_score_pre")

# All 5,103 respondents of the study, kept to count the unassigned ----
survey <-
  read_rds(path.expand(file.path(archive, "original/clean_survey_experiments.rds"))) |>
  filter(study == "study_3_dosage")

# The declared units: the 3,426 respondents who were assigned a number of videos ----
dat <-
  survey |>
  filter(!is.na(dosage_continuous)) |>
  mutate(
    unit = row_number(),
    Z = factor(unname(arms[as.character(dosage_continuous)]), levels = unname(arms)),
    Y = pid_7_post,
    Y3 = pid_7_post_3,
    responded_2 = responded_post,
    responded_3 = responded_post_3
  ) |>
  select(unit, Z, Y, Y3, responded_2, responded_3, dosage_continuous, all_of(covariates))
stopifnot(nrow(survey) == 5103, nrow(dat) == 3426, !anyNA(dat[covariates]), !anyNA(dat$Z), sum(!is.na(dat$Y)) == 3424)
