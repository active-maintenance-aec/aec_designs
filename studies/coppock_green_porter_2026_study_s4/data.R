# Coppock, Green, and Porter (2026), Survey Study 4: three or six videos, as run ----
# A panel (platform not stated in the deposit) of 4,631 respondents took a pre-treatment survey (the
# "_pre" columns) and, in a second wave, was assigned one placebo video (the zero-dose arm,
# `dosage_continuous` 0), three treatment videos, or six, drawn from six Democratic campaign videos.
# Every enrolled respondent was assigned and every one answered the post-treatment party identification
# question, so nothing is lost between enrollment, assignment, and the outcome. The outcome is
# `pid_7_post`, party identification on a seven-point scale (1 = strong Democrat, 7 = strong Republican),
# so a negative effect moves respondents toward the Democrats. `pid_7_post_3` is the third wave's answer
# (answered by 27 percent), kept only to check the published Figure A.4 estimates, which are on it. The
# deposit's cleaned file is the maintained reproduction's input; the deposit ships no raw data and no
# weights. Which treatment videos a respondent saw is recorded as one indicator per video (the
# `video_all` string is empty for this study).
#
# Covariates are the pre-treatment party identification, age, sex, education, and race (white); political
# interest and political knowledge were not asked in this study (all missing), none of the five is missing.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_green_porter_2026"
output_dir <- "studies/coppock_green_porter_2026_study_s4/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c("0" = "control", "3" = "dose_3", "6" = "dose_6")
covariates <- c("pid_7_pre", "age_pre", "female_pre", "educ_5_pre", "white_pre")

# All 4,631 respondents of the study ----
survey <-
  read_rds(path.expand(file.path(archive, "original/clean_survey_experiments.rds"))) |>
  filter(study == "study_4_dosage")

# The declared units: every respondent, all of whom were assigned ----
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
stopifnot(nrow(survey) == 4631, nrow(dat) == 4631, !anyNA(dat[covariates]), !anyNA(dat$Z), sum(!is.na(dat$Y)) == 4631)
