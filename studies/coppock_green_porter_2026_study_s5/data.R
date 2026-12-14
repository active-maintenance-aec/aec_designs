# Coppock, Green, and Porter (2026), Survey Study 5: three or six videos against placebos, as run ----
# A panel (platform not stated in the deposit) of 4,600 respondents took a pre-treatment survey (the
# "_pre" columns). 2,663 of them were assigned, in a second wave, to one of four conditions: three
# placebo videos (`placebo_3`), six placebo videos (`placebo_6`), three treatment videos (`treat_3`), or
# six (`treat_6`), the treatment videos drawn from six Democratic campaign videos. The other 1,937
# respondents were never assigned (no arm, no video) and drop out of the declared sample. Of the 2,663
# assigned, 2,540 answered the post-treatment party identification question; the 123 who did not
# answered a smaller share in the video arms, and the published regressions use the 2,540. The 123 are
# fixed nonresponders in the declaration: NA in every potential-outcome column. The outcome is
# `pid_7_post`, party identification on a seven-point scale (1 = strong Democrat, 7 = strong
# Republican), so a negative effect moves respondents toward the Democrats. The paper pools the two
# placebo conditions as the zero-dose arm (`dosage_continuous` 0). `pid_7_post_3` is the third wave's
# answer, kept only to check the published Figure A.4 estimates, which are on it. The deposit's
# cleaned file is the maintained reproduction's input; the deposit ships no raw data and no weights.
#
# Covariates are the pre-treatment party identification, age, sex, education, and race (white, missing
# for 174 assigned respondents, filled with the sample mean and flagged); political interest and
# political knowledge were asked of only 38 percent of respondents and are not used.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_green_porter_2026"
output_dir <- "studies/coppock_green_porter_2026_study_s5/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c("placebo_3", "placebo_6", "treat_3", "treat_6")
covariates <- c("pid_7_pre", "age_pre", "female_pre", "educ_5_pre", "white_pre", "white_missing")

# All 4,600 respondents of the study, kept to count the unassigned ----
survey <-
  read_rds(path.expand(file.path(archive, "original/clean_survey_experiments.rds"))) |>
  filter(study == "study_5_dosage")

# The declared units: the 2,663 respondents who were assigned a condition ----
dat <-
  survey |>
  filter(!is.na(dosage_continuous)) |>
  mutate(
    unit = row_number(),
    Z = factor(assignment, levels = arms),
    white_missing = as.numeric(is.na(white_pre)),
    white_pre = if_else(is.na(white_pre), mean(white_pre, na.rm = TRUE), white_pre),
    Y = pid_7_post,
    Y3 = pid_7_post_3,
    responded_2 = responded_post,
    responded_3 = responded_post_3
  ) |>
  select(unit, Z, Y, Y3, responded_2, responded_3, dosage_continuous, all_of(covariates))
stopifnot(nrow(survey) == 4600, nrow(dat) == 2663, !anyNA(dat[covariates]), !anyNA(dat$Z), sum(!is.na(dat$Y)) == 2540)
