# Guess and Coppock (2020), Study 2: the realized sample ----
# An MTurk experiment on the minimum wage. Respondents answered two pre-treatment items (support for
# raising the federal minimum wage on a 7-point scale, `favor_T1_recode`, and the dollar amount they
# prefer, `amount_T1`, from 0 to 25), watched two short videos in sequence, and answered the same two
# items again (`_T2`). There are four persuasive videos (pro or con, said by a young or an old speaker)
# and a placebo. Each respondent was assigned one of 13 conditions: the 12 ordered pairs of two
# different persuasive videos and a placebo pair (the README says 13 conditions). The deposit
# collapses the 13 into seven `condition_type` values, which ignore the order of the two videos:
# Placebo, Con Young / Con Old, Pro Old / Con Old, Pro Old / Con Young, Pro Young / Con Old,
# Pro Young / Con Young, and Pro Young / Pro Old (the inventory's seven). Two types carry
# information (both videos pro, `positive_information` = 1, and both con, `negative_information` = 1),
# and the four pro-and-con types, like the placebo, carry none. The paper's regressions are fit
# within three groups defined by the pre-treatment items (`initial_position`: opponents of a raise,
# moderates, and proponents). The deposit has 1,169 rows (the text says 1,170; Table 4's cell sizes
# sum to 1,169), every one with both post-treatment outcomes and every covariate, so the declared
# sample is the deposit. A third wave (`_T3`) reached about 1,020 respondents and is not in Tables 4 to 6.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/guess_coppock_2020/original/GC_Study_2.RData"
output_dir <- "studies/guess_coppock_2020_study_2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(data_path))

# The arm is a factor with the placebo first. The covariates are the paper's: the two pre-treatment
# outcomes, age band, sex, ideology, party, and education. Ideology and party stay factors (the
# published regressions fit them as factors); the model set's own dummies are built in schedules.R.
arms <- c("Placebo", "ConYoung_ConOld", "ProOld_ConOld", "ProOld_ConYoung", "ProYoung_ConOld", "ProYoung_ConYoung", "ProYoung_ProOld")
dat <-
  study_2 |>
  mutate(
    Z = factor(as.character(condition_type), levels = arms),
    group = factor(initial_position, levels = c("con_raise", "inconsistent_raise", "pro_raise")),
    unit = row_number()
  ) |>
  select(unit, anon_id, condition, Z, group, favor_T1_recode, amount_T1, age, male, ideology, partyid, education, favor_T2_recode, amount_T2)

covariates_published <- c("favor_T1_recode", "amount_T1", "age", "male", "ideology", "partyid", "education")
