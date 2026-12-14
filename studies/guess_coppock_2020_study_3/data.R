# Guess and Coppock (2020), Study 3: the realized sample ----
# An MTurk replication of Lord, Ross, and Lepper (1979) on capital punishment. Respondents gave
# their support for capital punishment and their belief that it deters murder (both on 7-point
# scales, recoded so that 7 is the most supportive; `_T1`), read two short study summaries in
# sequence, and answered the same two items again (`_T2`). Each summary was pro (finds that capital
# punishment deters), con, or null, and the pair is one of six conditions: Null Null (NN), Pro Con
# (PC), Pro Null (PN), Pro Pro (PP), Con Null (CN), and Con Con (CC). The order of the two
# summaries and whether a summary used a cross-sectional or a time-series design were also
# randomized; the paper pools both, so the six conditions are the arms. The deposit has 686 rows
# (the paper's text says 683; Table 7's cell sizes sum to 686). Four respondents have no wave 1
# answers or demographics, so they belong to no group (`pro`, the pre-treatment support item above
# the midpoint) and to none of the published regressions: the declared sample is the 682 with a
# group, 395 opponents and 287 proponents. Both outcomes are complete for every row. A third wave
# (`_T3`) reached 58 respondents and is not in Tables 7 to 9.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/guess_coppock_2020/original/GC_Study_3.RData"
output_dir <- "studies/guess_coppock_2020_study_3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(data_path))

# The arm is a factor with the null-null control first. The covariates are the paper's: the two
# pre-treatment outcomes, age band, sex, ideology, education, and race. Ideology and race stay
# factors (the published regressions fit them as factors); the model set's own dummies are built
# in schedules.R.
dat <-
  study_3 |>
  filter(!is.na(pro)) |>
  mutate(
    Z = factor(as.character(condition_factor), levels = c("NN", "PC", "PN", "PP", "CN", "CC")),
    unit = row_number()
  ) |>
  select(unit, anon_id, Z, pro, support_recode_T1, deter_recode_T1, age, female, ideology, educ, race, support_recode_T2, deter_recode_T2)

covariates_published <- c("support_recode_T1", "deter_recode_T1", "age", "female", "ideology", "educ", "race")
