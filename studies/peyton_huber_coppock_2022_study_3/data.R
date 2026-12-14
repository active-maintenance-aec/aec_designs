# Peyton, Huber, and Coppock (2022), Study 3: the realized sample ----
# Study 3 replicates Tversky and Kahneman's Asian disease problem: respondents chose between a
# sure-thing program and a risky one, described either as lives saved (gain frame) or as lives
# lost (loss frame). The outcome AD_Y_pfp is 1 for the risky program, and the arm AD_Z_loss is 1
# for the loss frame. The paper uses five weekly Lucid waves: weeks 1 and 3 asked only this
# experiment, and weeks 7, 8, and 13 crossed the frame with a party cue on the sure-thing
# program (none, Democrats', or Republicans', Study 5). The paper's Study 3 keeps the no-cue
# cell of those three weeks (the filter AD_Z_party_sure_thing == "None" in appendix_section_a.R),
# so its rows in weeks 7, 8, and 13 are the no-cue cell of Study 5: the same respondents, one
# randomization of frame and cue, and AD_Y_pfp is one minus Study 5's AD_Y_sure_thing. The
# respondents with a frame and no cue are the declared sample. Some of them gave no answer; their
# outcome is held fixed as missing. Covariates are the demographics and the week, all
# pre-treatment.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/peyton_huber_coppock_2022/original/phc_replications.rds"
output_dir <- "studies/peyton_huber_coppock_2022_study_3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

study_weeks <- str_c("YCLS Week ", c(1, 3, 7, 8, 13))
week_dummies <- str_c("week_", c(3, 7, 8, 13))
covariates <- c(week_dummies, "age_7", "female", "black", "aapi", "other_race", "midwest", "south", "west", "education_6", "pid_7")

# The frame as assigned, before the cut to the no-cue cell, for the assignment check in diagnose.R.
frame <-
  read_rds(data_path) |>
  filter(week %in% study_weeks, !is.na(AD_Z_loss)) |>
  mutate(week = as.integer(str_extract(week, "[0-9]+$")))

dat <-
  frame |>
  filter(is.na(AD_Z_party_sure_thing) | AD_Z_party_sure_thing == "None") |>
  mutate(
    Y = AD_Y_pfp,
    Z = factor(if_else(AD_Z_loss == 1, "loss", "gain"), levels = c("gain", "loss")),
    age_7 = as.numeric(factor(x_age)),
    female = as.numeric(x_sex == "Female"),
    black = as.numeric(x_race == "Black"),
    aapi = as.numeric(x_race == "AAPI"),
    other_race = as.numeric(x_race == "Other race"),
    midwest = as.numeric(x_region == "Midwest"),
    south = as.numeric(x_region == "South"),
    west = as.numeric(x_region == "West"),
    education_6 = as.numeric(factor(x_education, levels = c("No high school diploma", "High school diploma", "Some college", "Associate's degree", "Bachelor's degree", "Graduate degree"))),
    pid_7 = x_pid7,
    education_6 = replace_na(education_6, round(mean(education_6, na.rm = TRUE))),
    pid_7 = replace_na(pid_7, 4),
    week_3 = as.numeric(week == 3), week_7 = as.numeric(week == 7),
    week_8 = as.numeric(week == 8), week_13 = as.numeric(week == 13)
  ) |>
  select(week, Z, Y, all_of(covariates))
