# Peyton, Huber, and Coppock (2022), Study 4: the realized sample ----
# Study 4 asks whether federal spending on "welfare" gets less support than spending on
# "assistance to the poor". The Yale Lucid replication ran it in ten weekly waves (weeks 1 to
# 4, 6 to 8, and 11 to 13); weeks 5 and 9 asked every respondent both wordings, so the paper
# calls them observational and leaves them out of the experimental summary, and so does this
# declaration. In weeks 1 to 4 and 6 to 12 the arm is the column welfare_Z (1 = welfare,
# 0 = assistance to the poor); in week 13 every respondent answered both wordings in a random
# order and the paper uses only the one asked first (welfare_Z_first), so the answer to the
# first wording is the outcome. The outcome is the respondent's wish for federal spending on
# the program: increased (1), kept the same (0), decreased (-1). Respondents with no recorded
# arm (192 in week 1, 75 in week 4, 103 in week 13) were not in the experiment and drop out.
# Some respondents with an arm gave no answer; their outcome is held fixed as missing.
# Covariates are the demographics and the week, all pre-treatment.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/peyton_huber_coppock_2022/original/phc_replications.rds"
output_dir <- "studies/peyton_huber_coppock_2022_study_4/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

experimental_weeks <- str_c("YCLS Week ", c(1:4, 6:8, 11:13))
week_dummies <- str_c("week_", c(2:4, 6:8, 11:13))
covariates <- c(week_dummies, "age_7", "female", "black", "aapi", "other_race", "midwest", "south", "west", "education_6", "pid_7")

dat <-
  read_rds(data_path) |>
  filter(week %in% experimental_weeks) |>
  mutate(
    week = as.integer(str_extract(week, "[0-9]+$")),
    welfare_Z = if_else(week == 13, welfare_Z_first, welfare_Z),
    Y = case_when(
      week == 13 & welfare_Z_first == 0 ~ welfare_gss_atp_n,
      week == 13 & welfare_Z_first == 1 ~ welfare_gss_welfare_n,
      .default = welfare_Y_n
    ),
    Z = factor(if_else(welfare_Z == 1, "welfare", "poor"), levels = c("welfare", "poor")),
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
    pid_7 = replace_na(pid_7, 4)
  ) |>
  filter(!is.na(Z)) |>
  mutate(
    week_2 = as.numeric(week == 2), week_3 = as.numeric(week == 3), week_4 = as.numeric(week == 4),
    week_6 = as.numeric(week == 6), week_7 = as.numeric(week == 7), week_8 = as.numeric(week == 8),
    week_11 = as.numeric(week == 11), week_12 = as.numeric(week == 12), week_13 = as.numeric(week == 13)
  ) |>
  select(week, Z, Y, all_of(covariates))
