# Coppock and Green (2022), Study 1, the Lucid op-ed replication: the realized sample ----
# Study 1 has three samples. The MTurk and elite samples are Coppock, Ekins, and Kirby's (2018)
# subjects and are declared once, under that paper (coppock_ekins_kirby_2018_study_mturk); this
# study declares the third, a Lucid replication fielded by Coppock and Green in the survey that
# also carries Studies 2 and 4 (their own randomizations, crossed with it and not declared here).
# 2,976 respondents each read one of five newspaper op-eds (Amtrak, climate, flat tax, veterans,
# Wall Street) or a control article (`Z`, six arms). The paper sets the climate op-ed aside, so
# its estimates use the other 2,524 respondents: a control article and four op-eds, each moving
# the four opinion items on its own issue. The 16 outcomes (four items on each of four issues, the
# deposit's `dv_*_s_w1`) are the raw item divided by the MTurk control group's standard deviation,
# coded so that larger values agree with the op-ed's author. The climate items are in the deposit
# but not in the paper's analysis, so they are not declared. Only wave 1 exists for this sample.
# Item nonresponse (23 to 28 respondents per item, 576 for the Amtrak spending item) is held
# fixed across arms.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_dir <- "~/git_projects/active_maintenance/coppock_green_2022/original"
output_dir <- "studies/coppock_green_2022_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c("control", "amtrak", "climate", "paul", "veterans", "wallstreet")
issues <- c("wall", "amtrak", "vets", "flat")
arm_of <- c(wall = "wallstreet", amtrak = "amtrak", vets = "veterans", flat = "paul")
outcomes <- str_c(rep(issues, each = 4), "_", rep(1:4, times = 4))
covariates <- c("pid_7", "female", "educ", "age", "nonwhite", "ideo_liberal", "ideo_conservative")

raw <- read_rds(file.path(data_dir, "studies_1_2_replications_lucid_cleaned.rds"))

dat <-
  raw |>
  transmute(
    Z = factor(as.character(Z), levels = arms),
    pid_7 = as.numeric(pid_7), female = as.numeric(female), educ = as.numeric(educ_5), age = as.numeric(age_5),
    nonwhite = as.numeric(race_4 != "White"),
    ideo_liberal = as.numeric(ideo_5 == "Liberal"),
    ideo_conservative = as.numeric(ideo_5 == "Conservative"),
    across(all_of(str_c("dv_", outcomes, "_s_w1")), \(x) x, .names = "{str_remove(str_remove(.col, '^dv_'), '_s_w1$')}")
  ) |>
  mutate(unit = row_number(), .before = 1)
stopifnot(all(outcomes %in% names(dat)), nrow(dat) == 2976)
