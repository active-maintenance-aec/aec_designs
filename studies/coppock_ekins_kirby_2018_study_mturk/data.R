# Coppock, Ekins, and Kirby (2018), MTurk op-ed panel: the realized sample ----
# Two op-ed experiments with the same protocol. In the MTurk experiment 3,571 subjects each read one
# of five newspaper op-eds (Amtrak, climate, flat tax, veterans, Wall Street) or a control article
# (the sixth arm); in the elite experiment 2,181 policy professionals from an email list read one of
# four of the same op-eds (no climate op-ed) or a control article. The deposit holds both samples as
# data frames with the arm (`Z`) as a column. Wave 1 is the survey in which the op-ed was read, with
# the outcomes measured right after; wave 2 (10 days) and wave 3 (30 days, MTurk only) are
# recontacts. The outcomes are composite scales of four items on each issue, standardized on the
# wave 1 control group. Wave 1 is complete; wave 2 reached 2,998 MTurk subjects and 1,358 elite
# subjects; wave 3 reached 2,451 MTurk subjects. Every outcome is post-treatment: the deposit holds
# no pre-treatment measure of the outcomes, so the covariates are demographics and party.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/coppock_ekins_kirby_2018/original"
output_dir <- "studies/coppock_ekins_kirby_2018_study_mturk/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(file.path(path.expand(data_path), "mturk_opeds_cleaned.RData"))
load(file.path(path.expand(data_path), "elite_opeds_cleaned.RData"))

# Issue stems in the deposit's column names, and the arm that targets each issue ----
issues <- c("amtrak", "flat", "vets", "wall", "climate")
arm_of <- c(amtrak = "amtrak", flat = "paul", vets = "veterans", wall = "wallstreet", climate = "climate")
arms <- c("control", "amtrak", "climate", "paul", "veterans", "wallstreet")
outcome_names <- str_c("scale_", rep(issues, each = 3), "_w", rep(1:3, times = length(issues)))

# Demographics and party, coded numerically; the few missing values take the sample mean (the
# elite sample has no ideology for 278 subjects, a category of its own) ----
prepare <- function(d, sample) {
  d |>
    mutate(
      sample = sample,
      pid_7 = if_else(is.na(pid_7), mean(pid_7, na.rm = TRUE), pid_7),
      female = if_else(is.na(female), mean(female, na.rm = TRUE), female),
      educ = as.numeric(educ_5),
      age = if_else(is.na(age_5), mean(as.numeric(age_5), na.rm = TRUE), as.numeric(age_5)),
      nonwhite = as.numeric(race_4 != "White"),
      ideo_liberal = as.numeric(ideo_5 == "Liberal" & !is.na(ideo_5)),
      ideo_conservative = as.numeric(ideo_5 == "Conservative" & !is.na(ideo_5)),
      ideo_libertarian = as.numeric(ideo_5 == "Libertarian" & !is.na(ideo_5)),
      ideo_other = as.numeric(ideo_5 == "Other" & !is.na(ideo_5)),
      ideo_missing = as.numeric(is.na(ideo_5)),
      Z = factor(as.character(Z), levels = arms)
    ) |>
    rename_with(\(x) str_replace(x, "^dv_(.*)_scale_(w[123])$", "scale_\\1_\\2"), matches("^dv_.*_scale_w[123]$"))
}

dat_mturk <- prepare(mturk_opeds, "mturk") |> mutate(panel = responded_w2 & responded_w3)
dat_elite <- prepare(elite_opeds, "elite") |> mutate(panel = responded_w2)

covariates <- c("pid_7", "female", "educ", "age", "nonwhite", "ideo_liberal", "ideo_conservative", "ideo_libertarian", "ideo_other", "ideo_missing")
keep <- c("sample", "subject_id", "Z", "panel", covariates)
dat <-
  bind_rows(
    select(dat_mturk, all_of(keep), any_of(outcome_names)),
    select(dat_elite, all_of(keep), any_of(outcome_names))
  ) |>
  mutate(unit = row_number(), .before = 1)
