# Coppock, Gross, Porter, Thorson, and Wood (2023), Study 1: the realized sample ----
# Twenty-four survey experiments in eight panels (Panels 1 to 7, Panel 1 on both Lucid and MTurk),
# 17,629 respondents. Each respondent saw three topics (`fc` 1 to 3), and for each topic was assigned
# to control, misinformation, or misinformation followed by a fact-check. The deposit is one row per
# respondent and topic (52,887 rows); the unit of the declaration is the respondent-topic row, and an
# experiment is a panel by topic (`experiment`). The arm is a column. Belief certainty in the false
# claim (`outcome_w1`, 0 to 100) is the outcome; it is missing for 11 to 14 percent of rows on Lucid, 3
# percent on MTurk, and 50 percent in Panel 6, and those rows are fixed non-responders.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/coppock_etal_2023/original/data/all_panels_long.rds"
output_dir <- "studies/coppock_etal_2023_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates_published <- c(
  "lucid_pid_7n", "lucid_age", "lucid_race", "lucid_hhin", "political_knowledge_pre", "political_interest_pre",
  "cognitive_reflection_pre", "need_for_cognition_pre", "extraversion_pre", "agreeableness_pre",
  "conscientiousness_pre", "emotional_stability_pre", "openness_to_experience_pre"
)

# Assignment probabilities ----
# Independent draws over three arms with equal probabilities in 23 experiments (the realized shares
# are what independent draws give). Panel 5, topic 2 has 908 misinformation, 443 control, and 849
# fact-check respondents, which is far from equal thirds (chi-square p < 1e-30) and fits shares of
# 0.4, 0.2, and 0.4; the deposit does not say why, and it is declared as run.
raw <- read_rds(path.expand(data_path))

dat <-
  raw |>
  mutate(
    experiment = str_c("p", str_extract(panel, "(?<=panel_)\\d"), if_else(str_detect(panel, "lucid"), "L", "M"), "_", fc),
    Z = factor(as.character(treatment), levels = c("control", "misinformation", "factcheck")),
    Zm = relevel(Z, ref = "misinformation"),
    p_control = if_else(experiment == "p5L_2", 0.2, 1 / 3),
    p_misinformation = if_else(experiment == "p5L_2", 0.4, 1 / 3),
    republican_claim = if_else(congeniality == "False claim congenial to Republicans", 1, -1),
    Y = outcome_w1,
    unit = row_number()
  ) |>
  select(unit, respondent = admin_id, experiment, panel = panel_factor, fc, topic = topic_short_2, republican_claim,
    p_control, p_misinformation, Z, Zm, Y, all_of(covariates_published))
