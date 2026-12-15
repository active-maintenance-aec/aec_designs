# Graham and Coppock (2021), Study 1: the realized sample ----
# A survey of 417 respondents (the paper's N) who each answered about the same eight topics: whether a
# piece of information (a blocked whistleblower, the death penalty, a disputed accusation, a Trump
# endorsement, immigration, charter schools, tax cuts, an undisputed accusation) changed their view.
# Each respondent was assigned to one of four question formats, the same for all eight topics:
#   change          one question: did the information make you more, less, or equally supportive?
#   change_level    the level question first, then the change question
#   cf_treatment    counterfactual format, shown the information: report the level, then guess the
#                   level had you not seen it
#   cf_control      counterfactual format, not shown the information: report the level, then guess
#                   the level had you seen it
# The arm is not a Z column in every row: `Z_label` is NA for respondents with a missing outcome, so
# the arm is read from `format_whichFirst`, which records the assigned format for every respondent
# (counterfactual respondents shown the information first are "Counterfactual", those asked the
# no-information level first are "Counterfactual (Y0 first)"). The unit is the respondent: the
# deposit is one row per respondent and topic, and the declaration reshapes it to one row per
# respondent with a column per topic and outcome (`Y_<topic>` the level on a 1 to 7 scale,
# `tau_<topic>` the counterfactual-format estimate of the individual effect, `YC_<topic>` the change
# answer, -1, 0, or 1). `YC` is the change question's answer in the change formats and the sign of
# `tau` in the counterfactual format (the deposit's inferred change). The level `Y` is asked in the
# counterfactual formats and after the change question in change_level; the published estimates use
# it only in the counterfactual formats, so it is declared there. Party (`pid_3`, leaners coded as
# partisans) and the other pre-treatment covariates are the deposit's.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/graham_coppock_2021/maintained/output/data_study1-3_clean.rds"
output_dir <- "studies/graham_coppock_2021_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

topics <- tribble(
  ~topic, ~key,
  "Blocked whistleblower", "blocked",
  "Death penalty", "death",
  "Disputed accusation", "disputed",
  "Endorsed Trump", "trump",
  "Immigration", "immigration",
  "Supports charters", "charters",
  "Tax cuts", "tax",
  "Undisputed accusation", "undisputed"
)
parties <- c("Democrat", "Republican")
arms <- c("change", "change_level", "cf_treatment", "cf_control")
covariates <- c("republican", "democrat", "ideo_7n", "age", "female", "educ_5", "white")

long <-
  read_rds(data_path)$all |>
  filter(study == "1") |>
  left_join(topics, by = "topic")

people <-
  long |>
  summarize(
    pid_3 = first(pid_3), ideo_7n = first(ideo_7n), age = first(age), female = first(female), educ_5 = first(educ_5),
    white = first(white), format_whichFirst = first(format_whichFirst), .by = id
  ) |>
  mutate(
    arm = factor(recode_values(format_whichFirst,
      "Change" ~ "change", "Change + level" ~ "change_level", "Counterfactual" ~ "cf_treatment", "Counterfactual (Y0 first)" ~ "cf_control"), levels = arms),
    pid_3 = factor(pid_3, levels = c("Democrat", "Independent", "Republican")),
    republican = as.numeric(pid_3 == "Republican"),
    democrat = as.numeric(pid_3 == "Democrat"),
    cf_info = factor(case_when(arm == "cf_treatment" ~ "treatment", arm == "cf_control" ~ "control"), levels = c("control", "treatment"))
  ) |>
  select(id, arm, cf_info, pid_3, all_of(covariates))

# One column per topic and outcome. Y and tau are observed only in the counterfactual formats.
outcomes_wide <-
  long |>
  mutate(
    is_cf = format == "Counterfactual",
    Y = if_else(is_cf, Y, NA_real_),
    tau = if_else(is_cf, tau_i_tilde, NA_real_)
  ) |>
  select(id, key, Y, tau, YC) |>
  pivot_wider(names_from = key, values_from = c(Y, tau, YC), names_glue = "{.value}_{key}")

# The change formats compare the arms on the share reporting any change (`any_<topic>`), and `fmt`
# names the two formats of that comparison.
dat <-
  left_join(people, outcomes_wide, by = "id") |>
  mutate(fmt = case_when(arm == "change" ~ "change", arm == "change_level" ~ "change_level")) |>
  mutate(across(starts_with("YC_"), \(x) as.numeric(x != 0), .names = "any_{str_remove(.col, 'YC_')}"))
