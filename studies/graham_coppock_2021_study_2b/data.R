# Graham and Coppock (2021), Study 2b: the realized sample ----
# A survey of 1,114 respondents (1,110 with an assigned format, the paper's N) who each answered about
# the same four topics (the Biden and Hill accusation, the DREAM Act, Obama's torture executive
# order, and Trump's coal policy) whether a piece of information changed their view. Each
# respondent was assigned one of four question formats, the same for all topics:
#   change          one question: did the information make you more, less, or equally supportive?
#   cf_treatment    counterfactual format, shown the information: report the level, then guess the
#                   level had you not seen it
#   cf_control      counterfactual format, not shown the information: report the level, then guess
#                   the level had you seen it
#   simultaneous    shown the information and asked both levels at once: the level now and the level
#                   had you not seen it (the paper's appendix E)
# The arm is read from `format_whichFirst`, which records the assigned format for every respondent
# (`Z_label` is NA for respondents with a missing outcome); four respondents have no format and are
# outside the declared sample. The unit is the respondent: the deposit is one row per respondent
# and topic, and the declaration reshapes it to one row per respondent with a column per topic and
# outcome (`Y_<topic>` the level, 0 or 1, `tau_<topic>` the counterfactual-format estimate of the
# individual effect, -1, 0, or 1, `tau_sim_<topic>` the same estimate from the simultaneous format,
# `YC_<topic>` the change answer, -1, 0, or 1; in the counterfactual and simultaneous formats `YC`
# is the sign of `tau`). Party (`pid_3`, leaners coded as partisans) and the other pre-treatment
# covariates are the deposit's.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/graham_coppock_2021/maintained/output/data_study1-3_clean.rds"
output_dir <- "studies/graham_coppock_2021_study_2b/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

topics <- tribble(
  ~topic, ~key,
  "Biden / Hill", "biden_hill",
  "DREAM Act", "dream",
  "Obama Torture", "torture",
  "Trump Coal", "coal"
)
parties <- c("Democrat", "Republican")
arms <- c("change", "cf_treatment", "cf_control", "simultaneous")
covariates <- c("republican", "democrat", "ideo_7n", "age", "female", "educ_5", "white")

long <-
  read_rds(data_path)$all |>
  filter(study == "2b") |>
  left_join(topics, by = "topic")

people <-
  long |>
  summarize(
    pid_3 = first(pid_3), ideo_7n = first(ideo_7n), age = first(age), female = first(female), educ_5 = first(educ_5),
    white = first(white), format_whichFirst = first(format_whichFirst), .by = id
  ) |>
  mutate(
    arm = factor(recode_values(format_whichFirst,
      "Change" ~ "change", "Counterfactual" ~ "cf_treatment", "Counterfactual (Y0 first)" ~ "cf_control", "Simultaneous" ~ "simultaneous"), levels = arms),
    pid_3 = factor(pid_3, levels = c("Democrat", "Independent", "Republican")),
    republican = as.numeric(pid_3 == "Republican"),
    democrat = as.numeric(pid_3 == "Democrat"),
    cf_info = factor(case_when(arm == "cf_treatment" ~ "treatment", arm == "cf_control" ~ "control"), levels = c("control", "treatment"))
  ) |>
  filter(!is.na(arm)) |>
  select(id, arm, cf_info, pid_3, all_of(covariates))

# One column per topic and outcome. Y and tau are observed only in the counterfactual formats, and
# tau_sim only in the simultaneous format.
outcomes_wide <-
  long |>
  mutate(
    is_cf = format == "Counterfactual",
    Y = if_else(is_cf, Y, NA_real_),
    tau = if_else(is_cf, tau_i_tilde, NA_real_),
    tau_sim = if_else(format == "Simultaneous", tau_i_tilde, NA_real_)
  ) |>
  select(id, key, Y, tau, tau_sim, YC) |>
  pivot_wider(names_from = key, values_from = c(Y, tau, tau_sim, YC), names_glue = "{.value}_{key}")

dat <- left_join(people, outcomes_wide, by = "id")
