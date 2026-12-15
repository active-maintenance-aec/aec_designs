# Graham and Coppock (2021), Study 2a: the realized sample ----
# A survey of 2,475 respondents (the paper's N) who each answered about the same five topics (the
# Biden and Hill accusation, the DREAM Act, Obama's torture executive order, Trump's coal policy,
# and Brett Kavanaugh's confirmation) whether a piece of information changed their view. The
# Kavanaugh vignette depends on the respondent's own senator's vote, a pre-treatment attribute:
# 1,661 respondents saw the version in which the senator voted against and 814 the version in
# which the senator voted for, so the topic is two columns, each NA for the respondents who saw the
# other. Each respondent was assigned one of three question formats, the same for all topics:
#   change          one question: did the information make you more, less, or equally supportive?
#   cf_treatment    counterfactual format, shown the information: report the level, then guess the
#                   level had you not seen it
#   cf_control      counterfactual format, not shown the information: report the level, then guess
#                   the level had you seen it
# The arm is read from `format_whichFirst`, which records the assigned format for every respondent
# (`Z_label` is NA for respondents with a missing outcome). The unit is the respondent: the deposit
# is one row per respondent and topic, and the declaration reshapes it to one row per respondent
# with a column per topic and outcome (`Y_<topic>` the level on a 1 to 6 scale, `tau_<topic>` the
# counterfactual-format estimate of the individual effect, `YC_<topic>` the change answer, -1, 0, or
# 1; in the counterfactual formats `YC` is the sign of `tau`). Party (`pid_3`, leaners coded as
# partisans) and the other pre-treatment covariates are the deposit's.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/graham_coppock_2021/maintained/output/data_study1-3_clean.rds"
output_dir <- "studies/graham_coppock_2021_study_2a/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

topics <- tribble(
  ~topic, ~key,
  "Biden / Hill", "biden_hill",
  "DREAM Act", "dream",
  "Obama Torture", "torture",
  "Trump Coal", "coal",
  "Opposed Kav", "kav_against",
  "Supported Kav", "kav_for"
)
parties <- c("Democrat", "Republican")
arms <- c("change", "cf_treatment", "cf_control")
covariates <- c("republican", "democrat", "ideo_7n", "age", "female", "educ_5", "white", "kav_for")

long <-
  read_rds(data_path)$all |>
  filter(study == "2a") |>
  left_join(topics, by = "topic")

people <-
  long |>
  summarize(
    pid_3 = first(pid_3), ideo_7n = first(ideo_7n), age = first(age), female = first(female), educ_5 = first(educ_5),
    white = first(white), format_whichFirst = first(format_whichFirst), kav_for = as.numeric(any(topic == "Supported Kav")), .by = id
  ) |>
  mutate(
    arm = factor(recode_values(format_whichFirst,
      "Change" ~ "change", "Counterfactual" ~ "cf_treatment", "Counterfactual (Y0 first)" ~ "cf_control"), levels = arms),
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

dat <- left_join(people, outcomes_wide, by = "id")
