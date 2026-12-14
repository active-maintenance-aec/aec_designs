# Offer-Westort, Coppock, and Green (2021), Study 2: the realized sample ----
# An MTurk survey of 3,225 respondents in 10 batches (the deposit's `batch`) tested five
# encouragements to answer three economic questions accurately (lottery, accuracy, google, direction,
# extra time) against a control. The outcomes are agreement with three accurate statements about the
# economy (Y_deficit, Y_unemp, Y_nfi, each 0 or 1) and their sum Y_sum, which the bandit used as
# its reward (successes Y_sum out of 3 trials per respondent). An item left unanswered is coded 0
# in the deposit and in every published estimate (the `_no_response` columns flag them: 3.5, 4.8,
# and 5.6 percent of the three items), so the declaration keeps the outcome as coded. Respondents
# were assigned by a control-augmented Thompson sampler run separately within party (Democrats,
# Independents, Republicans, from the pre-treatment seven-point party identification); the
# deposit carries each respondent's inverse assignment probability as `weights`. The paper's
# estimates (Figure 6) cover Democrats and Republicans; the 568 Independents are assigned by their
# own bandit and analysed only in the appendix, so they are outside the declared sample.
# The covariates are the seven pre-treatment measures of the published adjusted estimator.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/offer-westort_coppock_green_2021/original/study_2_clean.rds"
output_dir <- "studies/offer-westort_coppock_green_2021_study_2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

all_respondents <- read_rds(data_path)
stopifnot(identical(levels(all_respondents$Z)[1], "control"))

dat <-
  all_respondents |>
  filter(pid %in% c("democrat", "republican")) |>
  mutate(
    unit = row_number(),
    Y_bar = Y_sum / 3,
    across(c(follow_pol_pre, race_pre, educ_5_pre), as.factor)
  ) |>
  select(unit, id, pid, batch, Z, Y_deficit, Y_unemp, Y_nfi, Y_sum, Y_bar, weights, follow_pol_pre, race_pre,
    educ_5_pre, female_pre, age_pre, pid_7_pre, ideo_7_pre)

arms <- levels(dat$Z)
treated_arms <- setdiff(arms, "control")
outcomes <- c("Y_deficit", "Y_unemp", "Y_nfi")
covariates <- c("follow_pol_pre", "race_pre", "educ_5_pre", "female_pre", "age_pre", "pid_7_pre", "ideo_7_pre")

# The batch sizes the bandit's control top-up reads ----
# The deposit's sampler tops the control arm up toward the best arm's cumulative trials, by at
# most the share of the next batch it expects to assign (control_augmented() in design.R, and
# ca_sampling_probs() in the deposit's utils.R). The batch size it used is not in the deposit.
# Each recorded control probability above the uniform 1/6 fixes it: a top-up share
# pp = (p_control - 1/6) / (5/6) equals (best arm's trials - control's trials) / batch size, with
# trials 3 per respondent. The median over a party's batches is the batch size (in trials)
# the declared design uses.
implied_batch <-
  all_respondents |>
  summarize(w = first(weights), .by = c(pid, batch, Z)) |>
  mutate(p = 1 / w) |>
  filter(Z == "control", batch > 1) |>
  select(pid, batch, p_control = p) |>
  left_join(
    all_respondents |>
      summarize(successes = sum(Y_sum), trials = 3 * n(), .by = c(pid, batch, Z)) |>
      complete(pid, batch, Z, fill = list(successes = 0, trials = 0)) |>
      arrange(pid, batch, Z) |>
      mutate(successes = cumsum(successes), trials = cumsum(trials), .by = c(pid, Z)) |>
      summarize(
        gap = trials[which.max(bandit::best_binomial_bandit(successes, trials))] - trials[Z == "control"],
        .by = c(pid, batch)
      ) |>
      mutate(batch = batch + 1),
    by = c("pid", "batch")
  ) |>
  mutate(top_up = (p_control - 1 / 6) / (5 / 6), batch_trials = gap / top_up) |>
  filter(top_up > 0.01)
batch_trials <- implied_batch |> summarize(batch_trials = median(batch_trials), n_batches = n(), .by = pid)
