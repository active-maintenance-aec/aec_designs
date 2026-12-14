# Coppock, Hill, and Vavreck (2020), Study 1: diagnosis of the meta-analysis design, vote-choice cell ----
# Run from the repository root after vote_choice_check.R. The 34 vote-choice experiments are the meta design's second
# cell (meta_design.R, outcome = "vote_choice"); favorability's diagnosis is meta_diagnose.R, left as one call so its
# random draws stand. The models cross mu (0, the published 0.0072, and 0.02, a two-point effect on the probability of
# voting for the target candidate, named in advance as meaningful) with tau (0, the published 0.022, and twice it), at
# 2,000 simulations. The variations hold tau at 0 and 0.022 and mu at 0.0072 and 0.02, and vary the number of
# experiments K (half to eight times 34) and the respondents per experiment (half to four times the weekly samples,
# through the SEs), at 1,000 simulations. Each (mu, tau) block of variations is written to output/cells/vote_choice/
# as it finishes, with a timestamped line. VOTE_CHOICE_SMOKE=1 runs 20 simulations and writes nothing. Writes
# output/meta_vote_choice_diagnosands.csv and output/meta_vote_choice_variations.csv.

smoke <- identical(Sys.getenv("VOTE_CHOICE_SMOKE"), "1")
source("studies/coppock_hill_vavreck_2020_study_1/meta_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)
output_dir <- "studies/coppock_hill_vavreck_2020_study_1/output"
sims_models <- if (smoke) 20 else 2000
sims_variations <- if (smoke) 20 else 1000

# Models ----
vote_choice_models <- redesign(meta_design, outcome = "vote_choice", k_experiments = 34, mu = c(0, 0.0072, 0.02), tau = c(0, 0.0222, 0.0444))
vote_choice_diagnosands <-
  diagnose_design(vote_choice_models, sims = sims_models)$diagnosands_df |>
  mutate(outcome = "vote_choice", sims = sims_models) |>
  select(outcome, mu, tau, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
print(vote_choice_diagnosands, n = Inf)
print(count(vote_choice_diagnosands, estimator, inquiry))
if (!smoke) write_csv(vote_choice_diagnosands, file.path(output_dir, "meta_vote_choice_diagnosands.csv"))

# Variations: K and respondents per experiment, one (mu, tau) block at a time ----
n_multipliers <- c(0.5, 1, 2, 4)
blocks <- expand_grid(mu = c(0.0072, 0.02), tau = c(0, 0.0222))
vote_choice_variations <-
  pmap(blocks, \(mu, tau) {
    block <-
      redesign(meta_design, outcome = "vote_choice", mu = mu, tau = tau, k_experiments = c(17, 34, 68, 136, 272), se_scale = 1 / sqrt(n_multipliers)) |>
      diagnose_design(sims = sims_variations)
    block_df <-
      block$diagnosands_df |>
      mutate(outcome = "vote_choice", n_multiplier = round(1 / se_scale^2, 2), sims = sims_variations) |>
      select(outcome, mu, tau, k_experiments, n_multiplier, estimator, inquiry, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
    if (!smoke) {
      dir.create(file.path(output_dir, "cells", "vote_choice"), recursive = TRUE, showWarnings = FALSE)
      write_csv(block_df, file.path(output_dir, "cells", "vote_choice", str_c("mu_", mu, "_tau_", tau, ".csv")))
    }
    print(str_glue("{format(Sys.time(), '%H:%M:%S')} variations: mu = {mu}, tau = {tau} done"))
    block_df
  }) |>
  list_rbind()
if (!smoke) write_csv(vote_choice_variations, file.path(output_dir, "meta_vote_choice_variations.csv"))
