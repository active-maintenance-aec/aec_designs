# Offer-Westort, Coppock, and Green (2021), Study 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/probability_check.csv, output/arm_check.csv,
# output/support_check.csv, output/fidelity_check.csv, output/sum_check.csv, and
# output/missing_estimates.csv. Each model's diagnosis is saved to output/cells/ as it finishes, and a
# rerun reads the cells it finds there (see diagnose_each()). OWG2_SMOKE=<dir> runs three models into
# <dir> and stops after them; OWG2_SIMS sets the number of simulations.

source("studies/offer-westort_coppock_green_2021_study_2/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/offer-westort_coppock_green_2021_study_2/schedules.R")
source("studies/offer-westort_coppock_green_2021_study_2/design.R")
sims <- as.numeric(Sys.getenv("OWG2_SIMS", "500"))
smoke <- Sys.getenv("OWG2_SMOKE", "")
if (smoke != "") output_dir <- smoke

# Real data: the declared estimators on the observed outcomes ----
# Figure 6 (the maintained figure_6_study2_ate_estimates.csv): each encouragement's inverse-probability-weighted
# effect on the stacked outcomes, with CR2 standard errors clustered on the respondent, with and
# without the seven covariates, by party. The real data already carry the realized assignment and
# outcomes, so the chain keeps the weights step, the stacking step, and the four estimators. The deposit
# records the weight (1 / probability), so the probability is its inverse.
published <-
  read_csv("~/git_projects/active_maintenance/offer-westort_coppock_green_2021/maintained/output/figure_6_study2_ate_estimates.csv", show_col_types = FALSE) |>
  mutate(
    party = str_to_lower(str_remove(type, "s$")),
    estimator = str_c(type, " ", if_else(Estimates == "IPW", "IPW", "IPW adjusted")),
    arm = str_remove_all(str_to_lower(term), " "),
    term = str_c("Z", arm),
    inquiry = str_c("ate_", party, "_", arm)
  ) |>
  select(estimator, term, inquiry, published_estimate = estimate, published_se = std.error)

real_steps <- unclass(design)[c("weights", "stacked", names(design)[map_chr(unclass(design), \(s) attr(s, "step_type")) == "estimator"])]
real <- reduce(real_steps, `+`, .init = declare_model(data = mutate(dat, prob = 1 / weights)))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  select(estimator, term, inquiry, declared_estimate = estimate, declared_se = std.error, declared_df = df) |>
  left_join(published, by = c("estimator", "term", "inquiry")) |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8) |>
  select(estimator, inquiry, published_estimate, declared_estimate, published_se, declared_se, declared_df, reproduces)
stopifnot(nrow(real_data_check) == 20, !anyNA(real_data_check$published_estimate))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Probabilities: the sampler's recomputed probabilities against the deposit's recorded ones ----
# Replay the sampler on the observed outcomes, batch by batch within party, with the batch sizes
# batch_trials implies, and compare each realized arm's recomputed probability with the deposit's
# (the inverse of `weights`). Batch 1 is uniform by construction.
recompute <- function(party) {
  d <- filter(all_respondents, pid == party)
  successes <- trials <- numeric(length(arms))
  map(sort(unique(d$batch)), \(b) {
    p <- rep(1 / length(arms), length(arms))
    if (b > 1) {
      pn <- bandit::best_binomial_bandit(successes, trials)
      top_up <- min(max((trials[which.max(pn)] - trials[1]) / batch_trials$batch_trials[batch_trials$pid == party], 0), 0.9)
      p <- c((1 - top_up) / 6 + top_up, pn[-1] / sum(pn[-1]) * (5 / 6) * (1 - top_up))
    }
    db <- filter(d, batch == b)
    for (j in seq_along(arms)) {
      successes[j] <<- successes[j] + sum(db$Y_sum[db$Z == arms[j]])
      trials[j] <<- trials[j] + 3 * sum(db$Z == arms[j])
    }
    tibble(pid = party, batch = b, arm = arms, recomputed = p)
  }) |>
    list_rbind()
}
probability_check <-
  map(c("democrat", "republican"), recompute) |>
  list_rbind() |>
  inner_join(all_respondents |> rename(arm = Z) |> summarize(recorded = 1 / first(weights), n = n(), .by = c(pid, batch, arm)), by = c("pid", "batch", "arm")) |>
  mutate(difference = recomputed - recorded)
write_csv(probability_check, file.path(output_dir, "probability_check.csv"))
print(probability_check |> summarize(max_abs_difference = max(abs(difference)), mean_abs_difference = mean(abs(difference)), .by = pid))
write_csv(batch_trials, file.path(output_dir, "batch_trials.csv"))

# Arms: the declared sample against the deposit's counts, by party and batch ----
arm_check <- dat |> summarize(n = n(), .by = c(pid, batch, Z)) |> rename(arm = Z) |> arrange(pid, batch, arm)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))

# Support: potential outcomes that are not 0 or 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes, by party ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support, strata = "pid")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))

# The sum the bandit rewards: the models impute each outcome separately, so the imputed sum can be
# less spread than the observed one ----
sum_check <-
  expand_grid(model = c("Copula OLS, rho = 0", "Forest, rho = 0", "Constant, observed DIM"), arm = arms, party = c("democrat", "republican")) |>
  pmap(\(model, arm, party) {
    s <- schedules[[model]]
    column <- \(y) s[[str_c(y, "_Z_", arm)]]
    imputed_sum <- column("Y_deficit") + column("Y_unemp") + column("Y_nfi")
    in_arm <- as.character(dat$Z) == arm & dat$pid == party
    out_arm <- as.character(dat$Z) != arm & dat$pid == party
    tibble(model, arm, party, n_observed = sum(in_arm), observed_sd = sd(dat$Y_sum[in_arm]), imputed_sd = sd(imputed_sum[out_arm]),
      observed_mean = mean(dat$Y_sum[in_arm]), imputed_mean = mean(imputed_sum[out_arm]))
  }) |>
  list_rbind() |>
  mutate(sd_ratio = imputed_sd / observed_sd)
write_csv(sum_check, file.path(output_dir, "sum_check.csv"))
print(sum_check, n = Inf)

# Diagnosis ----
run_schedules <- if (smoke != "") schedules[c("Sharp null", "Constant, observed DIM", "Ex ante, lottery arm, effect = 0.1, slope = 0")] else schedules
diagnosands <- diagnose_model_set(NULL, run_schedules, models, output_dir, sims = sims, po_pattern = "^Y_(deficit|unemp|nfi)_Z_",
  design_file = "studies/offer-westort_coppock_green_2021_study_2/design.R")
print(diagnosands, n = Inf, width = Inf)
print(count(diagnosands, design, estimator))

# Draws in which an encouragement's arm is empty, so the coefficient is absent ----
# A bandit can stop sending anyone to an encouragement, and the regression then returns no
# row for it (DeclareDesign's diagnosands average over the draws that have one).
simulations <- as_tibble(read_rds(file.path(output_dir, "diagnosis.rds"))$simulations_df)
missing_estimates <-
  simulations |>
  summarize(rows = n(), .by = c(model, inquiry, estimator)) |>
  mutate(share_missing = 1 - rows / sims) |>
  rename(design = model) |>
  select(-rows)
write_csv(missing_estimates, file.path(output_dir, "missing_estimates.csv"))
