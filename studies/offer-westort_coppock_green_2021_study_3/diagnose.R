# Offer-Westort, Coppock, and Green (2021), Study 3: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/probability_check.csv, output/arm_check.csv,
# output/support_check.csv, output/fidelity_check.csv, and output/missing_estimates.csv. Each model's
# diagnosis is saved to output/cells/ as it finishes, and a rerun reads the cells it finds there (see
# diagnose_each()). OWG3_SMOKE=<dir> runs three models into <dir> and stops after them; OWG3_SIMS sets
# the number of simulations; OWG3_REAL=0 skips the real-data block.

source("studies/offer-westort_coppock_green_2021_study_3/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/offer-westort_coppock_green_2021_study_3/schedules.R")
source("studies/offer-westort_coppock_green_2021_study_3/design.R")
sims <- as.numeric(Sys.getenv("OWG3_SIMS", "500"))
smoke <- Sys.getenv("OWG3_SMOKE", "")
if (smoke != "") output_dir <- smoke
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Real data: the declared estimator on the observed outcomes ----
# The only published quantity for Study 3 is the posterior probability that each profile is best (the
# maintained study_3_probabilities.csv, Figures G9 and G10), from the additive probit refitted to
# batches 1 through b of each arm with 1e5 MCMC draws. Refit all 20 (arm, batch) posteriors with the
# deposit's formula, the profile index translated through csv_to_profile, and compare. The MCMC
# error is about 1e-4 on a probability at 1e5 draws, so the tolerance is 0.005 (a defect that
# misplaces profiles is orders of magnitude larger: see the seeded defect below).
published <-
  read_csv("~/git_projects/active_maintenance/offer-westort_coppock_green_2021/maintained/output/study_3_probabilities.csv", show_col_types = FALSE) |>
  filter(batch >= 1) |>
  mutate(arm = str_to_lower(design)) |>
  inner_join(csv_to_profile, by = c(profile = "csv_profile"), suffix = c("_csv", "")) |>
  select(arm, batch, profile, published = posterior_prob)

posteriors_after <- function(arm_name, b, n_draws) {
  d <- filter(dat, arm == arm_name, batch <= b)
  fit <- MCMCpack::MCMCprobit(Y ~ factor(Z_1, level_sets$Z_1) + factor(Z_2, level_sets$Z_2) + factor(Z_3, level_sets$Z_3) + factor(Z_4, level_sets$Z_4),
    mcmc = n_draws, data = d, verbose = 0)
  tibble(arm = arm_name, batch = b, profile = 1:192, declared = as.numeric(bandit::prob_winner(fit %*% t(profile_matrix))))
}
real_run <- Sys.getenv("OWG3_REAL", "1") == "1"
if (real_run) {
  set.seed(95126)
  real_data_check <-
    expand_grid(arm = c("adaptive", "static"), b = 1:10) |>
    pmap(\(arm, b) posteriors_after(arm, b, 1e5)) |>
    list_rbind() |>
    inner_join(published, by = c("arm", "batch", "profile")) |>
    summarize(
      profiles = n(), max_abs_difference = max(abs(declared - published)),
      top_published = profile[which.max(published)], top_declared = profile[which.max(declared)],
      top_prob_published = max(published), top_prob_declared = max(declared),
      .by = c(arm, batch)
    ) |>
    mutate(reproduces = max_abs_difference < 0.005 & top_published == top_declared)
  stopifnot(nrow(real_data_check) == 20, all(real_data_check$profiles == 192), all(real_data_check$reproduces))
  write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
  print(as.data.frame(real_data_check))

  # The declared estimator itself, on the observed data, against the published batch-10 posterior ----
  declared_estimator <-
    map(c("adaptive", "static"), \(a) probit_estimator(dat, a, 1e5) |> mutate(arm = a, .before = 1)) |>
    list_rbind() |>
    filter(term == "posterior mean") |>
    left_join(filter(real_data_check, batch == 10) |> select(arm, top_published, top_prob_published), by = "arm") |>
    mutate(chosen_matches = chosen == top_published, prob_matches = abs(prob_best - top_prob_published) < 0.005)
  stopifnot(all(declared_estimator$chosen_matches), all(declared_estimator$prob_matches))
  write_csv(declared_estimator, file.path(output_dir, "real_data_estimator.csv"))
  print(as.data.frame(declared_estimator))

  # A seeded defect: the profile index read without the translation must fail the comparison ----
  seeded <-
    map(c("adaptive", "static"), \(a) posteriors_after(a, 10, 1e5)) |>
    list_rbind() |>
    inner_join(published |> filter(batch == 10) |> mutate(profile = csv_to_profile$csv_profile[match(profile, csv_to_profile$profile)]), by = c("arm", "batch", "profile")) |>
    summarize(max_abs_difference = max(abs(declared - published)), .by = arm)
  stopifnot(all(seeded$max_abs_difference > 0.05))
  write_csv(seeded, file.path(output_dir, "seeded_defect_check.csv"))
  print(seeded)
}

# Probabilities: the realized profiles against the assignment rules ----
# Static: every profile has probability 1/192. Adaptive: batch 1 uniform, batch b from the posterior
# after batches 1 to b - 1 (the maintained probabilities). Pearson chi-square of the batch's profile
# counts on those probabilities, pooling profiles whose expected count is under 5.
posterior_for <- function(arm_name, b) {
  if (b == 1 || arm_name == "static") return(rep(1 / 192, 192))
  published |> filter(arm == arm_name, batch == b - 1) |> arrange(profile) |> pull(published)
}
probability_check <-
  expand_grid(arm = c("adaptive", "static"), batch = 1:10) |>
  pmap(\(arm, batch) {
    p <- posterior_for(arm, batch)
    n <- tabulate(dat$profile[dat$arm == arm & dat$batch == batch], 192)
    pooled <- tibble(n = n, e = sum(n) * p) |> mutate(group = if_else(e >= 5, as.character(row_number()), "rest")) |> summarize(n = sum(n), e = sum(e), .by = group)
    tibble(arm = arm, batch = batch, rows = sum(n), cells = nrow(pooled), chi_square = sum((pooled$n - pooled$e)^2 / pooled$e), df = nrow(pooled) - 1,
      distinct_profiles = sum(n > 0), top_realized = which.max(n), top_probability = which.max(p))
  }) |>
  list_rbind() |>
  mutate(upper_tail = if_else(df > 0, pchisq(chi_square, df, lower.tail = FALSE), NA_real_))
write_csv(probability_check, file.path(output_dir, "probability_check.csv"))
print(as.data.frame(probability_check))

# Arms: the declared sample against the deposit's counts, by arm and batch ----
arm_check <- dat |> summarize(rows = n(), respondents = n_distinct(rid), .by = c(arm, batch)) |> arrange(arm, batch)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))

# Support: potential outcomes that are not 0 or 1 ----
support_check <-
  imap(schedules, \(s, m) tibble(design = m, off_support = sum(!(as.matrix(s[outcome_columns]) %in% c(0, 1))))) |>
  list_rbind()
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each model's potential outcome at the realized profile against the observed outcome, by arm ----
# A schedule matches the data's means where it was built to (the sharp null exactly, the additive
# probit approximately); the ex ante models are not built to.
fidelity_check <-
  imap(schedules, \(s, m) {
    at_realized <- as.matrix(s[outcome_columns])[cbind(seq_len(nrow(s)), dat$profile)]
    tibble(design = m, arm = dat$arm, observed = dat$Y, imputed = at_realized) |>
      summarize(observed_mean = mean(observed), imputed_mean = mean(imputed), .by = c(design, arm))
  }) |>
  list_rbind() |>
  mutate(difference = imputed_mean - observed_mean)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf)

# Diagnosis ----
run_schedules <- if (smoke != "") schedules[c("Sharp null", "Additive probit, rho = 1", "Ex ante, one best profile, effect = 0.1")] else schedules
diagnosands <- diagnose_model_set(NULL, run_schedules, models, output_dir, sims = sims, po_pattern = "^Y_profile_",
  design_file = "studies/offer-westort_coppock_green_2021_study_3/design.R")
print(as.data.frame(diagnosands))
print(count(diagnosands, design, estimator))

# Draws in which an estimate is absent ----
simulations <- as_tibble(read_rds(file.path(output_dir, "diagnosis.rds"))$simulations_df)
missing_estimates <-
  simulations |>
  summarize(rows = n(), .by = c(model, inquiry, estimator, term)) |>
  mutate(share_missing = 1 - rows / sims) |>
  rename(design = model) |>
  select(-rows)
write_csv(missing_estimates, file.path(output_dir, "missing_estimates.csv"))
