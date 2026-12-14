# Offer-Westort, Coppock, and Green (2021), Study 2: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante effects of 0.05 and 0.1 for the
# lottery over the other encouragements and the control (the models that trace out what a control-augmented
# bandit and its static counterpart detect when one encouragement clearly leads), the constant model
# at the observed weighted differences (the paper's own effects), and the copula OLS model at rho = 0
# (an ex post model whose effects vary across respondents). Varies two things: the sample size, and
# the allocation rule (the as-run control-augmented Thompson sampler, or a static design that
# assigns every batch uniformly to all six arms, the same N and batches). The estimator is the
# published one without covariates (IPW) and, to show what ignoring the probabilities costs, the plain
# unweighted regression. The realized respondents are a finite population, so every variation
# (N = 2,657 included) resamples respondents from the completed schedule with replacement, within
# party, and splits each party's respondents into 10 batches of equal size. The as-run batches
# are 108 to 187 respondents per party; the baseline here is exactly equal. Writes output/variations.csv, one
# cell at a time to output/variation_cells/, so a killed run keeps what finished.
# OWG2_SIMS sets the number of simulations; OWG2_SMOKE=1 runs two cells of 4 simulations and writes
# nothing to output/.

source("studies/offer-westort_coppock_green_2021_study_2/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/offer-westort_coppock_green_2021_study_2/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_(deficit|unemp|nfi)_Z_"))
checked <- check_schedules(schedules, output_dir, "^Y_(deficit|unemp|nfi)_Z_")
stopifnot(checked$max_difference == 0, checked$na_mismatch == 0)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, lottery arm, effect = 0.05, slope = 0", "Ex ante, lottery arm, effect = 0.1, slope = 0", "Constant, observed DIM", "Copula OLS, rho = 0")
stopifnot(all(variation_models %in% models$design))
schedules <- map(schedules[variation_models], \(s) select(s, pid, weights, matches("^Y_(deficit|unemp|nfi|bar)_Z_")))
rm(party_sets, dat, all_respondents, implied_batch)

# The design, with the sample size, the batches, and the allocation rule as parameters ----
# control_augmented_ra() is design.R's handler with two changes. The batch size the control top-up
# reads is 3 trials per respondent times the party's average batch (the as-run values are within 3
# percent of that), and `adaptive = FALSE` draws every batch with equal probabilities (read from the
# `adaptive` column that the measurement step before the assignment sets from the design's parameter).
model <- variation_models[1]
n <- 2657
batches <- 10
adaptive <- TRUE

resample_by_party <- function(data, N) {
  n_democrat <- round(N * mean(data$pid == "democrat"))
  rows <- c(
    sample(which(data$pid == "democrat"), n_democrat, replace = TRUE),
    sample(which(data$pid == "republican"), N - n_democrat, replace = TRUE)
  )
  data[rows, ]
}

control_augmented_ra <- function(data, assignment, outcomes, arms, control, prob) {
  k <- length(arms)
  cn <- match(control, arms)
  reward <- Reduce(`+`, lapply(outcomes, \(y) as.matrix(data[stringr::str_c(y, "_", assignment, "_", arms)])))
  z <- integer(nrow(data))
  p_assigned <- numeric(nrow(data))
  for (party in unique(data$pid)) {
    successes <- trials <- numeric(k)
    batch_trials <- 3 * sum(data$pid == party) / length(unique(data$batch[data$pid == party]))
    for (b in sort(unique(data$batch[data$pid == party]))) {
      rows <- which(data$pid == party & data$batch == b)
      if (b == min(data$batch[data$pid == party]) || !data$adaptive[1]) {
        p <- rep(1 / k, k)
      } else {
        pn <- bandit::best_binomial_bandit(successes, trials)
        top_up <- min(max((trials[which.max(pn)] - trials[cn]) / batch_trials, 0), 0.9)
        p <- numeric(k)
        p[cn] <- (1 - top_up) / k + top_up
        p[-cn] <- pn[-cn] / sum(pn[-cn]) * ((k - 1) / k) * (1 - top_up)
      }
      z_batch <- match(randomizr::simple_ra(length(rows), prob_each = p, conditions = arms), arms)
      y_batch <- reward[cbind(rows, z_batch)]
      successes <- successes + vapply(seq_len(k), \(j) sum(y_batch[z_batch == j]), numeric(1))
      trials <- trials + 3 * tabulate(z_batch, nbins = k)
      z[rows] <- z_batch
      p_assigned[rows] <- p[z_batch]
    }
  }
  data[[assignment]] <- factor(arms[z], levels = arms)
  data[[prob]] <- p_assigned
  data
}

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_by_party) +
  declare_inquiry(
    ate_democrat_lottery = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_accuracy = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_google = mean((Y_bar_Z_google - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_direction = mean((Y_bar_Z_direction - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_extratime = mean((Y_bar_Z_extratime - Y_bar_Z_control)[pid == "democrat"]),
    ate_republican_lottery = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_accuracy = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_google = mean((Y_bar_Z_google - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_direction = mean((Y_bar_Z_direction - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_extratime = mean((Y_bar_Z_extratime - Y_bar_Z_control)[pid == "republican"])
  ) +
  declare_measurement(
    id = seq_len(N),
    batch = ave(seq_len(N), pid, FUN = \(i) ceiling(batches * seq_along(i) / length(i))),
    adaptive = adaptive
  ) +
  declare_assignment(handler = control_augmented_ra, assignment = "Z", outcomes = !!outcomes, arms = !!arms, control = "control",
    prob = "prob", label = "Control-augmented Thompson") +
  declare_measurement(
    Y_deficit = reveal_outcomes(Y_deficit ~ Z),
    Y_unemp = reveal_outcomes(Y_unemp ~ Z),
    Y_nfi = reveal_outcomes(Y_nfi ~ Z)
  ) +
  declare_measurement(w = 1 / prob) +
  declare_measurement(handler = \(data) tidyr::pivot_longer(data, c(Y_deficit, Y_unemp, Y_nfi), names_to = "out", values_to = "Y")) +
  declare_estimator(Y ~ Z, .method = lm_robust, clusters = id, weights = w, se_type = "CR2", subset = pid == "democrat",
    label = "Democrats IPW", term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_democrat_lottery", "ate_democrat_accuracy", "ate_democrat_google", "ate_democrat_direction", "ate_democrat_extratime")) +
  declare_estimator(Y ~ Z, .method = lm_robust, clusters = id, weights = w, se_type = "CR2", subset = pid == "republican",
    label = "Republicans IPW", term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_republican_lottery", "ate_republican_accuracy", "ate_republican_google", "ate_republican_direction", "ate_republican_extratime")) +
  declare_estimator(Y ~ Z, .method = lm_robust, clusters = id, se_type = "CR2", subset = pid == "democrat",
    label = "Democrats Plain", term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_democrat_lottery", "ate_democrat_accuracy", "ate_democrat_google", "ate_democrat_direction", "ate_democrat_extratime")) +
  declare_estimator(Y ~ Z, .method = lm_robust, clusters = id, se_type = "CR2", subset = pid == "republican",
    label = "Republicans Plain", term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_republican_lottery", "ate_republican_accuracy", "ate_republican_google", "ate_republican_direction", "ate_republican_extratime"))

# Diagnosis, one cell at a time ----
sims <- as.numeric(Sys.getenv("OWG2_SIMS", "500"))
smoke <- Sys.getenv("OWG2_SMOKE", "") != ""
sizes <- c(1328, 2657, 5314, 10628)
grid <- expand_grid(model = variation_models, n = sizes, adaptive = c(TRUE, FALSE))
if (smoke) grid <- grid[c(1, 2), ]
cell_dir <- file.path(output_dir, "variation_cells")
if (!smoke) dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
models_table <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)

cells <- pmap(grid, \(model, n, adaptive) {
  path <- file.path(cell_dir, str_c(sims, "_", make.names(model), "_", n, "_", adaptive, ".rds"))
  if (!smoke && file.exists(path)) return(read_rds(path))
  message(Sys.time(), " ", model, ", n = ", n, ", adaptive = ", adaptive)
  designs <- redesign(variation, model = model, n = n, adaptive = adaptive)
  diagnosis <- diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)
  cell <-
    as_tibble(diagnosis$diagnosands_df) |>
    mutate(model = model, n = n, adaptive = adaptive, sims = sims)
  rows <-
    as_tibble(diagnosis$simulations_df) |>
    summarize(share_missing = 1 - n() / sims, .by = c(inquiry, estimator)) |>
    mutate(model = model, n = n, adaptive = adaptive)
  cell <- left_join(cell, rows, by = c("model", "n", "adaptive", "inquiry", "estimator"))
  if (!smoke) write_rds(cell, path)
  cell
})
variations <-
  list_rbind(cells) |>
  mutate(
    party = if_else(str_detect(inquiry, "democrat"), "Democrats", "Republicans"),
    method = str_extract(estimator, "[A-Za-z]+$"),
    batches = 10
  ) |>
  left_join(select(models_table, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, batches, adaptive, party, inquiry, method, sims, mean_estimand, bias, sd_estimate, rmse, power, coverage, share_missing)
if (!smoke) write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
