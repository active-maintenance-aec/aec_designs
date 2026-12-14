# <Authors> (<year>): the respondent-level check of the normal approximation ----
# Template. Copy to studies/<id>/normal_check.R and replace every <...>. For a family of experiments declared as a
# meta-analysis (guide outline, Stage 0): the experiment-level design draws each estimate from a normal distribution
# centred on its true effect at the published SE (with the published covariance when estimates share a control
# group). This script checks that on respondents, in a few experiments of typical size. Each experiment's own
# regression (the paper's code, its covariates and its SE type) is refit after the treatment labels are re-randomized
# as the experiment assigned them (complete random assignment with the realized arm sizes; whole clusters when the
# experiment assigned clusters). Two models: the sharp null (every respondent keeps the observed outcome under every
# arm) and a constant average effect <effect>, kept on the outcome's support: on a 0/1 outcome a share of the respondents
# who can move (0 for a positive effect, 1 for a negative one) flip, sized so the average effect is <effect>; on any other
# outcome the observed value plus <effect>, clipped to the observed range. Keep the header as
# the page's account of the check: which experiments, why they are typical, and how many simulations. The first
# block of output confirms the refit on the real labels reproduces the published estimates and SEs; a gap above
# machine precision fails the check before any simulation runs. When the published estimates are subgroup effects
# (a party within a week, Murphy et al.), set `subgroup` so each experiment's data are the subgroup alone: the labels are
# then re-randomized within it, which is exchangeable because the subgroup is conditioned on. When an experiment has two
# or more treated arms, the output also compares the correlation between two arms' re-randomized estimates with the
# published one (`published_corr`), since a design that draws estimates with a shared-control covariance assumes it.
# The published SE and covariance are single draws, so the SD ratio varies around 1 from arm to arm; the page says the
# design takes them as the truth. Writes output/normal_check_reproduction.csv and
# output/normal_check.csv. Run from the repository root.

suppressMessages({
  library(tidyverse)
  library(estimatr)
})

output_dir <- "studies/<id>/output"
sims <- if (identical(Sys.getenv("NORMAL_CHECK_SMOKE"), "1")) 5 else 500
set.seed(343)

responses <- <respondent-level data, filtered as the paper filters>
published <- <the published per-arm estimates: experiment_id, outcome, arm, estimate, std.error>
experiments <- c(<label> = "<experiment_id>", <label> = "<experiment_id>")
outcomes <- c("<outcome>")
effect <- <a constant effect on the outcome's scale>
subgroup <- NULL # or <a filter on a pre-treatment subgroup>, e.g. quote(pid_3_pre == "Democrat")
published_corr <- NULL # or a tibble: experiment_id, outcome, arm_1, arm_2, published_corr

# The paper's model for one experiment: its data, clusters (NULL if none), and formula ----
experiment_data <- function(experiment_id_, outcome_id) {
  d <- responses |> filter(<experiment column> == experiment_id_)
  if (!is.null(subgroup)) d <- d |> filter(!!subgroup)
  clusters <- if (all(is.na(d$<cluster column>))) NULL else d$<cluster column>
  list(d = d, clusters = clusters, formula = as.formula(str_c(outcome_id, " ~ <arm factor> + <covariates>")))
}

# One fit: the arm coefficients and SEs ----
fit_arms <- function(d, clusters, formula) {
  fit <- lm_robust(formula, data = d, clusters = clusters)
  keep <- str_starts(names(fit$coefficients), "<arm factor>")
  tibble(arm = str_remove(names(fit$coefficients)[keep], "^<arm factor>"), estimate = fit$coefficients[keep], std.error = fit$std.error[keep])
}

run_experiment <- function(label, experiment_id_, outcome_id) {
  s <- experiment_data(experiment_id_, outcome_id)
  d <- s$d
  if (all(is.na(d[[outcome_id]]))) return(NULL)
  y_obs <- d[[outcome_id]]
  lo <- min(y_obs, na.rm = TRUE)
  hi <- max(y_obs, na.rm = TRUE)
  arm <- as.character(d$<arm factor>)
  control <- "<control level>"
  # Clipping would put a binary outcome's Y(1) off the 0/1 support (see traps), so flip a share of the movable instead.
  if (all(y_obs %in% c(0, 1, NA))) {
    movable <- which(y_obs == if (effect > 0) 0 else 1)
    moved <- movable[runif(length(movable)) < abs(effect) * sum(!is.na(y_obs)) / length(movable)]
    y_treated <- y_obs
    y_treated[moved] <- 1 - y_obs[moved]
  } else {
    y_treated <- pmin(pmax(y_obs + effect, lo), hi)
  }
  sate <- mean(y_treated - y_obs, na.rm = TRUE)

  real <- fit_arms(d, s$clusters, s$formula)
  reproduction <-
    real |>
    inner_join(published |> filter(experiment_id == experiment_id_, outcome == outcome_id), by = "arm", suffix = c("", "_published")) |>
    summarize(label = label, outcome = outcome_id, arms = n(), largest_estimate_gap = max(abs(estimate - estimate_published)), largest_se_gap = max(abs(std.error - std.error_published)))
  stopifnot(reproduction$arms == nrow(real))

  # Re-randomize the labels as assigned. sample() on a named vector permutes the names with the values, so permute
  # unname()d values and reattach the names (see traps).
  relabel <- function() {
    if (is.null(s$clusters)) return(sample(arm))
    cluster_arm <- tapply(arm, s$clusters, \(a) a[[1]])
    shuffled <- setNames(sample(unname(cluster_arm)), names(cluster_arm))
    unname(shuffled[as.character(s$clusters)])
  }
  draws <-
    c("Sharp null", "Constant effect") |>
    map(\(model) {
      truth <- if (model == "Sharp null") 0 else sate
      map(seq_len(sims), \(i) {
        new_arm <- relabel()
        treated <- new_arm != control
        d_sim <- d |> mutate(<arm factor> = factor(new_arm, levels = levels(d$<arm factor>)))
        # Arithmetic on the treated indicator, not if_else(): if_else() refuses an integer outcome with a double.
        d_sim[[outcome_id]] <- if (model == "Sharp null") y_obs else y_obs + treated * (y_treated - y_obs)
        fit_arms(d_sim, s$clusters, s$formula) |> mutate(sim = i)
      }) |>
        list_rbind() |>
        mutate(model = model, truth = truth)
    }) |>
    list_rbind() |>
    inner_join(real |> select(arm, published_se = std.error), by = "arm") |>
    mutate(label = label, outcome = outcome_id, experiment_id = experiment_id_)
  list(reproduction = reproduction, draws = draws)
}

results <- map(names(experiments), \(label) map(outcomes, \(o) run_experiment(label, experiments[[label]], o))) |> list_flatten() |> compact()
reproduction <- results |> map("reproduction") |> list_rbind()
write_csv(reproduction, file.path(output_dir, "normal_check_reproduction.csv"))
print(reproduction)

# Summaries per arm. Gate: sd_ratio (SD of the re-randomized estimates over the published SE) near 1 under both
# models, the two-sided tail rate near 0.05, and the mean error near 0 in every experiment (a pooled mean can hide
# a collision in one block; see traps). An sd_ratio of 0 means the relabelling returned the observed
# assignment every time. ----
moment <- function(x, k) mean((x - mean(x))^k) / mean((x - mean(x))^2)^(k / 2)
normal_check <-
  results |>
  map("draws") |>
  list_rbind() |>
  summarize(
    mean_error = mean(estimate - truth), sd_estimate = sd(estimate), mean_se_estimate = mean(std.error),
    skewness = moment(estimate, 3), excess_kurtosis = moment(estimate, 4) - 3,
    ks_p = suppressWarnings(ks.test(estimate, "pnorm", mean(estimate), sd(estimate))$p.value),
    tail_two_sided = mean(abs(estimate - truth) > 1.96 * first(published_se)),
    tail_lower = mean(estimate - truth < -1.96 * first(published_se)), tail_upper = mean(estimate - truth > 1.96 * first(published_se)),
    published_se = first(published_se),
    .by = c(label, experiment_id, outcome, model, arm)) |>
  mutate(sd_ratio = sd_estimate / published_se, se_ratio = mean_se_estimate / published_se)
write_csv(normal_check, file.path(output_dir, "normal_check.csv"))
print(normal_check |> summarize(arms = n(), across(c(mean_error, sd_ratio, se_ratio, skewness, excess_kurtosis, tail_two_sided), \(x) mean(x)), min_ks_p = min(ks_p), .by = c(label, outcome, model)), n = Inf, width = Inf)

# Two treated arms sharing a control: the correlation of their re-randomized estimates against the published one ----
if (!is.null(published_corr)) {
  corr_check <-
    results |>
    map("draws") |>
    list_rbind() |>
    select(label, experiment_id, outcome, model, sim, arm, estimate) |>
    inner_join(published_corr, by = c("experiment_id", "outcome"), relationship = "many-to-many") |>
    filter(arm == arm_1 | arm == arm_2) |>
    mutate(which = if_else(arm == arm_1, "first", "second")) |>
    select(-arm) |>
    pivot_wider(names_from = which, values_from = estimate) |>
    summarize(simulated_corr = cor(first, second), published_corr = first(published_corr), .by = c(label, experiment_id, outcome, model, arm_1, arm_2))
  write_csv(corr_check, file.path(output_dir, "normal_check_corr.csv"))
  print(corr_check, n = Inf, width = Inf)
}
