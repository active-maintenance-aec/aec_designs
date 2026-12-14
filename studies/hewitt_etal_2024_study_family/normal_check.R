# Hewitt et al. (2024): the respondent-level check of the normal approximation ----
# The experiment-level design draws each advertisement's estimate from a normal distribution centred on its true effect
# with the published SE. This script checks that on respondents, in four studies of typical size (775 to 4,860
# respondents; 3 to 5 advertisements each; one 2018 study whose treatments were assigned to clusters). Each study's
# own regression (the outcome on content_id and the study's covariates, HC2, or CR2 clustered in 2018: the code of the
# maintained estimate_ates.R) is refit on the respondents after the advertisement labels are re-randomized
# (complete random assignment with the realized arm sizes; whole clusters in 2018). Two models: the sharp null (every
# respondent keeps the observed outcome under every arm) and a constant effect (every respondent's treated outcome is
# the observed outcome plus 2 points, capped at the top of the scale, so the true average effect is slightly under 2
# and the same for every advertisement). 500 simulations per model, study, and outcome. The first block of the output
# confirms the refit on the real labels reproduces the published estimates and SEs. Run from the repository root.

suppressMessages({
  library(tidyverse)
  library(estimatr)
})

repro <- "~/git_projects/active_maintenance/hewitt_etal_2024"
output_dir <- "studies/hewitt_etal_2024_study_family/output"
sims <- if (identical(Sys.getenv("HEWITT_SMOKE"), "1")) 5 else 500
set.seed(343)

responses <- read_rds(file.path(repro, "original_extracted/replication_archive/output/processed_data/responses.RDS")) |> filter(drop == 0)
published <- read_csv(file.path(repro, "maintained/output/ate_estimates.csv"), show_col_types = FALSE)
study_ids <- c(small_2020_downballot = "X620ceeae31bd", downballot_2020 = "X8eabc6f822c6", clustered_2018 = "Xf0130cfec75e", presidential_2020 = "X6b8d710d7a12")
effect <- 2

# The maintained estimate_ates.R's covariate handling, applied once to a study ----
lump_small_levels <- function(x) {
  x <- fct_lump_min(x, 20)
  if (all(table(x) != 1)) return(x)
  fct_lump_n(x, sum(table(x) > 1) - 1)
}
study_data <- function(study_id_, outcome_id) {
  d <- responses |> filter(study_id == study_id_)
  clusters <- if (all(is.na(d$cluster_id))) NULL else d$cluster_id
  covariates <-
    d |>
    select(starts_with("covariates.")) |>
    mutate(across(where(is.character), lump_small_levels)) |>
    select(where(~ !any(is.na(.)) & n_distinct(.) > 1)) |>
    colnames()
  d <- d |> mutate(across(all_of(covariates) & where(is.character), lump_small_levels))
  list(d = d, clusters = clusters, formula = as.formula(str_c(outcome_id, " ~ ", str_flatten(c("content_id", covariates), collapse = " + "))))
}

# One fit: the ad coefficients and SEs ----
fit_ads <- function(d, clusters, formula) {
  fit <- lm_robust(formula, data = d, clusters = clusters)
  keep <- str_starts(names(fit$coefficients), "content_id")
  tibble(content_id = str_remove(names(fit$coefficients)[keep], "^content_id"), estimate = fit$coefficients[keep], std.error = fit$std.error[keep])
}

run_study <- function(label, study_id_, outcome_id) {
  s <- study_data(study_id_, outcome_id)
  d <- s$d
  if (all(is.na(d[[outcome_id]]))) return(NULL)
  y_obs <- d[[outcome_id]]
  hi <- max(y_obs, na.rm = TRUE)
  arm <- as.character(d$content_id)
  control <- levels(d$content_id)[levels(d$content_id) %in% arm][1]
  sate <- mean(pmin(y_obs + effect, hi) - y_obs, na.rm = TRUE)

  real <- fit_ads(d, s$clusters, s$formula)
  published_fit <- published |> filter(study_id == study_id_, outcome == outcome_id)
  reproduction <- real |> inner_join(published_fit, by = "content_id", suffix = c("", "_published")) |>
    summarize(label = label, outcome = outcome_id, ads = n(), largest_estimate_gap = max(abs(estimate - estimate_published)), largest_se_gap = max(abs(std.error - std.error_published)))
  stopifnot(reproduction$ads == nrow(real))

  # Re-randomize the labels: cluster-level in 2018, respondent-level otherwise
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
        d_sim <- d |> mutate(content_id = factor(new_arm, levels = levels(d$content_id)))
        d_sim[[outcome_id]] <- if (model == "Sharp null") y_obs else y_obs + treated * (pmin(y_obs + effect, hi) - y_obs)
        fit_ads(d_sim, s$clusters, s$formula) |> mutate(sim = i)
      }) |>
        list_rbind() |>
        mutate(model = model, truth = truth)
    }) |>
    list_rbind() |>
    inner_join(real |> select(content_id, published_se = std.error), by = "content_id") |>
    mutate(label = label, outcome = outcome_id, study_id = study_id_)
  list(reproduction = reproduction, draws = draws)
}

results <- map(names(study_ids), \(label) map(c("favorability", "votechoice"), \(o) run_study(label, study_ids[[label]], o))) |> list_flatten() |> compact()
reproduction <- results |> map("reproduction") |> list_rbind()
write_csv(reproduction, file.path(output_dir, "normal_check_reproduction.csv"))
print(reproduction)

# Summaries per advertisement ----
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
    .by = c(label, study_id, outcome, model, content_id)) |>
  mutate(sd_ratio = sd_estimate / published_se, se_ratio = mean_se_estimate / published_se)
write_csv(normal_check, file.path(output_dir, "normal_check.csv"))
print(normal_check |> summarize(ads = n(), across(c(sd_ratio, se_ratio, skewness, excess_kurtosis, tail_two_sided), \(x) mean(x)), min_ks_p = min(ks_p), .by = c(label, outcome, model)), n = Inf, width = Inf)
