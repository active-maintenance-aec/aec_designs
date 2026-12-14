# Coppock and Green (2015): diagnosis of the paired meta-analysis design ----
# Run from the repository root. Every model keeps the published spread of true lab effects (sd_study and sd_within from
# the moments) and, unless it says otherwise, the shared-control error correlations of the design as run:
#   1. exact correspondence: b = 1, sigma_delta = 0 (true correlation 1).
#   2. the fitted model: b and sigma_delta at the moment estimates (true correlation 0.75).
#   3. correspondence with equation error: b = 1, sigma_delta at the moment estimate.
#   4. no correspondence: b = 0, with sigma_delta set so the true field effects keep the fitted model's spread. The share
#      of draws whose Spearman coefficient reaches the published 0.73 is the paper's result read as a test.
#   5. independent errors (error_cor = 0), under models 1 and 2.
#   6. study-level departures: half and all of sigma_delta^2 shared by a study's effects, under model 2.
#   7. unequal samples: the lab subjects a quarter and four times as many (se_scale_lab 2 and 0.5), field unchanged, under
#      models 1 and 2. The true effects, and so every inquiry, are those models'; only Deming's lambda changes.
# Variations (Stage 5), under the fitted model: studies (6, the published 12, 24, 48) by subjects per arm (half, published,
# double, four times: se_scale 1 / sqrt(multiplier)).
# 1,000 simulations per model, 500 per variation. `META_SMOKE=1` runs a few and writes nothing. META_STAGE (models or
# variations) runs one part.

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
stage <- Sys.getenv("META_STAGE", "both")
source("studies/coppock_green_2015_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)
output_dir <- "studies/coppock_green_2015_study_meta/output"
sims_models <- if (smoke) 4 else 1000
sims_variations <- if (smoke) 4 else 500
b_fit <- published_pars$b
sd_fit <- published_pars$sigma_delta
sd_field_fit <- sqrt(b_fit^2 * (published_pars$sd_study^2 + published_pars$sd_within^2) + sd_fit^2)
is_model <- function(b_col, sd_col, b_value, sd_value) abs(b_col - b_value) < 1e-9 & abs(sd_col - sd_value) < 1e-9

run_models <- function(label, sims, ...) {
  out <- diagnose_design(redesign(design, ...), sims = sims, diagnosands = meta_diagnosands)$diagnosands_df |>
    mutate(model = label, sims = sims)
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {label} done"))
  out
}

# Models ----
if (stage %in% c("both", "models")) {
models <-
  list_rbind(list(
    run_models("1. exact correspondence", sims_models, b = 1, sigma_delta = 0),
    run_models("2. fitted model", sims_models, b = b_fit, sigma_delta = sd_fit),
    run_models("3. correspondence with equation error", sims_models, b = 1, sigma_delta = sd_fit),
    run_models("4. no correspondence", sims_models, b = 0, sigma_delta = sd_field_fit),
    run_models("5. independent errors", sims_models, b = c(1, b_fit), sigma_delta = c(0, sd_fit), error_cor = 0) |> filter(is_model(b, sigma_delta, 1, 0) | is_model(b, sigma_delta, b_fit, sd_fit)),
    run_models("6. study-level departures", sims_models, b = b_fit, sigma_delta = sd_fit, delta_study_share = c(0.5, 1)),
    run_models("7. unequal samples", sims_models, b = c(1, b_fit), sigma_delta = c(0, sd_fit), se_scale_lab = c(2, 0.5)) |> filter(is_model(b, sigma_delta, 1, 0) | is_model(b, sigma_delta, b_fit, sd_fit))))
if (!smoke) write_csv(models, file.path(output_dir, "meta_diagnosands.csv"))
print(models |> count(model, estimator) |> count(model, name = "estimator_labels"))
print(models |> filter(inquiry %in% c("correlation", "rank_correlation_sample")) |> select(model, estimator, inquiry, b, sigma_delta, error_cor, delta_study_share, se_scale_lab, mean_estimand, mean_estimate, bias, coverage, share_above_0.73), n = 100, width = 250)
print(models |> filter(!inquiry %in% c("correlation", "rank_correlation_sample")) |> select(model, estimator, inquiry, b, sigma_delta, error_cor, se_scale_lab, mean_estimand, mean_estimate, median_estimate, bias, coverage, failed), n = 100, width = 250)
}

# Variations ----
if (stage %in% c("both", "variations")) {
n_multipliers <- c(0.5, 1, 2, 4)
variations <-
  run_models("variations, fitted model", sims_variations, b = b_fit, sigma_delta = sd_fit, k = round(12 * n_multipliers), se_scale = 1 / sqrt(n_multipliers)) |>
  mutate(study_multiplier = n_multipliers[match(k, round(12 * n_multipliers))], respondent_multiplier = 1 / se_scale^2)
if (!smoke) write_csv(variations, file.path(output_dir, "meta_variations.csv"))
print(variations |> filter(inquiry == "correlation") |> select(estimator, k, respondent_multiplier, bias, rmse, coverage, mean_ci_width), n = 60, width = 200)
}
