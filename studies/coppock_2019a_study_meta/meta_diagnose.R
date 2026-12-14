# Coppock (2019): diagnosis of the paired meta-analysis design ----
# Run from the repository root. Every model keeps the published spread of true MTurk effects (sd_study and sd_within from
# the moments) and, unless it says otherwise, the bootstrap error correlations of the design as run:
#   1. exact correspondence: b = 1, sigma_delta = 0 (true correlation 1).
#   2. the fitted model: b and sigma_delta at the moment estimates (true correlation 0.97).
#   3. the published correlation at face value: b = 1, sigma_delta set so the true correlation is 0.85.
#   4. half-size correspondence: b = 0.5 (original effects half of MTurk's), sigma_delta at the fitted value.
#   5. no correspondence: b = 0, with sigma_delta set so the true original effects keep the fitted model's spread. The
#      share of draws whose Pearson correlation reaches the published 0.85 is the paper's result read as a test.
#   6. independent errors (error_cor = 0), under models 1 and 2.
#   7. study-level departures: half and all of sigma_delta^2 shared by a study's effects, under model 3.
#   8. unequal samples: the original subjects a quarter and four times as many (se_scale_orig 2 and 0.5), MTurk unchanged,
#      under models 1 and 2. The true effects, and so every inquiry except the expected agreement, are those models'.
# Variations (Stage 5), under the fitted model: studies (6, the published 12, 24, 48) by subjects per arm (half, published,
# double, four times: se_scale 1 / sqrt(multiplier)).
# 1,000 simulations per model, 500 per variation. `META_SMOKE=1` runs a few and writes nothing. META_STAGE (models or
# variations) runs one part.

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
stage <- Sys.getenv("META_STAGE", "both")
source("studies/coppock_2019a_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)
output_dir <- "studies/coppock_2019a_study_meta/output"
sims_models <- if (smoke) 4 else 1000
sims_variations <- if (smoke) 4 else 500
v_mt <- published_pars$sd_study^2 + published_pars$sd_within^2
b_fit <- published_pars$b
sd_fit <- published_pars$sigma_delta
sd_face <- sqrt(v_mt * (1 / 0.85^2 - 1))
sd_orig_fit <- sqrt(b_fit^2 * v_mt + sd_fit^2)
is_model <- function(b_col, sd_col, b_value, sd_value) abs(b_col - b_value) < 1e-9 & abs(sd_col - sd_value) < 1e-9

run_models <- function(label, sims, ...) {
  out <- diagnose_design(redesign(design, ...), sims = sims, diagnosands = meta_diagnosands)$diagnosands_df |>
    mutate(model = label, sims = sims)
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {label} done"))
  out
}

# Models, each written to disk as it finishes ----
if (stage %in% c("both", "models")) {
model_specs <- list(
  \() run_models("1. exact correspondence", sims_models, b = 1, sigma_delta = 0),
  \() run_models("2. fitted model", sims_models, b = b_fit, sigma_delta = sd_fit),
  \() run_models("3. published correlation at face value", sims_models, b = 1, sigma_delta = sd_face),
  \() run_models("4. half-size correspondence", sims_models, b = 0.5, sigma_delta = sd_fit),
  \() run_models("5. no correspondence", sims_models, b = 0, sigma_delta = sd_orig_fit),
  \() run_models("6. independent errors", sims_models, b = c(1, b_fit), sigma_delta = c(0, sd_fit), error_cor = 0) |> filter(is_model(b, sigma_delta, 1, 0) | is_model(b, sigma_delta, b_fit, sd_fit)),
  \() run_models("7. study-level departures", sims_models, b = 1, sigma_delta = sd_face, delta_study_share = c(0.5, 1)),
  \() run_models("8. unequal samples", sims_models, b = c(1, b_fit), sigma_delta = c(0, sd_fit), se_scale_orig = c(2, 0.5)) |> filter(is_model(b, sigma_delta, 1, 0) | is_model(b, sigma_delta, b_fit, sd_fit)))
models <- NULL
for (spec in model_specs) {
  models <- bind_rows(models, spec())
  if (!smoke) write_csv(models, file.path(output_dir, "meta_diagnosands.csv"))
}
print(models |> count(model, estimator) |> count(model, name = "estimator_labels"))
print(models |> filter(inquiry %in% c("correlation", "significance_agreement")) |> select(model, estimator, inquiry, b, sigma_delta, error_cor, delta_study_share, se_scale_orig, mean_estimand, mean_estimate, bias, coverage, share_at_or_above_0.85, share_at_or_below_0.725), n = 100, width = 250)
print(models |> filter(!inquiry %in% c("correlation", "significance_agreement")) |> select(model, estimator, inquiry, b, sigma_delta, error_cor, se_scale_orig, mean_estimand, mean_estimate, median_estimate, bias, coverage, failed), n = 100, width = 250)
}

# Variations ----
if (stage %in% c("both", "variations")) {
n_multipliers <- c(0.5, 1, 2, 4)
variations <-
  run_models("variations, fitted model", sims_variations, b = b_fit, sigma_delta = sd_fit, k = round(12 * n_multipliers), se_scale = 1 / sqrt(n_multipliers)) |>
  mutate(study_multiplier = n_multipliers[match(k, round(12 * n_multipliers))], respondent_multiplier = 1 / se_scale^2)
if (!smoke) write_csv(variations, file.path(output_dir, "meta_variations.csv"))
print(variations |> filter(inquiry %in% c("correlation", "significance_agreement")) |> select(estimator, inquiry, k, respondent_multiplier, mean_estimand, bias, rmse, coverage, mean_ci_width), n = 60, width = 200)
}
