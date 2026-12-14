# Coppock, Leeper, and Mullinix (2018): diagnosis of the paired meta-analysis design ----
# Run from the repository root. Models, each at the published spread of true effects (sd_study from the data, sd_within at
# its moment estimate, which is 0):
#   1. exact correspondence: b = 1, sigma_delta = 0 (Deming's own model; the gate).
#   2. correspondence with equation error: b = 1, sigma_delta at the moment estimate and at twice it.
#   3. the fitted model: b and sigma_delta at the moment estimates.
#   4. attenuated correspondence and none: b = 0.5 and b = 0, sigma_delta = 0.
#   5. correlated sampling errors between overlapping subgroups of one study and sample, at the overlaps error_cov.R
#      measures in the microdata (error_cor = 1; the mean overlap is 0.35), under models 1 and 3.
#   6. study-level departures: half and all of sigma_delta^2 shared by a study's subgroups, under model 3.
#   7. true subgroup departures within a study (sd_within 0.1, named in advance), under models 1 and 3: the only models in
#      which Table 1's within-study slope has variation in x to work with.
#   8. unequal samples: the original sample's respondents a quarter and four times as many (se_scale_original 2 and 0.5),
#      MTurk unchanged, under models 1 and 3. The true effects, and so every inquiry, are model 1's and model 3's; only
#      Deming's lambda changes, so under model 3 its slope should move and the moment estimators should not.
# Variations (Stage 5), under the fitted model: studies (half, published, double, four times) by respondents per sample
# (half, published, double, four times: se_scale 1 / sqrt(multiplier)).
# 1,000 simulations per model, 500 per variation. `META_SMOKE=1` runs a few and writes nothing. META_STAGE (models or
# variations) runs one part.

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
stage <- Sys.getenv("META_STAGE", "both")
source("studies/coppock_leeper_mullinix_2018_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)
output_dir <- "studies/coppock_leeper_mullinix_2018_study_meta/output"
sims_models <- if (smoke) 4 else 1000
sims_variations <- if (smoke) 4 else 500
b_fit <- published_pars$b
sd_fit <- published_pars$sigma_delta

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
    run_models("2. correspondence with equation error", sims_models, b = 1, sigma_delta = c(sd_fit, 2 * sd_fit)),
    run_models("3. fitted model", sims_models, b = b_fit, sigma_delta = sd_fit),
    run_models("4. attenuated or no correspondence", sims_models, b = c(0.5, 0), sigma_delta = 0),
    run_models("5. correlated errors within a study", sims_models, b = c(1, b_fit), sigma_delta = c(0, sd_fit), error_cor = 1) |> filter((b == 1 & sigma_delta == 0) | (b == b_fit & sigma_delta == sd_fit)),
    run_models("6. study-level departures", sims_models, b = b_fit, sigma_delta = sd_fit, delta_study_share = c(0.5, 1)),
    run_models("7. subgroup departures within a study", sims_models, b = c(1, b_fit), sigma_delta = c(0, sd_fit), sd_within = 0.1) |> filter((b == 1 & sigma_delta == 0) | (b == b_fit & sigma_delta == sd_fit)),
    run_models("8. unequal samples", sims_models, b = c(1, b_fit), sigma_delta = c(0, sd_fit), se_scale_original = c(2, 0.5)) |> filter((b == 1 & sigma_delta == 0) | (b == b_fit & sigma_delta == sd_fit))))
if (!smoke) write_csv(models, file.path(output_dir, "meta_diagnosands.csv"))
print(models |> filter(inquiry == "b") |> select(model, estimator, b, sigma_delta, error_cor, delta_study_share, sd_within, mean_estimate, median_estimate, bias, coverage, reject_b_1), n = 60, width = 250)
print(models |> filter(inquiry != "b") |> select(model, estimator, inquiry, b, sigma_delta, error_cor, se_scale_original, mean_estimand, mean_estimate, bias, coverage), n = 100, width = 250)
}

# Variations ----
if (stage %in% c("both", "variations")) {
n_multipliers <- c(0.5, 1, 2, 4)
variations <-
  run_models("variations, fitted model", sims_variations, b = b_fit, sigma_delta = sd_fit, k = round(27 * n_multipliers), se_scale = 1 / sqrt(n_multipliers)) |>
  mutate(study_multiplier = n_multipliers[match(k, round(27 * n_multipliers))], respondent_multiplier = 1 / se_scale^2)
if (!smoke) write_csv(variations, file.path(output_dir, "meta_variations.csv"))
print(variations |> filter(inquiry == "b", estimator != "Deming by study (Table 1, the paper's)") |> select(estimator, k, respondent_multiplier, bias, rmse, coverage, mean_ci_width), n = 60, width = 200)
}
