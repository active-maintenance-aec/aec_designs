# Coppock (2022), chapter 6: diagnosis of the paired persistence design ----
# Run from the repository root. Every model keeps the true wave-1 effects at their empirical Bayes values and, unless it
# says otherwise, the bootstrap error correlations of the design as run:
#   1. the fitted model: each group's ratio at its moment estimate.
#   2. the book at face value: 0.50 in the stronger group and 0.21 in the weaker (Table 6.2).
#   3. common persistence: 0.35 in both groups, so the book's prediction is wrong.
#   4. no persistence: 0 in both groups.
#   5. full persistence: 1 in both groups.
#   6. heterogeneous ratios: each effect's ratio varies around its group's with SD 0.25, under model 1.
#   7. independent errors (error_cor = 0), under model 1.
#   8. immediate effects half and twice as large (tau1_scale 0.5 and 2), under model 1.
# Variations (Stage 5), under the fitted model: cells (6, the published 12, 24, 48) by respondents per cell (half,
# published, double, four times: se_scale 1 / sqrt(multiplier)).
# 1,000 simulations per model, 500 per variation; each model is written to disk as it finishes. `META_SMOKE=1` runs a few
# and writes nothing. META_STAGE (models or variations) runs one part.

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
stage <- Sys.getenv("META_STAGE", "both")
source("studies/coppock_2022_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)
output_dir <- "studies/coppock_2022_study_meta/output"
sims_models <- if (smoke) 4 else 1000
sims_variations <- if (smoke) 4 else 500
rho_s <- published_pars$stronger
rho_w <- published_pars$weaker

run_models <- function(label, sims, ...) {
  out <- diagnose_design(redesign(design, ...), sims = sims, diagnosands = meta_diagnosands)$diagnosands_df |>
    mutate(model = label, sims = sims)
  # A model whose every draw failed returns no rows; stop rather than write a table without it.
  if (nrow(out) == 0) stop(str_glue("{label}: no diagnosand rows (every draw failed)"))
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {label} done"))
  out
}

# Models ----
if (stage %in% c("both", "models")) {
  model_specs <- list(
    # Model 1 names its parameters: a no-argument redesign() keeps closures that multisession workers cannot resolve
    # (`with_ratios` not found), so every draw failed and the model returned no rows.
    \() run_models("1. fitted model", sims_models, rho_stronger = rho_s, rho_weaker = rho_w),
    \() run_models("2. the book at face value", sims_models, rho_stronger = 0.50, rho_weaker = 0.21),
    \() run_models("3. common persistence", sims_models, rho_stronger = 0.35, rho_weaker = 0.35),
    \() run_models("4. no persistence", sims_models, rho_stronger = 0, rho_weaker = 0),
    \() run_models("5. full persistence", sims_models, rho_stronger = 1, rho_weaker = 1),
    \() run_models("6. heterogeneous ratios", sims_models, sigma_rho = 0.25),
    \() run_models("7. independent errors", sims_models, error_cor = 0),
    \() run_models("8. immediate effects rescaled", sims_models, tau1_scale = c(0.5, 2)))
  models <- NULL
  for (spec in model_specs) {
    models <- bind_rows(models, spec())
    if (!smoke) write_csv(models, file.path(output_dir, "meta_diagnosands.csv"))
  }
  print(models |> select(model, estimator, inquiry, rho_stronger, rho_weaker, tau1_scale, mean_estimand, mean_estimate, bias, rmse, coverage, reject_0, failed), n = 200, width = 250)
}

# Variations ----
if (stage %in% c("both", "variations")) {
  n_multipliers <- c(0.5, 1, 2, 4)
  variations <-
    run_models("variations, fitted model", sims_variations, k = round(12 * n_multipliers), se_scale = 1 / sqrt(n_multipliers)) |>
    mutate(cell_multiplier = n_multipliers[match(k, round(12 * n_multipliers))], respondent_multiplier = round(1 / se_scale^2, 2))
  if (!smoke) write_csv(variations, file.path(output_dir, "meta_variations.csv"))
  print(variations |> filter(inquiry %in% c("rho_overall", "rho_difference")) |> select(estimator, inquiry, k, respondent_multiplier, bias, rmse, coverage, reject_0, mean_ci_width, failed), n = 100, width = 200)
}
