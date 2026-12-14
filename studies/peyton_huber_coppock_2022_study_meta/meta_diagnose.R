# Peyton, Huber, and Coppock (2022): diagnosis of the paired pre-COVID and COVID-era design, panel by panel ----
# Run from the repository root. In each panel (non-conjoint, conjoint):
#   1. the fitted model: the panel's moment parameters (real_data_check.R) and the published-pool error covariances.
#   2. unchanged effects: a = 0, b = 1, and sigma_delta = 0, so every COVID-era effect equals its pre-COVID effect, with
#      the fitted spread of the true pre-COVID effects.
#   3. independent errors (error_cor = 0), under model 1.
# Variations, under models 1 and 2: respondents in both samples (as run, double, four times, eight times: se_scale
# 1 / sqrt(multiplier)).
# 500 simulations per model and panel, 300 per variation. `META_SMOKE=1` runs a few and writes nothing.

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
source("studies/peyton_huber_coppock_2022_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)
output_dir <- "studies/peyton_huber_coppock_2022_study_meta/output"
sims_models <- if (smoke) 4 else 500
sims_variations <- if (smoke) 4 else 300

# Every parameter is named in redesign(): a parameter left to the design's defaults keeps the non-conjoint panel's value
run_panel <- function(p, label, sims, ...) {
  pp <- published_pars[published_pars$panel == p, ]
  args <- modifyList(list(panel = p, m = pp$m, a = pp$a, b = pp$b, sigma_delta = pp$sigma_delta, sd_group = pp$sd_group, sd_within = pp$sd_within), list(...))
  out <- diagnose_design(do.call(redesign, c(list(design), args)), sims = sims, diagnosands = pair_diagnosands)$diagnosands_df |>
    mutate(panel = p, model = label, sims = sims)
  if (nrow(out) == 0) stop(str_glue("{p}, {label}: no diagnosand rows (every draw failed)"))
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {p}: {label} done"))
  out
}

models <- NULL
for (p in panels) {
  models <- bind_rows(models,
    run_panel(p, "1. fitted model", sims_models),
    run_panel(p, "2. unchanged effects", sims_models, a = 0, b = 1, sigma_delta = 0),
    run_panel(p, "3. independent errors", sims_models, error_cor = 0))
  if (!smoke) write_csv(models, file.path(output_dir, "diagnosands.csv"))
}
print(models |> select(panel, model, estimator, inquiry, mean_estimand, mean_estimate, median_estimate, bias, coverage, q05_estimate, q95_estimate, failed), n = 200, width = 250)

n_multipliers <- c(1, 2, 4, 8)
variations <-
  map(panels, \(p) bind_rows(
    run_panel(p, "variations, fitted model", sims_variations, se_scale = 1 / sqrt(n_multipliers)),
    run_panel(p, "variations, unchanged effects", sims_variations, a = 0, b = 1, sigma_delta = 0, se_scale = 1 / sqrt(n_multipliers)))) |>
  list_rbind() |>
  mutate(respondent_multiplier = round(1 / se_scale^2, 2))
if (!smoke) write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations |> filter(inquiry %in% c("ratio_of_means", "significant_differences")) |> select(panel, model, estimator, inquiry, respondent_multiplier, mean_estimand, median_estimate, q05_estimate, q95_estimate), n = 100, width = 200)
