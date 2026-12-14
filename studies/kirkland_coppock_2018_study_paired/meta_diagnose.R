# Kirkland and Coppock (2018), paired comparison: diagnosis of the MTurk and YouGov design ----
# Run from the repository root. Models, each at the fitted spread of true effects (data.R and real_data_check.R):
#   1. the fitted model: b, a, and sigma_delta at the moment estimates, the measured error covariances.
#   2. exact correspondence: a = 0, b = 1, sigma_delta = 0 (Deming's own model, and the paper's "parallel effects").
#   3. equation error: the fitted slope with sigma_delta 0.03 (true correlation near the published 0.95) and 0.06 (0.84).
#   4. no relationship: b = 0 with YouGov effects the fitted size (a at the YouGov mean, sigma_delta at their SD): the
#      benchmark for the paper's claim, the share of draws whose Pearson correlation reaches the published value.
#   5. independent errors (error_cor = 0), under models 1 and 3's 0.03.
#   6. a change in only one sample's size: YouGov SEs four times and half the published (se_scale_yougov 2 and 0.5), under
#      models 1 and 3's 0.06, where the summaries separate.
# Variations (Stage 5), under the fitted model and the 0.03 equation-error model: respondents in both samples (half, as run,
# double, four times, eight times; se_scale 1 / sqrt(multiplier)); the redesign reads the width of the moments interval.
# 1,000 simulations per model, 500 per variation. `META_SMOKE=1` runs a few and writes nothing.

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
source("studies/kirkland_coppock_2018_study_paired/meta_design.R")

library(future)
plan(multisession, workers = 2)
set.seed(343)
output_dir <- "studies/kirkland_coppock_2018_study_paired/output"
sims_models <- if (smoke) 4 else 1000
sims_variations <- if (smoke) 4 else 500
pp <- published_pars
yougov_sd <- sd(pairs$estimate_yougov)

# Every parameter is named in redesign() so no model inherits another's value
run_models <- function(label, sims, ...) {
  args <- modifyList(list(m = pp$m, a = pp$a, b = pp$b, sigma_delta = pp$sigma_delta, sd_group = pp$sd_group, sd_within = pp$sd_within), list(...))
  out <- diagnose_design(do.call(redesign, c(list(design), args)), sims = sims, diagnosands = pair_diagnosands)$diagnosands_df |>
    mutate(model = label, sims = sims)
  if (nrow(out) == 0) stop(str_glue("{label}: no diagnosand rows"))
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {label} done"))
  out
}

models <-
  list_rbind(list(
    run_models("1. fitted model", sims_models),
    run_models("2. exact correspondence", sims_models, a = 0, b = 1, sigma_delta = 0),
    run_models("3. equation error", sims_models, sigma_delta = c(0.03, 0.06)),
    run_models("4. no relationship", sims_models, a = mean(pairs$estimate_yougov), b = 0, sigma_delta = sqrt(yougov_sd^2 - mean(pairs$se_yougov^2))),
    run_models("5. independent errors", sims_models, error_cor = 0, sigma_delta = c(pp$sigma_delta, 0.03)),
    run_models("6. one sample's size changed", sims_models, se_scale_yougov = c(2, 0.5), sigma_delta = c(pp$sigma_delta, 0.06))))
if (!smoke) write_csv(models, file.path(output_dir, "diagnosands.csv"))
print(models |> select(model, estimator, inquiry, sigma_delta, error_cor, se_scale_yougov, mean_estimand, mean_estimate, bias, coverage, reach_published) |> arrange(inquiry, model), n = 400, width = 250)

n_multipliers <- c(0.5, 1, 2, 4, 8)
variations <-
  bind_rows(
    run_models("variations, fitted model", sims_variations, se_scale = 1 / sqrt(n_multipliers)),
    run_models("variations, equation error", sims_variations, sigma_delta = 0.03, se_scale = 1 / sqrt(n_multipliers))) |>
  mutate(respondent_multiplier = round(1 / se_scale^2, 2))
if (!smoke) write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations |> filter(estimator == "Moments net of error covariance, group bootstrap") |> select(model, inquiry, respondent_multiplier, mean_estimand, median_estimate, q05_estimate, q95_estimate, sd_estimate, mean_ci_width, coverage), n = 100, width = 250)
