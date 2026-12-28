# Coppock, Green, and Porter (2026), Hypotheticals Study 2: diagnosis of the signed contrast ----
# Run from the repository root. Writes output/contrast_real.csv (the contrast on the observed data, for real
# party identification and for the hypothetical party identification in each scenario),
# output/contrast_diagnosands.csv (the as-run respondents under every model), and
# output/contrast_variations.csv (resampled respondents at four sizes under the held models of variations.R).
# The ex ante models give the pro-Democratic scenarios the effect named and the pro-Republican scenarios the
# opposite sign, so the contrast under a model is minus twice its `effect`. `CGP_H2_CONTRAST_SMOKE=1` runs a
# few simulations and writes nothing.

source("studies/coppock_green_porter_2026_study_h2/data.R")

library(future)
plan(multisession, workers = as.numeric(Sys.getenv("CGP_H2_CONTRAST_WORKERS", "4")))
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_green_porter_2026_study_h2/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_"))
source("studies/coppock_green_porter_2026_study_h2/design.R")
source("studies/coppock_green_porter_2026_study_h2/contrast_design.R")

smoke <- identical(Sys.getenv("CGP_H2_CONTRAST_SMOKE"), "1")
sims <- if (smoke) 8 else as.numeric(Sys.getenv("CGP_H2_CONTRAST_SIMS", "4000"))

# Real data: the contrast, and the as-run estimates it must equal the difference of ----
real_run <- \(design, data) {
  steps <- unclass(design)
  keep <- steps[-seq_len(which(map_chr(steps, \(s) attr(s, "step_type")) == "measurement")[1])]
  reduce(keep, `+`, .init = declare_model(data = data)) |> draw_estimates() |> as_tibble()
}
scenarios <- c("violence_hyp", "ukraine_hyp", "economy_hyp", "medical_hyp", "guns_hyp", "camps_hyp")
as_run_difference <- \(data) {
  real_run(design, data) |>
    summarize(as_run_difference = estimate[inquiry == "ATE_pro_rep"] - estimate[inquiry == "ATE_pro_dem"], .by = estimator)
}
contrast_real <-
  c("pid_7_post", scenarios) |>
  map(\(y) {
    data <- mutate(dat, Y = dat[[y]])
    real_run(contrast_design, data) |>
      left_join(as_run_difference(data), by = "estimator") |>
      mutate(outcome = y, n = sum(!is.na(data$Y)))
  }) |>
  list_rbind() |>
  mutate(matches_as_run = abs(estimate - as_run_difference) < 1e-10) |>
  select(outcome, estimator, estimate, std.error, statistic, p.value, conf.low, conf.high, as_run_difference, matches_as_run, n)
print(contrast_real, n = Inf, width = Inf)
stopifnot(nrow(contrast_real) == 21, all(contrast_real$matches_as_run))
if (!smoke) write_csv(contrast_real, file.path(output_dir, "contrast_real.csv"))

# The as-run respondents under every model ----
schedules <- map(schedules, \(s) select(s, all_of(covariates), matches("^Y_Z_")))
rm(cell_sets)
contrast_diagnosands <-
  as_tibble(diagnose_design(redesign(contrast_design, model = names(schedules)), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  left_join(select(models, model = design, family, rho, effect), by = "model") |>
  select(model, family, rho, effect, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims = n_sims)
print(contrast_diagnosands, n = Inf, width = Inf)

# Gate: with the respondents fixed, the contrast estimand is the difference of the two as-run estimands ----
as_run_estimands <-
  read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE) |>
  distinct(model = design, inquiry, mean_estimand) |>
  pivot_wider(names_from = inquiry, values_from = mean_estimand) |>
  mutate(as_run_contrast = ATE_pro_rep - ATE_pro_dem)
estimand_check <-
  contrast_diagnosands |>
  distinct(model, mean_estimand) |>
  left_join(as_run_estimands, by = "model") |>
  mutate(difference = mean_estimand - as_run_contrast)
print(estimand_check, n = Inf)
stopifnot(nrow(estimand_check) == nrow(models), !anyNA(estimand_check$difference), max(abs(estimand_check$difference)) < 1e-10,
  nrow(contrast_diagnosands) == 3 * nrow(models))
if (!smoke) write_csv(contrast_diagnosands, file.path(output_dir, "contrast_diagnosands.csv"))

# Resampled respondents at four sizes under the held models ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = -0.05, slope = 0", "Ex ante, effect = -0.1, slope = 0",
  "Ex ante, effect = -0.2, slope = 0", "Copula OLS, rho = 0")
sizes <- c(1525, 3050, 6100, 12200)
stopifnot(all(variation_models %in% models$design))
contrast_variations <-
  as_tibble(diagnose_design(redesign(contrast_variation, model = variation_models, n = sizes), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  left_join(select(models, model = design, family, rho, effect), by = "model") |>
  select(model, family, rho, effect, n, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims = n_sims)
print(contrast_variations, n = Inf, width = Inf)
stopifnot(nrow(contrast_variations) == length(variation_models) * length(sizes) * 3, !anyNA(contrast_variations$power))
if (!smoke) write_csv(contrast_variations, file.path(output_dir, "contrast_variations.csv"))
