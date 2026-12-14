# Coppock (2022), Figure 5.16: diagnosis of the CATE-correlation design, facet by facet ----
# Run from the repository root. In each of the six facets:
#   1. the fitted model: the facet's moment parameters (cate_real_data.R) and the bootstrap error correlations.
#   2. parallel effects: b = 1 and sigma_delta = 0, so the true CATEs of the two groups are equal and correlate 1 (the
#      book's claim taken literally), with the fitted spread of the true group-1 CATEs.
#   3. independent errors (error_cor = 0), under model 1.
# Variations, under parallel effects: respondents per subgroup (as run, double, four times, eight times: se_scale
# 1 / sqrt(multiplier)).
# 500 simulations per model and facet, 300 per variation. `META_SMOKE=1` runs a few and writes nothing.

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
source("studies/coppock_2022_study_meta/cate_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)
output_dir <- "studies/coppock_2022_study_meta/output"
sims_models <- if (smoke) 4 else 500
sims_variations <- if (smoke) 4 else 300

# Every parameter is named in redesign(): a parameter left to the design's defaults keeps the first facet's value
run_facet <- function(f, label, sims, ...) {
  p <- published_pars[published_pars$facet == f, ]
  args <- modifyList(list(facet = f, m = p$m, b = p$b, sigma_delta = p$sigma_delta, sd_cluster = p$sd_cluster, sd_within = p$sd_within), list(...))
  out <- diagnose_design(do.call(redesign, c(list(cate_design), args)), sims = sims, diagnosands = cate_diagnosands)$diagnosands_df |>
    mutate(facet = f, model = label, sims = sims)
  if (nrow(out) == 0) stop(str_glue("{f}, {label}: no diagnosand rows (every draw failed)"))
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {f}: {label} done"))
  out
}

models <- NULL
for (f in facets) {
  models <- bind_rows(models,
    run_facet(f, "1. fitted model", sims_models),
    run_facet(f, "2. parallel effects", sims_models, b = 1, sigma_delta = 0),
    run_facet(f, "3. independent errors", sims_models, error_cor = 0))
  if (!smoke) write_csv(models, file.path(output_dir, "cate_diagnosands.csv"))
}
print(models |> select(facet, model, estimator, inquiry, mean_estimand, mean_estimate, median_estimate, bias, coverage, q05_estimate, q95_estimate, failed), n = 200, width = 250)

n_multipliers <- c(1, 2, 4, 8)
variations <-
  map(facets, \(f) run_facet(f, "variations, parallel effects", sims_variations, b = 1, sigma_delta = 0, se_scale = 1 / sqrt(n_multipliers))) |>
  list_rbind() |>
  mutate(respondent_multiplier = round(1 / se_scale^2, 2))
if (!smoke) write_csv(variations, file.path(output_dir, "cate_variations.csv"))
print(variations |> filter(inquiry == "correlation") |> select(facet, estimator, respondent_multiplier, mean_estimate, median_estimate, q05_estimate, coverage), n = 100, width = 200)
