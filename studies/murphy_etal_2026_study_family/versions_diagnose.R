# Murphy, Coppock, Hill, and Vavreck (2026): diagnosis of the randomized-versions design ----
# Run from the repository root. The two cells are favorability and vote choice (the versions design has no emotion
# index: the inquiry is the version effect, not a slope). The version effects are 0, 0.5, 1, and 2 points; 2 points
# is the meaningful slope of the as-run diagnosis carried across the whole 5th to 95th percentile range of the
# rating, so an edit that moves the rating a share s of that range has delta = 0.02 * s under the as-run model.
# tau_diff is 0 and sqrt(2) times the outcome's largest published tau over the three indices (the difference of
# two CATEs with independent residual effects). Stages (VERSIONS_STAGE): models (the four deltas by the two
# tau_diffs at the outcome's own weeks and respondents, 1,000 simulations), variations (the four deltas at the
# larger tau_diff, weeks K from half to double, and the CATEs' precision times 0.5, 1, 2, and 4, 500 simulations),
# confounded (the as-run design in the six headline cells with a causal slope of zero and a confounding slope equal
# to the meaningful slope, at the published tau, 1,000 simulations). `VERSIONS_SMOKE=1` runs a few simulations and
# writes nothing. Writes output/versions_diagnosands.csv, output/versions_variations.csv, and
# output/confounded_diagnosands.csv.

smoke <- identical(Sys.getenv("VERSIONS_SMOKE"), "1")
stage <- Sys.getenv("VERSIONS_STAGE", "all")
source("studies/murphy_etal_2026_study_family/versions_design.R")

library(future)
plan(multisession, workers = 4)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/murphy_etal_2026_study_family/output"

check <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE)
headline <- check |> filter(dv %in% c("Favorability", "Vote Choice"))
cells <- headline |> summarize(k_weeks = first(k_weeks), tau_diff = sqrt(2) * max(published_tau), .by = dv)
deltas <- c(0, 0.005, 0.01, 0.02)

# Models ----
if (stage %in% c("all", "models")) {
sims <- if (smoke) 20 else 1000
versions_diagnosands <-
  cells |>
  pmap(\(dv, k_weeks, tau_diff) {
    designs <- redesign(versions_design, dv = dv, k_weeks = k_weeks, delta = deltas, tau_diff = c(0, tau_diff))
    diagnosands <- diagnose_design(designs, sims = sims)$diagnosands_df |> mutate(sims = sims)
    print(str_glue("{format(Sys.time(), '%H:%M:%S')} models: {dv} done"))
    diagnosands
  }) |>
  list_rbind() |>
  select(dv, k_weeks, delta, tau_diff, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
print(versions_diagnosands, n = Inf)
if (!smoke) write_csv(versions_diagnosands, file.path(output_dir, "versions_diagnosands.csv"))
}

# Variations: the number of weeks and the per-experiment n ----
if (stage %in% c("all", "variations")) {
sims <- if (smoke) 20 else 500
n_multipliers <- if (smoke) 1 else c(0.5, 1, 2, 4)
versions_variations <-
  cells |>
  pmap(\(dv, k_weeks, tau_diff) {
    designs <- redesign(versions_design, dv = dv, k_weeks = round(k_weeks * c(0.5, 1, 2)), se_scale = 1 / sqrt(n_multipliers), delta = deltas, tau_diff = tau_diff)
    diagnosands <- diagnose_design(designs, sims = sims)$diagnosands_df |>
      mutate(n_multiplier = round(1 / se_scale^2, 2), k_multiple = k_weeks / !!k_weeks, sims = sims)
    print(str_glue("{format(Sys.time(), '%H:%M:%S')} variations: {dv} done"))
    diagnosands
  }) |>
  list_rbind() |>
  filter(inquiry == "delta") |>
  select(dv, delta, tau_diff, k_weeks, k_multiple, n_multiplier, estimator, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
print(versions_variations, n = 30)
if (!smoke) write_csv(versions_variations, file.path(output_dir, "versions_variations.csv"))
}

# The as-run design under the confounded model ----
if (stage %in% c("all", "confounded")) {
sims <- if (smoke) 20 else 1000
confounded_cells <- if (smoke) headline[c(1, 4), ] else headline
confounded_diagnosands <-
  confounded_cells |>
  pmap(\(dv, index, published_intercept, published_tau, meaningful_slope, ...) {
    design <- redesign(confounded_design, dv = dv, index = index, a = published_intercept, b = 0, g = meaningful_slope, tau = published_tau)
    diagnosands <- diagnose_design(design, sims = sims)$diagnosands_df |> mutate(sims = sims)
    print(str_glue("{format(Sys.time(), '%H:%M:%S')} confounded: {dv} | {index} done"))
    diagnosands
  }) |>
  list_rbind() |>
  filter(inquiry == "slope") |>
  select(dv, index, b, g, tau, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
print(confounded_diagnosands, n = Inf)
if (!smoke) write_csv(confounded_diagnosands, file.path(output_dir, "confounded_diagnosands.csv"))
}
