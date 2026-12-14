# Murphy, Coppock, Hill, and Vavreck (2026): diagnosis of the meta-regression design ----
# Run from the repository root. The 12 cells are the four outcomes crossed with the three emotion indices; the
# headline cells are the six of Figures 2 and 3 (favorability and vote choice, on the positive, negative, and intended
# indices). The models cross the slope b (0, the published slope, and the meaningful slope: the one that moves the CATE
# by 0.02 (2 points on the 0 to 1 outcome scales) between the rating's 5th and 95th percentiles; 0.02 is twice the
# average favorability CATE in these data, 0.010 precision-weighted, and five times the average vote choice CATE) with tau (0, and the published tau when it exceeds
# 0.001; the published tau is zero to four decimals in the turnout cells and two of the favorability cells, and a model that
# repeats tau = 0 is not run twice). The intercept is the published one. Stages (MURPHY_STAGE): models (12 cells, 1,000 simulations per model),
# curve (the six headline cells: power across slopes b = m * the SD of the paper's estimator at b = 0 in the models
# stage, m from 1 to 5, at the published tau, 500 simulations, for the minimum detectable slope), variations (the six headline cells: the number of weeks K
# from half to double the cell's weeks, and the CATEs' precision times 0.5, 1, 2, and 4, at b = 0 and the meaningful
# slope and the published tau, 300 simulations). Each cell's diagnosands are written to output/cells/<stage>/ as the
# cell finishes, with a timestamped line, and every output carries a `sims` column. `MURPHY_SMOKE=1` runs a few
# simulations on two cells and writes nothing. Writes output/meta_diagnosands.csv, output/meta_power_curve.csv,
# and output/meta_variations.csv.

smoke <- identical(Sys.getenv("MURPHY_SMOKE"), "1")
stage <- Sys.getenv("MURPHY_STAGE", "all")
source("studies/murphy_etal_2026_study_family/meta_design.R")

library(future)
plan(multisession, workers = 4)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/murphy_etal_2026_study_family/output"

save_cell <- function(diagnosands, stage, cell) {
  if (!smoke) {
    cell_dir <- file.path(output_dir, "cells", stage)
    dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
    write_csv(diagnosands, file.path(cell_dir, str_c(str_replace_all(cell, "[^A-Za-z0-9]+", "_"), ".csv")))
  }
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {stage}: {cell} done"))
  diagnosands
}

check <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE)
headline <- check |> filter(dv %in% c("Favorability", "Vote Choice"))
if (smoke) {
  check <- check[c(1, 4), ]
  headline <- headline[c(1, 4), ]
}

# Models ----
if (stage %in% c("all", "models")) {
meta_diagnosands <-
  check |>
  pmap(\(dv, index, published_slope, published_intercept, published_tau, meaningful_slope, ...) {
    taus <- c(0, if (published_tau > 0.001) published_tau)
    designs <- redesign(meta_design, dv = dv, index = index, a = published_intercept, b = c(0, published_slope, meaningful_slope), tau = taus)
    sims <- if (smoke) 4 else 1000
    diagnose_design(designs, sims = sims)$diagnosands_df |>
      mutate(
        cell = str_c(dv, " | ", index), published_slope = published_slope, published_tau = published_tau, meaningful_slope = meaningful_slope,
        slope_model = case_when(b == 0 ~ "zero", b == published_slope ~ "published", .default = "meaningful"), sims = sims) |>
      save_cell("models", str_c(dv, " | ", index))
  }) |>
  list_rbind() |>
  select(cell, dv, index, a, b, tau, slope_model, published_slope, published_tau, meaningful_slope, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
print(meta_diagnosands, n = Inf)
if (!smoke) write_csv(meta_diagnosands, file.path(output_dir, "meta_diagnosands.csv"))
}

# Power curve: slopes in multiples of the design's SD of the slope estimate, for the minimum detectable slope ----
# The reference SD is the paper's estimator's SD at a true slope of zero in the models above (at the published tau),
# not the published SE: in the vote choice cell on the positive index the published robust SE (0.021) is far below the
# design's SD (0.038), and a grid in published SEs stops at 71 percent power there. Requires the models stage's output.
if (stage %in% c("all", "curve")) {
multiples <- c(1, 1.5, 2, 2.5, 3, 3.5, 4, 5)
sd_reference <-
  read_csv(file.path(output_dir, "meta_diagnosands.csv"), show_col_types = FALSE) |>
  filter(inquiry == "slope", estimator == "rma.mv, CR2 by week", slope_model == "zero") |>
  slice_max(tau, by = c(dv, index)) |>
  select(dv, index, sd_reference = sd_estimate)
meta_power_curve <-
  headline |>
  left_join(sd_reference, by = c("dv", "index")) |>
  pmap(\(dv, index, published_se, published_intercept, published_tau, meaningful_slope, sd_reference, ...) {
    designs <- redesign(meta_design, dv = dv, index = index, a = published_intercept, b = multiples * sd_reference, tau = published_tau)
    sims <- if (smoke) 4 else 500
    diagnose_design(designs, sims = sims)$diagnosands_df |>
      mutate(cell = str_c(dv, " | ", index), published_se = published_se, sd_reference = sd_reference, sd_multiple = b / sd_reference, published_tau = published_tau, meaningful_slope = meaningful_slope, sims = sims) |>
      save_cell("curve", str_c(dv, " | ", index))
  }) |>
  list_rbind() |>
  filter(inquiry == "slope") |>
  select(cell, dv, index, b, sd_multiple, tau, published_se, sd_reference, meaningful_slope, estimator, mean_estimate, bias, power, coverage, sims)
if (!smoke) write_csv(meta_power_curve, file.path(output_dir, "meta_power_curve.csv"))
}

# Variations: the number of weeks and the per-experiment n ----
if (stage %in% c("all", "variations") && !smoke) {
n_multipliers <- c(0.5, 1, 2, 4)
meta_variations <-
  headline |>
  pmap(\(dv, index, published_intercept, published_tau, meaningful_slope, k_weeks, ...) {
    designs <- redesign(meta_design, dv = dv, index = index, a = published_intercept, b = c(0, meaningful_slope), tau = published_tau,
      k_weeks = round(k_weeks * c(0.5, 1, 2)), se_scale = 1 / sqrt(n_multipliers))
    diagnose_design(designs, sims = 300)$diagnosands_df |>
      mutate(cell = str_c(dv, " | ", index), n_multiplier = round(1 / se_scale^2, 2), k_multiple = k_weeks / !!k_weeks, published_tau = published_tau, meaningful_slope = meaningful_slope, sims = 300) |>
      save_cell("variations", str_c(dv, " | ", index))
  }) |>
  list_rbind() |>
  filter(inquiry == "slope") |>
  select(cell, dv, index, b, tau, k_weeks, k_multiple, n_multiplier, meaningful_slope, estimator, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(meta_variations, file.path(output_dir, "meta_variations.csv"))
}
