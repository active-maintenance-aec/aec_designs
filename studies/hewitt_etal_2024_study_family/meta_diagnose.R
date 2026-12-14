# Hewitt et al. (2024): diagnosis of the meta-analysis design ----
# Run from the repository root. For each of the six outcome-by-context cells (the dichotomized vote choice is the same
# design with a rescaled outcome and is left out) the models cross mu (0, the published estimate) with tau (0, the
# published estimate, twice it); the published values are the multilevel model's (output/real_data_check.csv). The
# models run 2,000 simulations each without the profile-likelihood intervals for tau, the slow step (about 2 seconds
# per simulation in the largest cell); a separate block of 500 simulations per model reports the coverage of those
# intervals. The variations hold mu at the published value and vary the number of studies K and the respondents per
# study (through the covariance blocks, se_scale = 1 / sqrt(multiplier)), in the two vote-choice cells with the
# largest and smallest number of studies, at tau = 0 and the published tau; 500 simulations, no profile intervals.
# K runs from half to double the cell's studies (four times as many is an hour of computation per cell for little
# gain). Writes output/meta_diagnosands.csv, output/meta_tau_coverage.csv, and output/meta_variations.csv.
# `smoke <- TRUE` runs a few simulations on two cells and writes nothing. HEWITT_STAGE (models, coverage,
# variations, or both) runs one part, so the parts can run side by side. Each cell's diagnosands are written to
# output/cells/<stage>/ as the cell finishes, with a timestamped line, so a long run shows its pace and a killed run
# keeps what it finished; every output carries a `sims` column.

smoke <- identical(Sys.getenv("HEWITT_SMOKE"), "1")
stage <- Sys.getenv("HEWITT_STAGE", "both")
source("studies/hewitt_etal_2024_study_family/meta_design.R")

library(future)
plan(multisession, workers = 4)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/hewitt_etal_2024_study_family/output"

save_cell <- function(diagnosands, stage, cell) {
  if (!smoke) {
    cell_dir <- file.path(output_dir, "cells", stage)
    dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
    write_csv(diagnosands, file.path(cell_dir, str_c(str_replace_all(cell, "[^A-Za-z0-9]+", "_"), ".csv")))
  }
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {stage}: {cell} done"))
  diagnosands
}

check <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE) |>
  filter(!str_starts(cell, "votechoice_dichotomized"))
if (smoke) check <- check[c(3, 6), ]

# Models ----
if (stage %in% c("both", "models")) {
meta_diagnosands <-
  pmap(check, \(cell, published_mu, published_tau, ...) {
    designs <- redesign(meta_design, cell = cell, mu = c(0, published_mu), tau = c(0, published_tau, 2 * published_tau), profile_tau = FALSE)
    sims <- if (smoke) 4 else 2000
    diagnose_design(designs, sims = sims)$diagnosands_df |>
      mutate(published_mu = published_mu, published_tau = published_tau, tau_multiple = tau / published_tau, mu_multiple = mu / published_mu, sims = sims) |>
      save_cell("models", cell)
  }) |>
  list_rbind() |>
  select(cell, mu, tau, published_mu, published_tau, mu_multiple, tau_multiple, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
print(meta_diagnosands, n = Inf)
if (smoke) quit(save = "no")
write_csv(meta_diagnosands, file.path(output_dir, "meta_diagnosands.csv"))
}

if (stage %in% c("both", "coverage")) {
# Coverage of tau: the profile-likelihood intervals, the slow step, at mu = the published value ----
# 500 simulations per model; the multilevel model's and DL's intervals for tau.
meta_tau_coverage <-
  check |>
  pmap(\(cell, published_mu, published_tau, ...) {
    designs <- redesign(meta_design, cell = cell, mu = published_mu, tau = c(0, published_tau, 2 * published_tau), profile_tau = TRUE)
    sims <- if (smoke) 4 else 500
    diagnose_design(designs, sims = sims)$diagnosands_df |>
      mutate(published_tau = published_tau, tau_multiple = tau / published_tau, sims = sims) |>
      save_cell("coverage", cell)
  }) |>
  list_rbind() |>
  filter(inquiry == "tau", estimator %in% c("Multilevel REML", "DL, SEs only")) |>
  select(cell, mu, tau, published_tau, tau_multiple, estimator, mean_estimate, power, coverage, sims)
if (!smoke) write_csv(meta_tau_coverage, file.path(output_dir, "meta_tau_coverage.csv"))
}

# Variations: K studies and respondents per study ----
if (stage %in% c("both", "variations") && !smoke) {
n_multipliers <- c(0.5, 1, 2, 4)
meta_variations <-
  check |>
  filter(cell %in% c("votechoice | 2020 Presidential", "votechoice | 2018")) |>
  pmap(\(cell, published_mu, published_tau, k_studies, ...) {
    designs <- redesign(meta_design, cell = cell, mu = published_mu, tau = c(0, published_tau), profile_tau = FALSE,
      k_studies = round(k_studies * c(0.5, 1, 2)), se_scale = 1 / sqrt(n_multipliers))
    diagnose_design(designs, sims = 500)$diagnosands_df |>
      mutate(n_multiplier = round(1 / se_scale^2, 2), k_multiple = k_studies / !!k_studies, published_tau = published_tau, sims = 500) |>
      save_cell("variations", cell)
  }) |>
  list_rbind() |>
  select(cell, mu, tau, published_tau, k_studies, k_multiple, n_multiplier, estimator, inquiry, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(meta_variations, file.path(output_dir, "meta_variations.csv"))
}
