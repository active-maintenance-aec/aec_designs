# Blair, Coppock, and Moor (2020): diagnosis of the meta-analysis design ----
# Run from the repository root. In each of the ten cells the models cross mu (0 and the published posterior mean) with
# tau (0, the published posterior mean, and twice it) and icc (0, the paper's model of independent effects, and the
# cell's estimated paper-level share of tau^2, or 0.5 where that estimate is below 0.01; tau = 0 is run once), then add,
# at the published tau and at icc = 0 and the cell's icc, the ex ante selection model (selection acts on the paper: a paper is
# accepted with probability equal to the mean of its estimates' entry probabilities, 1 for a significant estimate and 0.5 for
# one that is not, and a rejected paper is redrawn whole; corrected 2026-12-11, the first run redrew single estimates), the error-correlation model (sampling errors of one paper's
# experiments correlated at 0.5, at icc = 0 and at the cell's icc), and, in the three cells whose estimates correlate with
# their SEs by more than 0.3 in absolute value, a model in which the true effect varies with the SE at the fitted slope.
# 1,000 simulations each (every model fits the nested multilevel model with CR2 standard errors, the slowest estimator).
# Writes each model's diagnosands to output/cells/ as it finishes and a rerun reads what it finds there (delete the
# folder after any change to the design), then output/meta_diagnosands.csv. `BCM_SMOKE=1` runs 4 simulations of a few
# models in two cells and writes nothing; it prints the count of estimator labels returned. Every output has a `sims` column.

smoke <- identical(Sys.getenv("BCM_SMOKE"), "1")
source("studies/blair_coppock_moor_2020_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/blair_coppock_moor_2020_study_meta/output"
sims <- if (smoke) 4 else 1000

published <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE) |> select(cell, published_mu, published_tau)
nested <- read_csv(file.path(output_dir, "nested_icc.csv"), show_col_types = FALSE) |> select(cell, icc_used, icc_hypothesized)
corpus <- read_csv(file.path(output_dir, "corpus_summary.csv"), show_col_types = FALSE) |> select(cell, cor_estimate_se)
slopes <- estimates |> summarize(se_slope_fitted = coef(lm(estimate ~ se))[[2]], .by = cell)
cells <- published |> left_join(nested, by = "cell") |> left_join(corpus, by = "cell") |> left_join(slopes, by = "cell")
write_csv(cells, file.path(output_dir, "meta_cells.csv"))

diagnosands <-
  declare_diagnosands(
    mean_estimand = mean(estimand), mean_estimate = mean(estimate, na.rm = TRUE), bias = mean(estimate - estimand, na.rm = TRUE),
    sd_estimate = sd(estimate, na.rm = TRUE), rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
    mean_se = mean(std.error, na.rm = TRUE), power = mean(p.value <= 0.05, na.rm = TRUE),
    coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
    na_share = mean(is.na(estimate)), returned = n(), bootstrap_sims = FALSE)

# The model table of one cell ----
model_table <- function(cell, published_mu, published_tau, icc_used, cor_estimate_se, se_slope_fitted, ...) {
  bind_rows(
    tibble(mu = c(0, published_mu), tau = 0, icc = 0, error_cor = 0, selection = 1, se_slope = 0, block = "grid"),
    expand_grid(mu = c(0, published_mu), tau = c(1, 2) * published_tau, icc = c(0, icc_used), error_cor = 0, selection = 1, se_slope = 0, block = "grid"),
    tibble(mu = c(0, published_mu), tau = published_tau, icc = 0, error_cor = 0, selection = 0.5, se_slope = 0, block = "selection"),
    expand_grid(mu = c(0, published_mu), tau = published_tau, icc = c(0, icc_used), error_cor = 0.5, selection = 1, se_slope = 0, block = "error correlation"),
    if (abs(cor_estimate_se) > 0.3) tibble(mu = published_mu, tau = published_tau, icc = 0, error_cor = 0, selection = 1, se_slope = se_slope_fitted, block = "effect varies with SE"),
    tibble(mu = c(0, published_mu), tau = published_tau, icc = icc_used, error_cor = 0, selection = 0.5, se_slope = 0, block = "selection")) |>
    mutate(cell = cell, published_mu = published_mu, published_tau = published_tau, tau_multiple = tau / published_tau)
}

run_cell <- function(cell_row) {
  models <- pmap(cell_row, model_table) |> list_rbind()
  if (smoke) models <- models |> filter(block == "grid" & icc > 0 & mu != 0 | block == "selection" & mu == 0)
  cell_dir <- file.path(output_dir, "cells", str_replace_all(models$cell[[1]], "[^A-Za-z0-9]+", "_"))
  if (!smoke) dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
  map(seq_len(nrow(models)), \(i) {
    m <- models[i, ]
    path <- file.path(cell_dir, str_c(str_pad(i, 2, pad = "0"), ".csv"))
    if (!smoke && file.exists(path)) return(read_csv(path, show_col_types = FALSE))
    design <- redesign(meta_design, cell = m$cell, mu = m$mu, tau = m$tau, icc = m$icc, error_cor = m$error_cor, selection = m$selection, se_slope = m$se_slope)
    out <-
      diagnose_design(design, sims = sims, diagnosands = diagnosands)$diagnosands_df |>
      as_tibble() |>
      select(any_of(c("estimator", "inquiry")), mean_estimand:returned) |>
      bind_cols(m |> select(cell, block, mu, tau, icc, error_cor, selection, se_slope, published_mu, published_tau, tau_multiple)) |>
      mutate(mu_multiple = if_else(published_mu == 0, NA_real_, mu / published_mu), sims = sims)
    if (!smoke) write_csv(out, path)
    message(format(Sys.time(), "%H:%M:%S"), " ", m$cell, ": model ", i, " of ", nrow(models), " done")
    out
  }) |>
    list_rbind()
}

cell_order <- cells |> arrange(cell) |> pull(cell)
if (smoke) cell_order <- c("Sexual orientation, overreporting", "Vote buying, underreporting")
meta_diagnosands <- map(cell_order, \(cell_name) run_cell(cells |> filter(cell == cell_name))) |> list_rbind()
if (smoke) {
  print(meta_diagnosands |> count(cell, estimator))
  print(meta_diagnosands |> filter(inquiry == "mu") |> select(cell, estimator, mu, icc, bias, power, coverage, na_share, returned), n = Inf)
  quit(save = "no")
}
write_csv(meta_diagnosands, file.path(output_dir, "meta_diagnosands.csv"))
