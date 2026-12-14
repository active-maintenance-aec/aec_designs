# Coppock et al. (2026): diagnosis of the meta-analysis design ----
# Run from the repository root. The cell parameters (published mu and tau, the intraclass share of the nested model,
# the correlation of estimates with SEs) are read from output/real_data_check.csv. Four cells carry the figures and the
# full grid: in-party against out-party (K = 79 estimates, tau 0.081), young against middle-aged (133, 0.027), college
# degree against none (55, 0.057), and military against professional (14, 0.018; the estimates and SEs correlate at
# 0.63). The other 22 cells get a reduced grid. A model is a row of `model_grid()`: mu (the null 0.5, or the published
# mean) crossed with tau (0, published, twice published) and icc (0, the paper's model, or the nested model's
# estimate, 0.5 where the estimate is 0) in the figure cells; then, at the published tau, the selection model (relative
# probability 0.5 that a non-significant estimate enters), the error-correlation model (0.5 within a paper), and,
# where |cor(estimate, SE)| > 0.3, the model in which the true effect varies with the SE at the fitted slope.
# 1,000 simulations a model in the figure cells and 300 in the others (the nested fit takes about 130 ms). Each cell
# is written to output/cells/ as it finishes. STAGE = smoke runs three simulations of a few models in two cells and
# writes nothing; STAGE = figure or table runs one part. CONJOINT_ONLY = selection reruns only the selection models and replaces
# their rows in the cell files (the rule was corrected on 2026-12-11 to select papers, not estimates, and the first run's
# selection rows used the estimate-level rule). Every output carries a `sims` column.

stage <- Sys.getenv("CONJOINT_STAGE", "smoke")
only_selection <- identical(Sys.getenv("CONJOINT_ONLY"), "selection")
source("studies/coppock_etal_2026_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/coppock_etal_2026_study_meta/output"
dir.create(file.path(output_dir, "cells"), showWarnings = FALSE)

check <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE)
figure_cells <- c("inparty_vs_outparty", "young_vs_middle", "ba_vs_no_ba", "military_vs_prof")

diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand), mean_estimate = mean(estimate, na.rm = TRUE), bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE), rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
  power = mean(p.value <= 0.05, na.rm = TRUE), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  mean_se = mean(std.error, na.rm = TRUE), failed = mean(is.na(estimate)), bootstrap_sims = FALSE)

# The models of one cell ----
model_grid <- function(row, full) {
  mus <- c(null = 0.5, published = row$published_mu)
  icc_used <- row$icc_used
  base <-
    if (full) {
      bind_rows(
        tibble(model = "independent, tau 0", tau_multiple = 0, icc = 0),
        expand_grid(model = c("independent", "nested"), tau_multiple = c(1, 2)) |> mutate(icc = if_else(model == "nested", icc_used, 0)))
    } else {
      tibble(model = c("independent", "nested"), tau_multiple = 1, icc = c(0, icc_used))
    }
  stress <-
    bind_rows(
      expand_grid(model = "selection", icc = if (full) c(0, icc_used) else 0) |> mutate(selection = 0.5),
      expand_grid(model = "error correlation", icc = if (full) c(0, icc_used) else 0) |> mutate(error_cor = 0.5)) |>
    mutate(tau_multiple = 1)
  grid <- bind_rows(base, stress) |>
    mutate(selection = coalesce(selection, 1), error_cor = coalesce(error_cor, 0), se_slope = 0)
  grid <- grid |> mutate(model = if_else(model %in% c("selection", "error correlation") & icc > 0, str_c(model, ", nested"), model))
  grid <- expand_grid(mu_name = names(mus), grid) |> mutate(mu = mus[mu_name], tau = tau_multiple * row$published_tau)
  if (abs(row$cor_estimate_se) > 0.3) {
    slope <- grid |> filter(model %in% c("independent", "nested"), tau_multiple == 1, mu_name == "published") |> mutate(se_slope = row$se_slope_fitted, model = str_c(model, ", effects vary with SE"))
    grid <- bind_rows(grid, slope)
  }
  grid |> mutate(model = if_else(model == "independent, tau 0", "independent", model), tau_label = if_else(tau_multiple == 0, "0", as.character(tau_multiple)))
}

diagnose_cell <- function(row, sims, full) {
  grid <- model_grid(row, full)
  if (only_selection) grid <- grid |> filter(str_starts(model, "selection"))
  if (stage == "smoke") grid <- grid |> filter(mu_name == "published", model %in% c("independent", "nested", "selection", "error correlation"), tau_multiple == 1) |> distinct(model, .keep_all = TRUE)
  out <-
    grid |>
    pmap(\(mu, tau, icc, error_cor, selection, se_slope, ...) {
      design <- redesign(meta_design, cell = row$cell, mu = mu, tau = tau, icc = icc, error_cor = error_cor, selection = selection, se_slope = se_slope)
      diagnose_design(design, sims = sims, diagnosands = diagnosands)$diagnosands_df
    }) |>
    list_rbind(names_to = NULL)
  # diagnose_design returns one block of rows per model, in the order of the grid
  rows_per_model <- nrow(out) / nrow(grid)
  result <-
    grid |>
    slice(rep(seq_len(n()), each = rows_per_model)) |>
    bind_cols(out |> select(-any_of(c("mu", "tau", "icc", "error_cor", "selection", "se_slope", "cell", "k", "se_scale")))) |>
    mutate(cell = row$cell, published_mu = row$published_mu, published_tau = row$published_tau, icc_used = row$icc_used, sims = sims, full_grid = full)
  path <- file.path(output_dir, "cells", str_c("diagnosis_", row$cell, ".csv"))
  if (only_selection) {
    # The selection rule was corrected to act on the paper (2026-12-11): replace the selection rows, keep every other row
    result <- bind_rows(read_csv(path, show_col_types = FALSE) |> mutate(tau_label = as.character(tau_label)) |> filter(!str_starts(model, "selection")), result |> mutate(tau_label = as.character(tau_label)))
  }
  if (stage != "smoke") write_csv(result, path)
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {row$cell} done ({nrow(grid)} models, {sims} sims)"))
  result
}

if (stage == "smoke") {
  smoke <- check |> filter(cell %in% c("inparty_vs_outparty", "military_vs_prof")) |> pmap(\(...) diagnose_cell(tibble(...), 3, TRUE)) |> list_rbind()
  print(smoke |> select(cell, model, mu_name, tau_label, estimator, inquiry, mean_estimand, mean_estimate, power, coverage, failed, sims), n = Inf)
  print(table(smoke$estimator))
  quit(save = "no")
}
if (stage == "figure") {
  check |> filter(cell %in% figure_cells) |> arrange(match(cell, figure_cells)) |> pmap(\(...) diagnose_cell(tibble(...), 1000, TRUE))
}
if (stage == "table") {
  check |> filter(!cell %in% figure_cells) |> arrange(order) |> pmap(\(...) diagnose_cell(tibble(...), 300, FALSE))
}

# The page reads one committed file: output/cells/ is gitignored, so bind the 26 cell diagnoses after any run
# (CONJOINT_STAGE = bind does only this step)
if (stage != "smoke") {
  list.files(file.path(output_dir, "cells"), pattern = "^diagnosis_", full.names = TRUE) |>
    map(\(f) read_csv(f, show_col_types = FALSE, col_types = cols(tau_label = col_character()))) |>
    list_rbind() |>
    write_csv(file.path(output_dir, "meta_diagnosands.csv"))
}
