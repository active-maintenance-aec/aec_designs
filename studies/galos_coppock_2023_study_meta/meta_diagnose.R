# Galos and Coppock (2023): diagnosis of the meta-regression design ----
# Run from the repository root. Three cells (field, survey, ethnicity). In each, the published estimator is
# diagnosed under models that cross the slope b (0, with the mean effect at the average fraction female held at its
# published value, and the published slope) with tau (0, the published value, and twice it) and icc (0, the published
# model, and the nested share: estimated from the cell's own data with rma.mv, or 0.5 where that estimate is zero),
# then add, at the published tau and the nested icc, a selection model (relative probability 0.5 for estimates not
# significant at 0.05) and an error-correlation model (0.5 within study). The survey cell adds a funnel model (true
# effect rising with the published SE at the fitted slope; the real estimates and SEs correlate at 0.52 there).
# The ethnicity cell crosses (b, gap) in {(0, 0), (published, published), (published, 0)}: the null on both, the
# published world, and a common slope. Stages (GC_STAGE): gate (field, b = 0 and published, tau published, icc 0, no
# selection: 1,000 simulations), models (the rest, GC_SIMS simulations each, default 400). Each model's diagnosands
# are written to output/cells/models/ as it finishes with a timestamped line; every output carries a `sims` column.
# `GC_SMOKE=1` runs 4 simulations on three models and writes nothing; it prints the estimator labels returned.
# Writes output/meta_diagnosands.csv. Two workers, as the fan-out brief requires.

smoke <- identical(Sys.getenv("GC_SMOKE"), "1")
stage <- Sys.getenv("GC_STAGE", "all")
models_sims <- as.integer(Sys.getenv("GC_SIMS", "400"))
source("studies/galos_coppock_2023_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/galos_coppock_2023_study_meta/output"

save_cell <- function(diagnosands, stage, name) {
  if (!smoke) {
    cell_dir <- file.path(output_dir, "cells", stage)
    dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
    write_csv(diagnosands, file.path(cell_dir, str_c(str_replace_all(name, "[^A-Za-z0-9]+", "_"), ".csv")))
  }
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {stage}: {name} done"))
  diagnosands
}

# Diagnosands: the defaults plus the share of simulations in which the estimator returned nothing ----
gradient_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand), mean_estimate = mean(estimate, na.rm = TRUE), bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE), rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), mean_se = mean(std.error, na.rm = TRUE),
  power = mean(p.value <= 0.05, na.rm = TRUE), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  failed = mean(is.na(estimate)))

parameters <- read_csv(file.path(output_dir, "parameters.csv"), show_col_types = FALSE)

# A model's parameters: the mean effect at the average fraction female is held at its published value ----
# `b` and `gap` are the slopes; `a` (and `shift` in the ethnicity cell) move to keep each group's effect at the average
# fraction female where it was published.
model_row <- function(p, b, gap = p$gap, tau, icc, selection = 1, error_cor = 0, funnel = 0, label) {
  a <- p$a + p$b * p$x_mean - b * p$x_mean
  majority_mean <- p$a + p$shift + (p$b + p$gap) * p$x_mean
  shift <- if (p$cell == "ethnicity") majority_mean - a - (b + gap) * p$x_mean else 0
  tibble(cell = p$cell, label, a, b, shift, gap = if (p$cell == "ethnicity") gap else 0, tau, icc, selection, error_cor, funnel)
}
icc_nested <- function(p) if (p$icc_estimated > 0.02) p$icc_estimated else 0.5
model_grid <- function(p) {
  icc_n <- icc_nested(p)
  slopes <- if (p$cell == "ethnicity") list(c(0, 0), c(p$b, p$gap), c(p$b, 0)) else list(c(0, 0), c(p$b, 0))
  map(slopes, \(s) {
    # twice the published tau is run at the null slope only (and tau = 0 in the field and survey cells at the null)
    taus <- if (p$cell == "ethnicity") p$tau else if (s[1] == 0) c(0, p$tau, 2 * p$tau) else p$tau
    bind_rows(
      map(taus, \(t) {
        iccs <- if (t == 0) 0 else c(0, icc_n)
        map(iccs, \(i) model_row(p, s[1], s[2], t, i, label = "grid")) |> list_rbind()
      }) |> list_rbind(),
      if (!(p$cell == "ethnicity" && s[2] == 0 && s[1] != 0)) bind_rows(
        model_row(p, s[1], s[2], p$tau, icc_n, selection = 0.5, label = "selection"),
        model_row(p, s[1], s[2], p$tau, icc_n, error_cor = 0.5, label = "error correlation"),
        if (p$cell == "survey") model_row(p, s[1], s[2], p$tau, icc_n, funnel = p$funnel_slope, label = "funnel")))
  }) |>
    list_rbind() |>
    mutate(icc_source = if_else(icc == 0, "published model", if_else(p$icc_estimated > 0.02, "estimated from the cell's data", "hypothesized")))
}

diagnose_models <- function(models, sims, stage) {
  models |>
    mutate(model_id = row_number()) |>
    pmap(\(model_id, cell, label, a, b, shift, gap, tau, icc, selection, error_cor, funnel, icc_source) {
      design <- redesign(meta_design, cell = cell, a = a, b = b, shift = shift, gap = gap, tau = tau, icc = icc, selection = selection, error_cor = error_cor, funnel = funnel)
      diagnose_design(design, sims = sims, diagnosands = gradient_diagnosands)$diagnosands_df |>
        filter(!is.na(estimator)) |>
        mutate(cell = cell, model = label, a = a, b = b, shift = shift, gap = gap, tau = tau, icc = icc, icc_source = icc_source, selection = selection, error_cor = error_cor, funnel = funnel, sims = sims) |>
        save_cell(stage, str_c(cell, "_", model_id, "_", label, "_b", round(b, 2), "_g", round(gap, 2), "_tau", round(tau, 2), "_icc", round(icc, 2)))
    }) |>
    list_rbind()
}

if (smoke) {
  p <- parameters |> filter(cell == "field")
  models <- model_grid(p)[c(1, 5, 12), ]
  smoke_out <- diagnose_models(models, 4, "smoke")
  print(smoke_out |> count(cell, model, estimator))
  print(smoke_out |> filter(inquiry == "slope") |> select(model, estimator, mean_estimate, power, failed, sims), n = Inf)
  quit(save = "no")
}

# Gate: size and coverage under the estimator's own model ----
if (stage %in% c("all", "gate")) {
  p <- parameters |> filter(cell == "field")
  gate <- model_grid(p) |> filter(label == "grid", tau == p$tau, icc == 0)
  gate_out <- diagnose_models(gate, 500, "gate")
  write_csv(gate_out, file.path(output_dir, "gate_diagnosands.csv"))
}

# Models ----
if (stage %in% c("all", "models")) {
  meta_diagnosands <-
    parameters |>
    arrange(match(cell, c("field", "survey", "ethnicity"))) |>
    split(~cell) |>
    map(\(p) diagnose_models(model_grid(p), if (p$cell == "ethnicity") round(models_sims * 0.75) else models_sims, "models")) |>
    list_rbind()
  write_csv(meta_diagnosands, file.path(output_dir, "meta_diagnosands.csv"))
}

# Selection models, rerun under the study-level rule ----
# The first run redrew a rejected estimate and kept its study's shared effect; selection acts on the study (see
# draw_estimates). This stage reruns only the selection models (stage = "selection"), writes output/cells/selection/ and
# output/selection_diagnosands.csv, and replaces the `selection` rows of meta_diagnosands.csv, leaving every other row as run.
if (stage == "selection") {
  sel <-
    parameters |>
    arrange(match(cell, c("field", "survey", "ethnicity"))) |>
    split(~cell) |>
    map(\(p) diagnose_models(model_grid(p) |> filter(label == "selection"), if (p$cell == "ethnicity") round(models_sims * 0.75) else models_sims, "selection")) |>
    list_rbind()
  write_csv(sel, file.path(output_dir, "selection_diagnosands.csv"))
  old <- read_csv(file.path(output_dir, "meta_diagnosands.csv"), show_col_types = FALSE)
  write_csv(old |> filter(model != "selection") |> bind_rows(sel) |> arrange(match(cell, c("field", "survey", "ethnicity"))), file.path(output_dir, "meta_diagnosands_merged.csv"))
}
