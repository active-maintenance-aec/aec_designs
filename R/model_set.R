# Diagnosing a model set and checking it against the saved outputs ----
# model_set(), model_table(), on_answered(), check_support(), and check_fidelity() moved to
# DeclareDesignTools on 2026-12-07; studies get them from library(DeclareDesignTools). What stays
# here reads or writes this project's output layout (output/<study>/*.csv).

# Diagnose every schedule and write the outputs the site reads ----
# `designs` is redesign(design, model = names(schedules)); the diagnosands' `model`
# column carries each schedule's name, which becomes `design` to match models.csv. When the
# schedules are large, pass `design_file` (and `designs = NULL`) instead: see diagnose_each().
# Writes diagnosis.rds and four CSVs: models, diagnosands, estimate quantiles over the
# simulations (both with the number of simulations as `sims`), and the potential outcomes (columns matching `po_pattern`) of an evenly
# spaced sample of units under every model. The sample uses no random draws.
diagnose_model_set <- function(designs, schedules, models, output_dir, sims, po_pattern, n_units = 400, design_file = NULL) {
  write_csv(models, file.path(output_dir, "models.csv"))
  diagnosis <- if (is.null(design_file)) {
    diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)
  } else {
    diagnose_each(design_file, schedules, sims, output_dir)
  }
  write_rds(diagnosis, file.path(output_dir, "diagnosis.rds"))

  diagnosands <-
    as_tibble(diagnosis$diagnosands_df) |>
    mutate(design = model, sims = .env$sims) |>
    select(-model)
  # A smoke run diagnoses a subset of the schedules against the full models table.
  stopifnot(all(diagnosands$design %in% models$design))
  write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))

  estimate_quantiles <-
    as_tibble(diagnosis$simulations_df) |>
    mutate(design = model) |>
    summarize(
      estimand = mean(estimand), mean_estimate = mean(estimate),
      q025 = quantile(estimate, 0.025, na.rm = TRUE), q975 = quantile(estimate, 0.975, na.rm = TRUE),
      .by = c(design, inquiry, estimator)
    ) |>
    mutate(sims = .env$sims)
  write_csv(estimate_quantiles, file.path(output_dir, "estimate_quantiles.csv"))

  rows <- unique(round(seq(1, nrow(schedules[[1]]), length.out = n_units)))
  potential_outcomes <-
    imap(schedules, \(schedule, name) {
      schedule[rows, ] |>
        select(matches(po_pattern)) |>
        mutate(design = name, unit = rows)
    }) |>
    list_rbind() |>
    pivot_longer(-c(design, unit), names_to = "column", values_to = "value")
  write_csv(potential_outcomes, file.path(output_dir, "potential_outcomes.csv"))

  diagnosands
}

# Diagnose one model at a time, with only that model's schedule in scope ----
# redesign() exports every schedule to every worker with every design (Coppock, Green, and
# Porter's 18 schedules of 30,225 rows came to 2.3 GiB against future.globals.maxSize), so each
# model's design is declared afresh from `design_file` in an environment whose `schedules` holds
# that model's schedule alone. Returns the two data frames diagnose_model_set() reads.
#
# With `output_dir`, each model's diagnosis is written to output/cells/ as it finishes, and a rerun
# reads the ones it finds, so an interrupted run resumes. A file is named by the number of
# simulations, the model, and a fingerprint of the text of `design_file` and the schedule: editing
# either one reruns the model. The fingerprint cannot see anything else the design reads (an object
# made in data.R, a sourced helper, a package version), so delete output/cells/ after changing one.
# A resumed run skips the random draws of the models it reads, so the models it does run differ from
# an uninterrupted run by simulation error.
diagnose_each <- function(design_file, schedules, sims, output_dir = NULL) {
  cell_dir <- if (is.null(output_dir)) NULL else file.path(output_dir, "cells")
  if (!is.null(cell_dir)) dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
  design_text <- read_lines(design_file)
  parts <- imap(schedules, \(schedule, m) {
    path <- NULL
    if (!is.null(cell_dir)) {
      path <- file.path(cell_dir, str_c(sims, "_", make.names(m), "_", rlang::hash(list(design_text, schedule)), ".rds"))
      if (file.exists(path)) {
        message(Sys.time(), " ", m, " (read from ", cell_dir, ")")
        return(read_rds(path))
      }
    }
    message(Sys.time(), " ", m)
    scope <- new.env(parent = globalenv())
    scope$schedules <- set_names(list(schedule), m)
    source(design_file, local = scope)
    diagnosis <- diagnose_design(redesign(scope$design, model = m), sims = sims, bootstrap_sims = FALSE)
    if (!is.null(path)) write_rds(diagnosis, path)
    diagnosis
  })
  list(
    diagnosands_df = map(parts, "diagnosands_df") |> list_rbind(),
    simulations_df = map(parts, "simulations_df") |> list_rbind()
  )
}

# Check rebuilt schedules against the saved potential outcomes ----
# diagnose_model_set() saves a sample of units per model; this compares every saved value with
# the rebuilt schedule and returns the row counts and the largest absolute difference. A
# rebuilt model set may replace the saved one without rerunning the diagnosis only when every
# saved row is matched and the difference is at machine precision.
check_schedules <- function(schedules, output_dir, po_pattern) {
  saved <- read_csv(file.path(output_dir, "potential_outcomes.csv"), show_col_types = FALSE)
  rebuilt <-
    imap(schedules, \(s, m) {
      s |>
        mutate(unit = row_number()) |>
        select(unit, matches(po_pattern)) |>
        pivot_longer(-unit, names_to = "column", values_to = "rebuilt") |>
        mutate(design = m)
    }) |>
    list_rbind()
  joined <- inner_join(saved, rebuilt, by = c("design", "unit", "column"))
  # Item nonresponse leaves NA in schedules: compare the NA pattern, then the values where both exist.
  tibble(
    saved = nrow(saved),
    matched = nrow(joined),
    na_mismatch = sum(is.na(joined$value) != is.na(joined$rebuilt)),
    max_difference = max(abs(joined$value - joined$rebuilt), na.rm = TRUE)
  )
}
