# Hewitt et al. (2024), a family of 146 Swayable experiments: the published advertisement-level estimates ----
# Reads the maintained reproduction's fitted per-study regressions (estimate_ates.R: each study's outcome on
# content_id and the study's covariates, HC2, or CR2 clustered on the assignment cluster in 2018) and keeps
# what the meta-analysis design needs: one row per advertisement with its estimate and SE, and each study's
# covariance block among its advertisements' estimates (they share a placebo group, so the estimates are
# correlated). The paper's meta-analysis is run separately in three contexts (2018, 2020 downballot, 2020
# presidential) for each outcome; a "cell" is an outcome by context. Run from the repository root.

library(tidyverse)
library(estimatr)

repro <- "~/git_projects/active_maintenance/hewitt_etal_2024"
output_dir <- "studies/hewitt_etal_2024_study_family/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

studies <- read_rds(file.path(repro, "original_extracted/replication_archive/output/processed_data/studies.RDS")) |> select(study_id, dataset)
fits <- read_rds(file.path(repro, "maintained/clean_data/ate_fits.rds"))

# One list element per outcome-by-context cell: the ads and the study blocks ----
cells <-
  imap(fits, \(outcome_fits, outcome) {
    imap(outcome_fits, \(fit, study_id) {
      rows <- str_starts(rownames(vcov(fit)), "content_id")
      v <- vcov(fit)[rows, rows, drop = FALSE]
      v <- (v + t(v)) / 2
      ids <- str_remove(rownames(v), "^content_id")
      list(
        ads = tibble(study_id = study_id, content_id = ids, estimate = fit$coefficients[rows], std.error = sqrt(diag(v)), n_obs = as.integer(fit$n_obs[ids])),
        v = v)
    })
  })

ads <-
  imap(cells, \(outcome_cells, outcome) map(outcome_cells, "ads") |> list_rbind() |> mutate(outcome = outcome)) |>
  list_rbind() |>
  left_join(studies, by = "study_id") |>
  mutate(cell = str_c(outcome, " | ", dataset))
stopifnot(!anyNA(ads$dataset))

# Block lists by cell, ordered as the ads are ----
blocks <-
  ads |>
  distinct(cell, outcome, dataset, study_id) |>
  mutate(v = pmap(list(outcome, study_id), \(o, s) cells[[o]][[s]]$v))
stopifnot(identical(
  blocks |> mutate(n = map_int(v, nrow)) |> summarize(n = sum(n), .by = cell) |> arrange(cell) |> pull(n),
  ads |> count(cell) |> arrange(cell) |> pull(n)))
# The block order must follow the ad order within each cell
ads <- ads |> arrange(cell, match(study_id, unique(study_id)))
write_csv(ads, file.path(output_dir, "ad_estimates.csv"))
write_rds(blocks |> select(cell, study_id, v), file.path(output_dir, "study_vcov_blocks.rds"))

print(ads |> summarize(studies = n_distinct(study_id), ads = n(), min_n = min(n_obs), median_n = median(n_obs), max_n = max(n_obs), median_se = median(std.error), .by = cell))
