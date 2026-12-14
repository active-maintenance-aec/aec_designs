# Galos and Coppock (2023): the published occupation-level estimates, as the meta-regression design needs them ----
# Reads the deposit's analysis-ready estimates through the maintained reproduction's copy of the archive
# (original/replication_archive/data) and keeps, for each cell, one row per estimate with its study, its
# occupation's fraction female, its SE, and the study's country and first year. Three cells: the 298 field
# occupation CATEs of the 57 audit studies (Table 1), the 31 occupation CATEs of the 12 survey experiments
# (Figure S3.3), and the 187 occupation CATEs by applicant ethnicity in 14 studies (Table 2). The estimates are
# in percentage points of callbacks. Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/galos_coppock_2023"
archive <- file.path(repro, "original/replication_archive/data")
output_dir <- "studies/galos_coppock_2023_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

studies <- read_rds(file.path(archive, "studies.rds"))
papers <- read_rds(file.path(archive, "estimated_ates.rds")) |> ungroup() |> distinct(study_id, paper_name)

field <-
  read_rds(file.path(archive, "occupation_cates.rds")) |>
  ungroup() |>
  left_join(studies, by = "study_id") |>
  transmute(cell = "field", study_id, occupation = occupation_observed, x = fraction_female, maj = 0, estimate, se = std.error, country, year = first_year)

survey <-
  read_rds(file.path(archive, "survey_occupation_cates.rds")) |>
  ungroup() |>
  transmute(cell = "survey", study_id, occupation = occupation_observed, x = fraction_female, maj = 0, estimate, se = std.error, country = "survey", year = 0)

ethnicity <-
  read_rds(file.path(archive, "occupation_cates_ethnicity.rds")) |>
  ungroup() |>
  left_join(studies, by = "study_id") |>
  transmute(cell = "ethnicity", study_id, occupation = occupation_observed, x = fraction_female, maj = as.numeric(ethnicity_fct == "Majority"), estimate, se = std.error, country, year = first_year)

estimates <- bind_rows(field, survey, ethnicity)
stopifnot(nrow(field) == 298, n_distinct(field$study_id) == 57, nrow(survey) == 31, n_distinct(survey$study_id) == 12, nrow(ethnicity) == 187, n_distinct(ethnicity$study_id) == 14, !anyNA(estimates))
write_csv(estimates, file.path(output_dir, "estimates.csv"))
write_csv(papers, file.path(output_dir, "study_papers.csv"))
print(estimates |> summarize(estimates = n(), studies = n_distinct(study_id), per_study_median = median(table(study_id)), median_se = median(se), x_p5 = quantile(x, 0.05), x_p95 = quantile(x, 0.95), .by = cell))
print(str_glue("studies per paper: {n_distinct(papers$paper_name)} papers hold {n_distinct(papers$study_id)} field studies"))
