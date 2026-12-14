# Coppock et al. (2026), the conjoint meta-analysis: the published estimates the design draws around ----
# Reads (never writes) the locked meta_conjoint project's estimate files and copies the rows this study uses into
# output/. A row is one estimate of one matchup's average feature choice probability (AFCP) in one study, as the
# paper pools it: ate_ estimands with a usable standard error, in the 26 matchups of the paper's Table 1 with a pooled estimate ("Younger vs Older" is labelled but has no estimates) (income
# matchups are not in Table 1, and women versus men is not declared here because, with two profiles and a
# fifty-fifty attribute, it is the Schwarz and Coppock average effect plus 0.5, declared on that paper's page).
# Also copies the published pooled values (effect_estimates_meta.rds) and the matchup labels. Run from the repository root.

library(tidyverse)

project <- "~/Dropbox/meta_conjoint"
output_dir <- "studies/coppock_etal_2026_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

estimates <- read_rds(file.path(project, "estimates/effect_estimates.rds"))
published <- read_rds(file.path(project, "estimates/effect_estimates_meta.rds"))
labels <- readxl::read_excel(file.path(project, "meta_data/matchup_labels.xlsx"))

excluded <- c("w_vs_m", "low_vs_middle", "low_vs_upper", "low_vs_highest", "middle_vs_upper", "middle_vs_highest", "upper_vs_highest")
cells <-
  labels |>
  filter(bucket != "Income", !matchup %in% excluded) |>
  transmute(cell = matchup, estimand = str_c("ate_", matchup), label, group, bucket, order) |>
  filter(estimand %in% published$estimand)
stopifnot(nrow(cells) == 26)

# The estimates as the paper's pooling sees them: the same filter as get_treatment_effects.R (usable SE) ----
rows <-
  estimates |>
  filter(estimand %in% cells$estimand, !is.na(estimate), !is.na(std.error), !is.nan(std.error), std.error > 0) |>
  left_join(cells, by = "estimand") |>
  transmute(
    cell, estimand, label, bucket, paper = bibtexkey, study_id, policy_included, estimate, se = std.error, n_resp, n_tasks,
    study_country, study_year, se_agresti_coull)
stopifnot(!anyNA(rows$paper))

write_csv(rows, file.path(output_dir, "conjoint_estimates.csv"))
write_csv(cells, file.path(output_dir, "cells.csv"))
write_csv(published |> filter(estimand %in% cells$estimand) |> left_join(cells, by = "estimand"), file.path(output_dir, "published_pooled.csv"))
print(rows |> summarize(estimates = n(), studies = n_distinct(study_id), papers = n_distinct(paper), .by = cell), n = Inf)
