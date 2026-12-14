# Green et al. (2016), Experiment 4: diagnosis with the randomization tests as primary ----
# Run from the repository root. Real data: the three randomization tests over all 10,000 columns;
# the joint F must reproduce the maintained reproduction's p exactly and each term's statistic must be
# the published IPW covariates coefficient; the seeded failure (weights held at the observed
# assignment's) is written beside them and must move the joint p. Diagnosis: ri_design.R (the HC2
# estimators and the randomization tests on the same draws) under all 11 models at 500 simulations,
# and the sharp null again at 2,000 for size. Writes output/ri_real_data_check.csv and
# output/ri_diagnosands.csv (the columns of diagnosands.csv; the sharp-null rows are the 2,000-simulation run).

source("studies/green_etal_2016_study_4/data.R")
source("studies/green_etal_2016_study_4/ri_test.R")

library(future)
plan(multisession, workers = 2)

source("studies/green_etal_2016_study_4/schedules.R")

# Real data ----
all_columns <- seq_len(ncol(z_matrix))
ri_real <- ri_terms_test(dat, z_matrix, adjacency, all_columns)
seeded <- ri_terms_test(dat, z_matrix, adjacency, all_columns, recompute_weights = FALSE)
published_p <-
  read_csv("~/git_projects/active_maintenance/green_etal_2016/maintained/output/ri_all_experiments.csv", show_col_types = FALSE) |>
  filter(experiment == "Experiment 4", outcome == "share") |>
  pull(p_value)
published_b <-
  read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE) |>
  filter(estimator == "IPW covariates")
published_b <- set_names(published_b$published_estimate, published_b$term)
ri_real_data_check <-
  tibble(
    f_observed = ri_real[["f_observed"]], declared_p = ri_real[["p_value"]], published_p = published_p,
    b_treated = ri_real[["b_treated"]], p_treated = ri_real[["p_treated"]],
    b_adjacent = ri_real[["b_adjacent"]], p_adjacent = ri_real[["p_adjacent"]],
    seeded_p = seeded[["p_value"]], seeded_p_treated = seeded[["p_treated"]], seeded_p_adjacent = seeded[["p_adjacent"]]
  ) |>
  mutate(reproduces = abs(declared_p - published_p) < 1e-12 &
    abs(b_treated - published_b[["armTreated"]]) < 1e-8 & abs(b_adjacent - published_b[["armAdjacent"]]) < 1e-8,
    seeded_moves = seeded_p != declared_p)
write_csv(ri_real_data_check, file.path(output_dir, "ri_real_data_check.csv"))
print(ri_real_data_check, width = Inf)
stopifnot(ri_real_data_check$reproduces, ri_real_data_check$seeded_moves)

# Diagnosis ----
set.seed(343)
ri_diagnose_design <- "studies/green_etal_2016_study_4/ri_design.R"
sims <- as.numeric(Sys.getenv("GREEN4_RI_SIMS", "500"))
size_sims <- as.numeric(Sys.getenv("GREEN4_RI_SIZE_SIMS", "2000"))
diagnosand_columns <- c("design", "inquiry", "estimator", "outcome", "term", "n_sims", "mean_estimand", "mean_estimate", "bias", "sd_estimate", "rmse", "power", "coverage")
tidy_diagnosands <- function(diagnosis) {
  as_tibble(diagnosis$diagnosands_df) |>
    select(-design) |>
    rename(design = model) |>
    bind_rows(tibble(outcome = character())) |>
    select(all_of(diagnosand_columns))
}
ri_models <- tidy_diagnosands(diagnose_each(ri_diagnose_design, discard_at(schedules, "Sharp null"), sims, output_dir))
ri_size <- tidy_diagnosands(diagnose_each(ri_diagnose_design, schedules["Sharp null"], size_sims, output_dir))
ri_diagnosands <-
  ri_models |>
  bind_rows(ri_size) |>
  arrange(match(design, names(schedules)), inquiry, estimator)
write_csv(ri_diagnosands, file.path(output_dir, "ri_diagnosands.csv"))
print(filter(ri_diagnosands, str_detect(estimator, "^RI")), n = Inf, width = Inf)
