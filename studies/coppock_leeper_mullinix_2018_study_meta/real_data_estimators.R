# Coppock, Leeper, and Mullinix (2018): the declared parameters and every declared estimator applied to the real pairs ----
# Writes parameters.csv (the moment estimates meta_design.R sets its models from, and the mean respondent overlap from
# error_cov.R) and real_data_estimators.csv (each estimator's slope, SE, and CI on the 393 real pairs; Table 1's and
# Table 2's per-unit fits are summarized by their median and range). Run from the repository root.

source("studies/coppock_leeper_mullinix_2018_study_meta/meta_design.R")

set.seed(343)
output_dir <- "studies/coppock_leeper_mullinix_2018_study_meta/output"
real <- pairs

parameters <-
  as_tibble(published_pars) |>
  mutate(
    n_pairs = nrow(pairs), n_studies = n_distinct(pairs$study), median_se_mt = median(pairs$se_mt), median_se_original = median(pairs$se_original),
    true_correlation = moments$cov / sqrt(moments$var_mt * moments$var_original),
    mean_overlap = mean(read_csv(file.path(output_dir, "error_overlap.csv"), show_col_types = FALSE)$overlap))
write_csv(parameters, file.path(output_dir, "parameters.csv"))

real_estimators <-
  bind_rows(
    deming_by(real, "group") |> mutate(estimator = "Deming by subgroup (Table 2, the paper's)"),
    deming_by(real, "study") |> mutate(estimator = "Deming by study (Table 1, the paper's)"),
    ols_by_group(real) |> mutate(estimator = "OLS by subgroup"),
    moment_slope(real, boots = 2000) |> mutate(estimator = "Moments, all pairs, study bootstrap"),
    share_different(real) |> mutate(estimator = "Significant differences in CATEs (the paper's)"))
write_csv(real_estimators, file.path(output_dir, "real_data_estimators.csv"))

print(parameters, width = 200)
print(real_estimators |> summarize(units = n(), median = median(estimate), min = min(estimate), max = max(estimate), median_ci_low = median(conf.low), median_ci_high = median(conf.high), .by = c(estimator, inquiry)), width = 200)
