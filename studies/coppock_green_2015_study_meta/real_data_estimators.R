# Coppock and Green (2015): the declared parameters and every declared estimator applied to the real pairs ----
# Writes parameters.csv (the moment estimates meta_design.R sets its models from, the fitted summaries of the true
# effects, and the mean shared-control error correlation) and real_data_estimators.csv (each estimator on the 21 real
# pairs). Run from the repository root.

source("studies/coppock_green_2015_study_meta/meta_design.R")

set.seed(343)
output_dir <- "studies/coppock_green_2015_study_meta/output"
real <- pairs |> select(study, pair, estimate_lab, se_lab, estimate_field, se_field)

v_lab <- published_pars$sd_study^2 + published_pars$sd_within^2
parameters <-
  as_tibble(published_pars) |>
  mutate(
    n_pairs = nrow(pairs), n_studies = n_distinct(pairs$study), median_se_lab = median(pairs$se_lab), median_se_field = median(pairs$se_field),
    var_lab_net = moments$var_lab, var_field_net = moments$var_field, covariance = moments$cov,
    reverse_slope = moments$var_field / moments$cov, sd_ratio = sqrt(moments$var_field / moments$var_lab),
    true_correlation = moments$cov / sqrt(moments$var_lab * moments$var_field),
    sd_field_true = sqrt(b^2 * v_lab + sigma_delta^2),
    mean_error_correlation = mean(error_correlation$correlation))
stopifnot(abs(parameters$sd_study^2 + parameters$sd_within^2 - moments$var_lab) < 1e-12)
write_csv(parameters, file.path(output_dir, "parameters.csv"))

real_estimators <-
  bind_rows(
    spearman(real) |> mutate(estimator = "Spearman (the paper's)"),
    pearson(real) |> mutate(estimator = "Pearson (the paper's)"),
    disattenuated(real, sims = 10000) |> mutate(estimator = "Disattenuated, corrected reliability (the paper's)"),
    disattenuated(real, squared = TRUE, sims = 10000) |> mutate(estimator = "Disattenuated, squared reliability (as published)"),
    moments_bootstrap(real, boots = 2000) |> mutate(estimator = "Moments, study bootstrap"),
    deming_slope(real) |> mutate(estimator = "Deming, all pairs"),
    ols_slope(real) |> mutate(estimator = "OLS, all pairs, CR2 by study"))
write_csv(real_estimators, file.path(output_dir, "real_data_estimators.csv"))

print(parameters, width = 250)
print(real_estimators |> select(estimator, inquiry, estimate, std.error, conf.low, conf.high), width = 200)
