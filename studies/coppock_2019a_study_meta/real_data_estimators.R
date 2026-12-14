# Coppock (2019): the declared parameters and every declared estimator applied to the real pairs ----
# Writes parameters.csv (the moment estimates meta_design.R sets its models from, the fitted summaries of the true effects,
# and the mean absolute error correlation) and
# real_data_estimators.csv (each estimator on the 40 real pairs). Run from the repository root.

source("studies/coppock_2019a_study_meta/meta_design.R")

set.seed(343)
output_dir <- "studies/coppock_2019a_study_meta/output"
real <- pairs |> select(study, pair, estimate_mt, se_mt, estimate_orig, se_orig)

v_mt <- published_pars$sd_study^2 + published_pars$sd_within^2
parameters <-
  as_tibble(published_pars) |>
  mutate(
    n_pairs = nrow(pairs), n_studies = n_distinct(pairs$study), median_se_mt = median(pairs$se_mt), median_se_orig = median(pairs$se_orig),
    var_mt_net = moments$var_mt, var_orig_net = moments$var_orig, covariance = moments$cov,
    reverse_slope = moments$var_orig / moments$cov, sd_ratio = sqrt(moments$var_orig / moments$var_mt),
    true_correlation = moments$cov / sqrt(moments$var_mt * moments$var_orig),
    sd_orig_true = sqrt(b^2 * v_mt + sigma_delta^2),
    sd_face = sqrt(v_mt * (1 / 0.85^2 - 1)),
    mean_abs_error_correlation = mean(abs(error_correlation$correlation)))
stopifnot(abs(parameters$sd_study^2 + parameters$sd_within^2 - moments$var_mt) < 1e-12)
write_csv(parameters, file.path(output_dir, "parameters.csv"))

real_estimators <-
  bind_rows(
    pearson(real) |> mutate(estimator = "Pearson (the paper's)"),
    significance_agreement(real) |> mutate(estimator = "Replication rate (the paper's)"),
    figure_3_line(real) |> mutate(estimator = "Figure 3 line (the paper's)"),
    moments_bootstrap(real, boots = 2000) |> mutate(estimator = "Moments, study bootstrap"),
    deming_slope(real) |> mutate(estimator = "Deming, all pairs"))
write_csv(real_estimators, file.path(output_dir, "real_data_estimators.csv"))

print(parameters, width = 250)
print(real_estimators |> select(estimator, inquiry, estimate, std.error, conf.low, conf.high), width = 200)
