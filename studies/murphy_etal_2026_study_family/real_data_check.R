# Murphy, Coppock, Hill, and Vavreck (2026): the real-data check ----
# Applies the declared answer strategy (rma.mv, then robust by week with CR2) to the published CATEs, their covariance,
# and the ratings, cell by cell, and compares the slope, its SE, and its p value with the maintained reproduction's
# "published" specification (output/corrected_slopes.csv: the deposit's own code on the deposit's own CATEs, with
# the Sanders favorability rescaling it contains). The other estimators are applied for comparison (no published
# values). It also writes each cell's parameters for the diagnosis: the published intercept and tau, the rating's
# 5th and 95th percentiles, and the meaningful slope (see meta_diagnose.R). Run from the repository root.

suppressMessages(source("studies/murphy_etal_2026_study_family/meta_design.R"))

repro <- "~/git_projects/active_maintenance/murphy_etal_2026/maintained/output"
output_dir <- "studies/murphy_etal_2026_study_family/output"

published <-
  read_csv(file.path(repro, "corrected_slopes.csv"), show_col_types = FALSE) |>
  filter(specification == "published", index %in% c("positive_index", "negative_index", "intended")) |>
  transmute(dv, index, published_slope = estimate, published_se = std_error, published_p = p_value)

cells <- expand_grid(dv = c("Favorability", "Vote Choice", "Turnout Intentions", "Target Issue Support"), index = c("positive_index", "negative_index", "intended"))

declared_all <-
  pmap(cells, \(dv, index) {
    data <- real_data(dv, index)
    map(c("published", "model", "OLS"), \(method) estimate_meta_regression(data, method) |> mutate(method = method)) |>
      list_rbind() |>
      mutate(dv = dv, index = index, k_cates = nrow(data), k_weeks = n_distinct(data$week_key), rating_p5 = quantile(data$rating, 0.05), rating_p95 = quantile(data$rating, 0.95), rating_sd = sd(data$rating))
  }) |>
  list_rbind()
write_csv(declared_all, file.path(output_dir, "real_data_all_estimators.csv"))

# The headline estimators against the published slopes ----
real_data_check <-
  declared_all |>
  filter(method == "published") |>
  select(dv, index, k_cates, k_weeks, rating_p5, rating_p95, rating_sd, term, estimate, std.error, p.value) |>
  pivot_wider(names_from = term, values_from = c(estimate, std.error, p.value)) |>
  transmute(dv, index, k_cates, k_weeks, rating_p5, rating_p95, rating_sd, declared_slope = estimate_slope, declared_se = std.error_slope, declared_p = p.value_slope,
    published_intercept = estimate_intercept, published_tau = estimate_tau) |>
  left_join(published, by = c("dv", "index")) |>
  mutate(
    slope_gap = declared_slope - published_slope, se_gap = declared_se - published_se, p_gap = declared_p - published_p,
    reproduces = abs(slope_gap) < 1e-8 & abs(se_gap) < 1e-8 & abs(p_gap) < 1e-8,
    meaningful_slope = 0.02 / (rating_p95 - rating_p5))
stopifnot(nrow(real_data_check) == 12, !anyNA(real_data_check$published_slope))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)
print(declared_all |> filter(method != "published", term == "slope") |> select(dv, index, method, estimate, std.error, p.value), n = Inf)
