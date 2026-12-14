# Coppock (2022), Figure 5.16: the declared estimators on the real data, and the check against the printed text ----
# The check: the declared Pearson estimator, on the CATE pairs cate_data.R rebuilt (and matched row for row against the
# maintained figure_5.16_cate_pairs.csv), rounds to each of the six correlations printed on p. 97, read from the
# maintained reproduction's ground_truth/published_claims.csv. A seeded failure moves the Republican CATE of the first
# partisanship point (the Patriot Act's MTurk pro frame) up by five SEs and must fail. Then each facet's parameters and
# both estimators on the real data, written to cate_parameters.csv and cate_real_estimators.csv. Run from the
# repository root.

source("studies/coppock_2022_study_meta/cate_design.R")

set.seed(343)
output_dir <- "studies/coppock_2022_study_meta/output"
published <-
  read_csv("~/git_projects/active_maintenance/coppock_2022/ground_truth/published_claims.csv", show_col_types = FALSE) |>
  filter(str_starts(claim_id, "c5_cate_corr_")) |>
  transmute(facet = str_to_title(str_remove(claim_id, "c5_cate_corr_")), printed = as.numeric(value_paper))
stopifnot(nrow(published) == 6, setequal(published$facet, facets))

check <- function(pairs) {
  pairs |>
    summarize(estimate = pearson(pick(everything()))$estimate, .by = facet) |>
    left_join(published, by = "facet") |>
    mutate(pass = round(estimate, 2) == printed)
}
real_check <- check(cate_pairs)
seeded <- cate_pairs |>
  mutate(estimate_2 = if_else(row_number() == 1 & facet == "Partisanship", estimate_2 + 5 * se_2, estimate_2)) |>
  check()
write_csv(real_check, file.path(output_dir, "cate_real_data_check.csv"))
write_csv(seeded, file.path(output_dir, "cate_real_data_check_seeded_failure.csv"))
print(real_check)
print(str_glue("Real data: {sum(real_check$pass)} of {nrow(real_check)} pass. Seeded failure: {sum(!seeded$pass)} of {nrow(seeded)} fail."))
stopifnot(all(real_check$pass), any(!seeded$pass))

# Parameters and estimators ----
parameters <-
  published_pars |>
  left_join(cate_pairs |> summarize(points = n(), clusters = n_distinct(cluster), median_se_1 = median(se_1), median_se_2 = median(se_2), .by = facet), by = "facet") |>
  left_join(cate_error_correlation |> summarize(median_error_correlation = median(correlation), error_pairs = n(), .by = facet), by = "facet") |>
  mutate(v = sd_cluster^2 + sd_within^2, true_correlation = b * v / sqrt(v * (b^2 * v + sigma_delta^2)), sd_true_1 = sqrt(v))
write_csv(parameters, file.path(output_dir, "cate_parameters.csv"))

real_estimators <-
  map(facets, \(f) {
    d <- with_rowsums(facet_data[[f]]$pairs, facet_data[[f]]$clusters, 1)
    bind_rows(
      pearson(d) |> mutate(estimator = "Pearson (the book's)"),
      moments_bootstrap(d, boots = 2000) |> mutate(estimator = "Moments net of error covariance, cluster bootstrap"),
      moments_bootstrap(with_rowsums(facet_data[[f]]$pairs, facet_data[[f]]$clusters, 0), boots = 2000) |> mutate(estimator = "Moments net of error variance only, cluster bootstrap")) |>
      mutate(facet = f)
  }) |>
  list_rbind()
write_csv(real_estimators, file.path(output_dir, "cate_real_estimators.csv"))

print(parameters, width = 250)
print(real_estimators |> select(facet, estimator, inquiry, estimate, conf.low, conf.high), n = 50, width = 200)
