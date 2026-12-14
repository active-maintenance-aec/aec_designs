# Peyton, Huber, and Coppock (2022): the declared estimators on the real data, and the check against the paper ----
# The check: the paper's four declared estimators (mean ratio over pairs signed alike, pairs signed alike, significant
# differences unadjusted and after Benjamini-Hochberg within the panel), on the 69 pairs of data.R, against two
# benchmarks: the maintained reproduction's text_correspondence_summary.csv (ratios at its three printed decimals,
# counts exactly) and the printed text, read from the maintained ground_truth/published_claims.csv (ratios as whole
# percentages; the significance counts are the 2023 corrigendum's, which the claims file records in its text). The
# printed 49 percent for the non-conjoint ratio is erratum 4 of the maintained edition (the pipeline gives 48.3), so it is
# expected to fail at the printed digits and is recorded as known. The overall 73 percent is the same mean over all 65
# pairs signed alike. A seeded failure moves the COVID-era estimate of the first non-conjoint pair up by five SEs and must
# fail. Then each panel's parameters and the other estimators on the real data. Run from the repository root.

source("studies/peyton_huber_coppock_2022_study_meta/meta_design.R")

set.seed(343)
output_dir <- "studies/peyton_huber_coppock_2022_study_meta/output"
maintained <- read_csv("~/git_projects/active_maintenance/peyton_huber_coppock_2022/maintained/output/text_correspondence_summary.csv", show_col_types = FALSE)
claims <- read_csv("~/git_projects/active_maintenance/peyton_huber_coppock_2022/ground_truth/published_claims.csv", show_col_types = FALSE)
printed <- \(id) as.numeric(claims$value_paper[claims$claim_id == id])
benchmarks <- tribble(
  ~panel, ~quantity, ~maintained, ~printed, ~digits,
  "nonconjoint", "mean_ratio", maintained$value[maintained$quantity == "avg_pct_precovid_nonconjoint"], printed("results_correspondence_nonconjoint") / 100, 2,
  "conjoint", "mean_ratio", maintained$value[maintained$quantity == "avg_pct_precovid_conjoint"], printed("results_correspondence_conjoint") / 100, 2,
  "overall", "mean_ratio", maintained$value[maintained$quantity == "avg_pct_precovid_overall"], printed("results_correspondence_overall") / 100, 2,
  "nonconjoint", "same_sign", maintained$value[maintained$quantity == "nonconjoint_correctly_signed"], printed("results_correctly_signed_nonconjoint"), 0,
  "overall", "same_sign", maintained$value[maintained$quantity == "correctly_signed_total"], printed("results_pooled_correctly_signed"), 0,
  "nonconjoint", "significant", maintained$value[maintained$quantity == "nonconjoint_sig_unadjusted"], 14, 0,
  "nonconjoint", "significant_fdr", maintained$value[maintained$quantity == "nonconjoint_sig_fdr"], 13, 0,
  "conjoint", "significant", maintained$value[maintained$quantity == "conjoint_sig_unadjusted"], 12, 0,
  "conjoint", "significant_fdr", maintained$value[maintained$quantity == "conjoint_sig_fdr"], printed("figure_3_sig_count"), 0)
stopifnot(nrow(benchmarks) == 9, !anyNA(benchmarks))

check <- function(pairs) {
  by_panel <- function(d) tibble(
    mean_ratio = mean_ratio(d)$estimate[1], same_sign = same_sign_count(d)$estimate,
    significant = significant_count(d)$estimate, significant_fdr = significant_count_fdr(d)$estimate)
  estimates <-
    bind_rows(
      map(panels, \(p) by_panel(pairs[pairs$panel == p, ]) |> mutate(panel = p)) |> list_rbind(),
      tibble(panel = "overall", mean_ratio = mean_ratio(pairs)$estimate[1], same_sign = same_sign_count(pairs)$estimate)) |>
    pivot_longer(-panel, names_to = "quantity", values_to = "estimate")
  benchmarks |>
    left_join(estimates, by = c("panel", "quantity")) |>
    mutate(
      pass_maintained = if_else(quantity == "mean_ratio", round(estimate, 3) == maintained, estimate == maintained),
      pass_printed = round(estimate, digits) == printed,
      known = panel == "nonconjoint" & quantity == "mean_ratio")
}
real_check <- check(pairs)
seeded <- pairs |>
  mutate(estimate_ycls = if_else(row_number() == which(panel == "nonconjoint")[1], estimate_ycls + 5 * se_ycls, estimate_ycls)) |>
  check()
write_csv(real_check, file.path(output_dir, "real_data_check.csv"))
write_csv(seeded, file.path(output_dir, "real_data_check_seeded_failure.csv"))
print(real_check, width = 200)
print(str_glue("Real data: {sum(real_check$pass_maintained)} of {nrow(real_check)} match the maintained values; {sum(real_check$pass_printed)} match the printed text, and the {sum(!real_check$pass_printed)} that do not are known errata: {all(real_check$known[!real_check$pass_printed])}. Seeded failure: {sum(!seeded$pass_maintained)} fail against the maintained values."))
stopifnot(all(real_check$pass_maintained), all(real_check$known[!real_check$pass_printed]), any(!seeded$pass_maintained))

# Parameters and estimators ----
parameters <-
  published_pars |>
  left_join(pairs |> summarize(effects = n(), clusters = n_distinct(cluster), median_se_pre = median(se_pre), median_se_ycls = median(se_ycls), .by = panel), by = "panel") |>
  left_join(
    map(panels, \(p) {
      d <- panel_data[[p]]
      tibble(panel = p, groups = n_distinct(d$pairs$group),
        median_error_correlation_pre = median(d$r$pre[upper.tri(d$r$pre)][d$r$pre[upper.tri(d$r$pre)] != 0]),
        median_error_correlation_ycls = median(d$r$ycls[upper.tri(d$r$ycls)][d$r$ycls[upper.tri(d$r$ycls)] != 0]))
    }) |> list_rbind(),
    by = "panel") |>
  mutate(v = sd_group^2 + sd_within^2, ratio_of_means = (a + b * m) / m, true_correlation = b * v / sqrt(v * (b^2 * v + sigma_delta^2)), sd_true_pre = sqrt(v))
write_csv(parameters, file.path(output_dir, "parameters.csv"))

real_estimators <-
  map(panels, \(p) {
    d <- with_rowsums(panel_data[[p]]$pairs, panel_data[[p]]$r, 1)
    bind_rows(
      mean_ratio(d) |> mutate(estimator = "Mean ratio, pairs signed alike (the paper's)"),
      same_sign_count(d) |> mutate(estimator = "Pairs signed alike (the paper's)"),
      significant_count(d) |> mutate(estimator = "Significant differences (the paper's)"),
      significant_count_fdr(d) |> mutate(estimator = "Significant differences, BH (the paper's)"),
      ratio_of_mean_estimates(d) |> mutate(estimator = "Ratio of mean estimates"),
      moments_bootstrap(d, boots = 2000) |> mutate(estimator = "Moments net of error covariance, group bootstrap"),
      moments_bootstrap(with_rowsums(panel_data[[p]]$pairs, panel_data[[p]]$r, 0), boots = 2000) |> mutate(estimator = "Moments net of error variance only, group bootstrap"),
      deming_slope(d) |> mutate(estimator = "Deming")) |>
      mutate(panel = p)
  }) |>
  list_rbind()
write_csv(real_estimators, file.path(output_dir, "real_estimators.csv"))

print(parameters, width = 250)
print(real_estimators |> select(panel, estimator, inquiry, estimate, conf.low, conf.high), n = 50, width = 200)
