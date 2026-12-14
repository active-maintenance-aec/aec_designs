# Kirkland and Coppock (2018), paired comparison: the real-data check ----
# The paper's statistic (the Discussion's "correlation of 0.95") applied to the 32 pairs of data.R, against the maintained
# reproduction's text_mturk_yougov_correlation.csv at full precision (Pearson and Spearman, YouGov unweighted as the archive
# fits them, and with the YouGov weights) and against the printed 0.95 at two decimals. A seeded failure moves the first
# MTurk estimate by 5 SEs and must fail the full-precision rows. Then every declared estimator on the real pairs and the
# parameters of the fitted model. Run from the repository root.

source("studies/kirkland_coppock_2018_study_paired/meta_design.R")

set.seed(343)
output_dir <- "studies/kirkland_coppock_2018_study_paired/output"
maintained <- read_csv("~/git_projects/active_maintenance/kirkland_coppock_2018/maintained/output/text_mturk_yougov_correlation.csv", show_col_types = FALSE)
printed <- 0.95

reproduce <- function(d) {
  tribble(
    ~quantity, ~value,
    "Pearson, YouGov unweighted", cor(d$estimate_mturk, d$estimate_yougov),
    "Spearman, YouGov unweighted", cor(d$estimate_mturk, d$estimate_yougov, method = "spearman"),
    "Pearson, YouGov weighted", cor(d$estimate_mturk, d$estimate_yougov_w),
    "Spearman, YouGov weighted", cor(d$estimate_mturk, d$estimate_yougov_w, method = "spearman"))
}
benchmark <- maintained |>
  transmute(quantity = str_c(str_to_title(method), ", ", if_else(str_detect(specification, "unweighted"), "YouGov unweighted", "YouGov weighted")), published = correlation, n_estimates)
compare <- function(d) {
  reproduce(d) |> left_join(benchmark, by = "quantity") |> mutate(difference = value - published, reproduces = abs(difference) < 1e-9, n_pairs = nrow(d))
}
check <- compare(pairs) |> bind_rows(tibble(quantity = "Pearson, printed 0.95", value = round(cor(pairs$estimate_mturk, pairs$estimate_yougov), 2), published = printed, difference = value - printed, reproduces = abs(difference) < 1e-9, n_pairs = nrow(pairs), n_estimates = NA_integer_))
write_csv(check, file.path(output_dir, "real_data_check.csv"))
print(check)

seeded <- pairs
seeded$estimate_mturk[1] <- seeded$estimate_mturk[1] + 5 * seeded$se_mturk[1]
seeded_check <- compare(seeded)
write_csv(seeded_check, file.path(output_dir, "real_data_check_seeded_failure.csv"))
print(seeded_check)
stopifnot(all(check$reproduces), all(check$n_pairs == 32), !all(seeded_check$reproduces), all(benchmark$n_estimates == 32))

# Every declared estimator on the real pairs, and the fitted model's parameters ----
real_data <- with_rowsums(pairs)
real_estimators <-
  bind_rows(
    pearson_correlation(real_data) |> mutate(estimator = "Pearson correlation of estimates (the paper's)"),
    moments_bootstrap(real_data, boots = 2000) |> mutate(estimator = "Moments net of error covariance, group bootstrap"),
    deming_slope(real_data) |> mutate(estimator = "Deming"),
    ols_slope(real_data) |> mutate(estimator = "OLS"),
    share_significant(real_data) |> mutate(estimator = "Share significantly different"))
write_csv(real_estimators, file.path(output_dir, "real_data_estimators.csv"))
parameters <- as_tibble(published_pars) |> mutate(
  n_pairs = nrow(pairs), n_groups = n_distinct(pairs$group), published_correlation = published_correlation,
  median_se_mturk = median(pairs$se_mturk), median_se_yougov = median(pairs$se_yougov),
  sd_estimate_mturk = sd(pairs$estimate_mturk), sd_estimate_yougov = sd(pairs$estimate_yougov),
  mean_abs_error_cor_mturk = mean(abs(r_mturk[lower.tri(r_mturk)])), mean_abs_error_cor_yougov = mean(abs(r_yougov[lower.tri(r_yougov)])))
write_csv(parameters, file.path(output_dir, "parameters.csv"))
print(real_estimators, width = 200)
print(parameters, width = 200)
