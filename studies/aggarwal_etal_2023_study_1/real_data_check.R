# Aggarwal et al. (2023), Study 1: the counts estimator against the paper's fits on the full analysis set ----
# Refits the 21 unadjusted regressions (the ATE and 18 CATEs) with lm_robust on all 1,999,282 rows, as the maintained
# figure_1 script does, and compares each with ipw_estimate() on the counts. Gate: estimates and SEs agree to 1e-10,
# and the refits match the maintained Table S1 at its printed precision. Run from the repository root.

suppressMessages({
  library(tidyverse)
  library(estimatr)
})
source("studies/aggarwal_etal_2023_study_1/counts_estimator.R")

output_dir <- "studies/aggarwal_etal_2023_study_1/output"
subgroups <- c(Gender = "gender", Race = "race", Age = "agecat", Margin = "close_margins_2016", `Trump support` = "tss_bucket", Partisanship = "party")
counts <- read_csv(file.path(output_dir, "counts.csv"), show_col_types = FALSE) |> add_ipw()

full <- read_rds("~/git_projects/active_maintenance/aggarwal_etal_2023/original/aggregated_analysis_set.rds") |> ungroup() |> uncount(n) |> mutate(across(all_of(unname(subgroups)), as.character))
fit_full <- function(d) tidy(lm_robust(voted_in_2020 ~ condition, weights = ipw, data = d)) |> filter(term == "conditiontreat") |> select(estimate, std.error)

ate <- bind_cols(tibble(covariate = "ATE", level = "ATE"), fit_full(full), ipw_estimate(counts) |> select(counts_estimate = estimate, counts_se = std.error, counts_df = df))
cates <-
  imap(subgroups, \(column, covariate) {
    map(sort(unique(counts[[column]])), \(level) {
      bind_cols(tibble(covariate = covariate, level = level), fit_full(full[full[[column]] == level, ]), ipw_estimate(counts[counts[[column]] == level, ]) |> select(counts_estimate = estimate, counts_se = std.error, counts_df = df))
    }) |> list_rbind()
  }) |> list_rbind()

published <- read_csv("~/git_projects/active_maintenance/aggarwal_etal_2023/maintained/output/table_s1_ate_cate_estimates.csv", show_col_types = FALSE) |> filter(Adjustment == "Unadjusted") |> distinct(covariate = Covariate, level = Level, published_estimate = Estimate, published_se = SE, published_df = df)

check <-
  bind_rows(ate, cates) |>
  left_join(published, by = c("covariate", "level")) |>
  mutate(estimate_gap = abs(estimate - counts_estimate), se_gap = abs(std.error - counts_se), printed_gap = pmax(abs(round(estimate, 3) - published_estimate), abs(round(std.error, 3) - published_se)), df_gap = abs(counts_df - published_df))
write_csv(check, file.path(output_dir, "real_data_check.csv"))
print(check |> select(covariate, level, estimate, std.error, estimate_gap, se_gap, printed_gap, df_gap), n = Inf, width = Inf)
stopifnot(nrow(check) == 19, all(!is.na(check$published_estimate)), max(check$estimate_gap) < 1e-10, max(check$se_gap) < 1e-10, max(check$printed_gap) < 1e-9, max(check$df_gap) == 0)
