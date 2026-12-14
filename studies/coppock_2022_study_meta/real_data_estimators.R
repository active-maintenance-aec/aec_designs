# Coppock (2022), chapter 6: the declared answer strategies on the real data, and the simulated ratio SEs against the book's ----
# Runs the three declared estimators on the 38 published pairs, with each pair's wave-1/wave-2 error correlation from the
# respondent bootstrap (error_cov.R). The book's ratio SEs come from respondent bootstraps; the declared design's come from
# draws of the two estimates' normal errors. Both are written per effect, with Table 6.2 pooled on each. Run from the
# repository root.

library(tidyverse)
library(metafor)
source("studies/coppock_2022_study_meta/meta_design.R")

set.seed(343)
output_dir <- "studies/coppock_2022_study_meta/output"
real <- pairs |> transmute(cell, group, effect, estimate_w1, se_w1, estimate_w2, se_w2, r12 = error_cor_w1w2, ratio, se_ratio_book = se_ratio)

ratio_ses <- real |>
  mutate(se_ratio_declared = ratio_se(estimate_w1, estimate_w2, se_w1, se_w2, r12), se_ratio_book = se_ratio_book) |>
  select(cell, effect, group, estimate_w1, ratio, se_ratio_book, se_ratio_declared)
write_csv(ratio_ses, file.path(output_dir, "ratio_se_comparison.csv"))

estimates <- bind_rows(
  `Table 6.2, DerSimonian-Laird (the book's)` = table_6_2(real),
  `Table 6.2 on the book's own ratio SEs` = {
    d <- mutate(real, se_ratio = se_ratio_book)
    bind_rows(pool(d, "rho_overall", "DL"), pool(filter(d, group == "stronger"), "rho_stronger", "DL"), pool(filter(d, group == "weaker"), "rho_weaker", "DL"))
  },
  `Figure 6.2, REML (the book's)` = figure_6_2(real),
  `Figure 6.2 on the book's own ratio SEs` = {
    d <- mutate(real, se_ratio = se_ratio_book)
    bind_rows(pool(filter(d, group == "stronger"), "rho_stronger", "REML"), pool(filter(d, group == "weaker"), "rho_weaker", "REML"))
  },
  `Moments, cell bootstrap` = moments_bootstrap(real, boots = 2000),
  .id = "estimator")
write_csv(estimates, file.path(output_dir, "real_data_estimators.csv"))

print(estimates |> select(estimator, inquiry, estimate, std.error, conf.low, conf.high), n = 30)
print(ratio_ses |> summarize(rank_cor = cor(se_ratio_book, se_ratio_declared, method = "spearman"), median_log_ratio = median(log(se_ratio_declared / se_ratio_book)), share_within_20pct_when_book_below_1 = mean(abs(se_ratio_declared / se_ratio_book - 1)[se_ratio_book < 1] < 0.2)))
print(published_pars)
