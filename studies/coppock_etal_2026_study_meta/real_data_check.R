# Coppock et al. (2026): the real-data check ----
# Applies the declared answer strategy (the paper's REML, rma.uni on the published SEs) to the estimates in each of the
# 26 cells and compares mu, its SE and interval, tau and its interval, Q's p-value, and k with the pooled values the
# project's pipeline wrote (estimates/effect_estimates_meta.rds, copied to output/published_pooled.csv by data.R;
# read, not typed). The other estimators are applied for comparison (no published values). It also writes each
# cell's parameters for the diagnosis: the published mu and tau, the intraclass share of the nested model estimated on
# the real data (0.5 and flagged as hypothesized where the estimate is 0), the correlation of estimates with SEs
# and the fitted slope where it exceeds 0.3, and the quartiles of the SEs. Last, a negative control: one estimate
# moved by one SE must make the check fail. Run from the repository root.

suppressMessages(source("studies/coppock_etal_2026_study_meta/meta_design.R"))

output_dir <- "studies/coppock_etal_2026_study_meta/output"
cells <- read_csv(file.path(output_dir, "cells.csv"), show_col_types = FALSE)
published <- read_csv(file.path(output_dir, "published_pooled.csv"), show_col_types = FALSE)

# Every estimator on the real data ----
declared_all <-
  cells$cell |>
  map(\(cl) {
    data <- real_data(cl)
    map(c("REML", "DL", "mean", "MV"), \(method) pool_conjoint(data, method) |> mutate(method = method)) |>
      list_rbind() |>
      mutate(cell = cl)
  }) |>
  list_rbind()
write_csv(declared_all, file.path(output_dir, "real_data_all_estimators.csv"))

# The paper's estimator against the pooled values the pipeline wrote ----
reproduction <- function(estimates_by_cell, published) {
  estimates_by_cell |>
    filter(method == "REML") |>
    select(cell, term, estimate, std.error, p.value, conf.low, conf.high) |>
    pivot_wider(names_from = term, values_from = c(estimate, std.error, p.value, conf.low, conf.high)) |>
    transmute(cell, declared_mu = estimate_mu, declared_mu_se = std.error_mu, declared_mu_low = conf.low_mu, declared_mu_high = conf.high_mu,
      declared_tau = estimate_tau, declared_tau_low = conf.low_tau, declared_tau_high = conf.high_tau, declared_q_p = p.value_tau) |>
    left_join(published |> transmute(cell, k_estimates = k, published_mu = mu_estimate, published_mu_se = mu_std.error, published_mu_low = mu_conf.low, published_mu_high = mu_conf.high,
      published_tau = tau_estimate, published_tau_low = tau_conf.low, published_tau_high = tau_conf.high, published_q_p = Q_p.value), by = "cell") |>
    mutate(
      largest_gap = pmax(abs(declared_mu - published_mu), abs(declared_mu_se - published_mu_se), abs(declared_mu_low - published_mu_low), abs(declared_mu_high - published_mu_high),
        abs(declared_tau - published_tau), abs(declared_tau_low - published_tau_low), abs(declared_tau_high - published_tau_high), abs(declared_q_p - published_q_p)),
      reproduces = largest_gap < 1e-8)
}
check <- reproduction(declared_all, published)

# Parameters and descriptives of each cell ----
describe_cell <- function(cl) {
  x <- conjoint |> filter(cell == cl)
  data <- real_data(cl)
  nested <- metafor::rma.mv(yi = data$estimate, V = data$se^2, random = ~ 1 | paper_key / est_key, data = data, sparse = TRUE)
  slope_fit <- metafor::rma.uni(yi = data$estimate, sei = data$se, mods = ~ se, data = data)
  icc_hat <- nested$sigma2[1] / sum(nested$sigma2)
  tibble(
    cell = cl, k_estimates = nrow(x), k_studies = n_distinct(x$study_id), k_papers = n_distinct(x$paper), k_policy_pairs = sum(table(x$study_id) > 1),
    k_countries = n_distinct(x$study_country),
    icc_estimated = icc_hat, icc_hypothesized = icc_hat < 0.01, icc_used = if_else(icc_hat < 0.01, 0.5, icc_hat),
    sd_paper = sqrt(nested$sigma2[1]), sd_estimate = sqrt(nested$sigma2[2]),
    cor_estimate_se = cor(x$estimate, x$se), se_slope_fitted = as.numeric(slope_fit$beta[2]), se_slope_p = slope_fit$pval[2],
    se_mean = mean(x$se), se_p25 = quantile(x$se, 0.25), se_p50 = median(x$se), se_p75 = quantile(x$se, 0.75),
    share_not_significant = mean(abs(x$estimate - 0.5) / x$se <= qnorm(0.975)))
}
described <- cells$cell |> map(describe_cell) |> list_rbind()
real_data_check <-
  check |>
  left_join(described |> select(-k_estimates), by = "cell") |>
  left_join(cells |> select(cell, label, bucket, order), by = "cell") |>
  arrange(order)
stopifnot(nrow(real_data_check) == 26, !anyNA(real_data_check$published_mu), all(real_data_check$k_estimates == described$k_estimates[match(real_data_check$cell, described$cell)]))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check |> select(cell, k_estimates, k_papers, declared_mu, published_mu, declared_tau, published_tau, largest_gap, reproduces, icc_used, cor_estimate_se), n = Inf)
stopifnot(all(real_data_check$reproduces))

# The meaningful mu, named from the corpus's own cells: the median distance of the 26 pooled means from 0.5 ----
meaningful <- tibble(median_abs_mu_minus_half = median(abs(real_data_check$published_mu - 0.5)), meaningful_mu = 0.525)
write_csv(meaningful, file.path(output_dir, "meaningful_mu.csv"))
print(meaningful)

# Negative control: move one estimate by one SE and the check must fail ----
perturbed <-
  cells$cell |>
  map(\(cl) {
    data <- real_data(cl)
    data$estimate[1] <- data$estimate[1] + data$se[1]
    pool_conjoint(data, "REML") |> mutate(method = "REML", cell = cl)
  }) |>
  list_rbind() |>
  reproduction(published)
negative_control <- perturbed |> select(cell, largest_gap, reproduces)
write_csv(negative_control, file.path(output_dir, "real_data_negative_control.csv"))
stopifnot(!any(negative_control$reproduces))
print(negative_control |> summarize(failed = sum(!reproduces), min_gap = min(largest_gap)))
