# Hewitt et al. (2024): the real-data check ----
# Applies the declared answer strategy (the multilevel REML model) to the published advertisement-level estimates and
# the study covariance blocks, cell by cell, and compares mu, its SE, tau, and the Q test's p-value with the
# maintained reproduction's published values (output/metaregression_estimates.csv, the "no moderators" specification,
# unweighted), and each advertisement's estimate and SE with output/ate_estimates.csv. The other estimators are
# applied for comparison (no published values). Run from the repository root.

suppressMessages(source("studies/hewitt_etal_2024_study_family/meta_design.R"))

repro <- "~/git_projects/active_maintenance/hewitt_etal_2024/maintained/output"
output_dir <- "studies/hewitt_etal_2024_study_family/output"

# Published values ----
published <-
  read_csv(file.path(repro, "metaregression_estimates.csv"), show_col_types = FALSE) |>
  filter(metareg_group == "overall", specification == "no_moderators", weighting == "unweighted", term %in% c("intercept", "sigma")) |>
  transmute(cell = str_c(outcome, " | ", dataset), term, estimate, std.error, p.value) |>
  pivot_wider(names_from = term, values_from = c(estimate, std.error, p.value)) |>
  transmute(cell, published_mu = estimate_intercept, published_mu_se = std.error_intercept, published_tau = estimate_sigma, published_q_p = p.value_sigma)

# The real data as the design's data frame ----
real_data <- function(cell_name) {
  cd <- cell_data[[cell_name]]
  imap(cd$v, \(block, study_id) {
    study_ads <- cd$ads[cd$ads$study_id == study_id, ]
    tibble(study_key = study_id, ad_key = study_ads$content_id, estimate = study_ads$estimate, se = study_ads$std.error,
      pos = seq_len(nrow(block)), cov_row = map(seq_len(nrow(block)), \(i) block[i, ]))
  }) |>
    list_rbind()
}

# Pooled estimators on the real data ----
declared <-
  names(cell_data) |>
  map(\(cell_name) {
    data <- real_data(cell_name)
    map(c("MV", "REML", "DL", "mean"), \(method) pool_meta(data, method) |> mutate(method = method)) |>
      list_rbind() |>
      mutate(cell = cell_name, k_ads = nrow(data), k_distinct_ads = n_distinct(data$ad_key), k_studies = n_distinct(data$study_key))
  }) |>
  list_rbind()
write_csv(declared, file.path(output_dir, "real_data_pooled_all.csv"))

real_data_check <-
  declared |>
  filter(method == "MV") |>
  select(cell, k_ads, k_distinct_ads, k_studies, term, estimate, std.error, p.value) |>
  pivot_wider(names_from = term, values_from = c(estimate, std.error, p.value)) |>
  transmute(cell, k_ads, k_distinct_ads, k_studies, declared_mu = estimate_mu, declared_mu_se = std.error_mu, declared_tau = estimate_tau, declared_q_p = p.value_tau) |>
  left_join(published, by = "cell") |>
  mutate(
    mu_gap = declared_mu - published_mu, mu_se_gap = declared_mu_se - published_mu_se, tau_gap = declared_tau - published_tau, q_p_gap = declared_q_p - published_q_p,
    reproduces = abs(mu_gap) < 1e-5 & abs(mu_se_gap) < 1e-5 & abs(tau_gap) < 1e-3 & abs(q_p_gap) < 1e-3)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)

# Advertisement-level estimates against the maintained output ----
ate <- read_csv(file.path(repro, "ate_estimates.csv"), show_col_types = FALSE)
ad_check <-
  cell_data |>
  map(\(cd) cd$ads) |>
  list_rbind() |>
  inner_join(ate, by = c("study_id", "content_id", "outcome"), suffix = c("", "_published")) |>
  summarize(ads = n(), largest_estimate_gap = max(abs(estimate - estimate_published)), largest_se_gap = max(abs(std.error - std.error_published)), .by = cell)
stopifnot(sum(ad_check$ads) == nrow(ads))
write_csv(ad_check, file.path(output_dir, "real_data_ads_check.csv"))
print(ad_check)
print(declared |> filter(method != "MV") |> select(cell, method, term, estimate, std.error), n = Inf)
