# Blair, Coppock, and Moor (2020): the real-data check ----
# Applies the declared answer strategy (the paper's Bayesian random-effects model, by quadrature over tau) to the
# published estimates and SEs of each of the ten cells and compares the posterior mean of mu, its SD, the 95 percent
# credible limits, and tau with the maintained reproduction's Stan summaries (output/published_summaries.csv, read from
# maintained/output/meta_analysis_summaries.rds by data.R). Also applies the alternatives, estimates each cell's
# paper-level share of tau^2 (the `icc` the nested models use), and breaks the check on purpose: one estimate moved by
# one SE must make it fail. Run from the repository root.

suppressMessages(source("studies/blair_coppock_moor_2020_study_meta/meta_design.R"))

output_dir <- "studies/blair_coppock_moor_2020_study_meta/output"
published <- read_csv(file.path(output_dir, "published_summaries.csv"), show_col_types = FALSE)
published_table <-
  bind_rows(
    read_csv("~/git_projects/active_maintenance/blair_coppock_moor_2020/maintained/output/table_4_meta_summary_cat.csv", show_col_types = FALSE),
    read_csv("~/git_projects/active_maintenance/blair_coppock_moor_2020/maintained/output/table_4_meta_summary_overall.csv", show_col_types = FALSE)) |>
  mutate(final_category = if_else(final_category == "", NA_character_, final_category)) |>
  fill(final_category) |>
  transmute(table_mu_se = mu_est_se, table_k = n, row = row_number())

real_data <- function(cell_name) {
  cell_data[[cell_name]] |> transmute(paper_key = paper, est_key = study_id, se, estimate)
}

# The declared estimator on the real data, cell by cell ----
check_cell <- function(cell_name, shift_smallest_se = 0) {
  data <- real_data(cell_name)
  i <- which.min(data$se)
  data$estimate[i] <- data$estimate[i] + shift_smallest_se * data$se[i]
  pool_meta(data, "Bayes") |>
    select(term, estimate, std.error, conf.low, conf.high) |>
    pivot_wider(names_from = term, values_from = c(estimate, std.error, conf.low, conf.high)) |>
    transmute(cell = cell_name, k_estimates = nrow(data), k_papers = n_distinct(data$paper_key), declared_mu = estimate_mu, declared_se = std.error_mu, declared_low = conf.low_mu, declared_high = conf.high_mu, declared_tau = estimate_tau)
}
compare <- function(declared) {
  declared |>
    left_join(published, by = "cell") |>
    mutate(
      mu_gap = declared_mu - published_mu, se_gap = declared_se - published_se, low_gap = declared_low - published_low, high_gap = declared_high - published_high, tau_gap = declared_tau - published_tau,
      same_k = k_estimates == k_published,
      reproduces = same_k & abs(mu_gap) < 0.002 & abs(se_gap) < 0.002 & round(declared_mu, 2) == round(published_mu, 2) & round(declared_se, 2) == round(published_se, 2))
}
real_data_check <- map(published$cell, check_cell) |> list_rbind() |> compare()
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check |> select(cell, k_estimates, k_papers, declared_mu, published_mu, declared_se, published_se, declared_tau, published_tau, tau_gap, reproduces), width = Inf)
stopifnot(all(real_data_check$reproduces))

# Break the check: the most precise estimate in each cell moved by one SE ----
broken <- map(published$cell, check_cell, shift_smallest_se = 1) |> list_rbind() |> compare()
broken_summary <- broken |> transmute(cell, mu_gap, se_gap, fails = !reproduces)
write_csv(broken_summary, file.path(output_dir, "real_data_check_broken.csv"))
print(broken_summary)
stopifnot(any(broken_summary$fails))

# The other estimators on the real data ----
all_estimators <-
  map(published$cell, \(cell_name) {
    data <- real_data(cell_name)
    map(c("Bayes", "DL", "REML", "mean", "MV"), \(method) pool_meta(data, method) |> mutate(method = method)) |>
      list_rbind() |>
      mutate(cell = cell_name)
  }) |>
  list_rbind() |>
  mutate(method = recode(method, Bayes = "Bayesian (paper)", MV = "Nested multilevel, CR2", mean = "Plain mean"))
write_csv(all_estimators, file.path(output_dir, "real_data_all_estimators.csv"))

# Nesting: the paper-level share of tau^2 in each cell, from rma.mv with a random effect per paper and one per estimate ----
# A cell whose estimate is zero, or whose fit fails, takes the hypothesized share 0.5. The likelihood-ratio test compares the nested fit with the flat one.
nested <-
  map(published$cell, \(cell_name) {
    data <- real_data(cell_name)
    flat <- tryCatch(metafor::rma.mv(estimate, se^2, random = ~ 1 | est_key, data = data), error = \(e) NULL)
    nest <- tryCatch(metafor::rma.mv(estimate, se^2, random = ~ 1 | paper_key / est_key, data = data), error = \(e) NULL)
    tibble(
      cell = cell_name, papers = n_distinct(data$paper_key), estimates = nrow(data),
      sd_between = if (is.null(nest)) NA_real_ else sqrt(nest$sigma2[1]), sd_within = if (is.null(nest)) NA_real_ else sqrt(nest$sigma2[2]),
      lrt_p = if (is.null(nest) || is.null(flat)) NA_real_ else stats::pchisq(2 * (as.numeric(logLik(nest)) - as.numeric(logLik(flat))), 1, lower.tail = FALSE),
      icc_estimate = if (is.null(nest)) NA_real_ else nest$sigma2[1] / sum(nest$sigma2))
  }) |>
  list_rbind() |>
  mutate(icc_hypothesized = is.na(icc_estimate) | icc_estimate < 0.01, icc_used = if_else(icc_hypothesized, 0.5, icc_estimate))
write_csv(nested, file.path(output_dir, "nested_icc.csv"))
print(nested)
