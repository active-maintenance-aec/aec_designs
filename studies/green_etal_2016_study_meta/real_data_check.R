# Green et al. (2016), the meta-analysis: the real-data check ----
# Applies the declared fixed-effects estimator (metafor::rma, method "FE", the maintained equivalent of the paper's
# rmeta::meta.summaries) to the four experiments' published estimates and SEs and compares the pooled estimate and
# its SE with Table 7's pooled rows (maintained/output/table_7_pooled.csv; the paper reports 1.7 (0.7) and 1.5 (0.6)
# points). The other estimators are applied to the same data for comparison (no published values). Writes
# output/real_data_check.csv and output/real_data_pooled_all.csv. Run from the repository root.

suppressMessages(source("studies/green_etal_2016_study_meta/meta_design.R"))

output_dir <- "studies/green_etal_2016_study_meta/output"
published <-
  read_csv("~/git_projects/active_maintenance/green_etal_2016/maintained/output/table_7_pooled.csv", show_col_types = FALSE) |>
  filter(experiment == "Pooled") |>
  transmute(cell = if_else(arm == "Treated", "direct", "spillover"), published_estimate = estimate, published_se = std.error)

real_data <- function(cell_name) {
  d <- estimates[estimates$cell == cell_name, ]
  tibble(experiment = d$experiment, estimate = d$estimate, se = d$se)
}
declared <-
  names(cell_data) |>
  map(\(cell_name) {
    data <- real_data(cell_name)
    map(c("FE", "DL", "REML", "mean"), \(method) pool_meta(data, method) |> mutate(method = method)) |>
      list_rbind() |>
      mutate(cell = cell_name)
  }) |>
  list_rbind()
write_csv(declared, file.path(output_dir, "real_data_pooled_all.csv"))

real_data_check <-
  declared |>
  filter(method == "FE", term == "mu") |>
  select(cell, declared_estimate = estimate, declared_se = std.error) |>
  left_join(published, by = "cell") |>
  mutate(estimate_gap = declared_estimate - published_estimate, se_gap = declared_se - published_se,
    reproduces = abs(estimate_gap) < 1e-10 & abs(se_gap) < 1e-10)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)
stopifnot(all(real_data_check$reproduces), nrow(real_data_check) == 2)
print(declared |> filter(method != "FE") |> select(cell, method, term, estimate, std.error, p.value), n = Inf)
