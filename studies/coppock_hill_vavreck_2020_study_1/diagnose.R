# Coppock, Hill, and Vavreck (2020), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_hill_vavreck_2020_study_1/data.R")

library(future)
plan(multisession, workers = 3)
options(future.globals.maxSize = 1.5 * 1024^3)

source("studies/coppock_hill_vavreck_2020_study_1/schedules.R")

# Diagnosis ----
# One model at a time (diagnose_each): ten schedules of 34,000 rows would be copied into every design.
design_file <- "studies/coppock_hill_vavreck_2020_study_1/design.R"
sims <- as.numeric(Sys.getenv("CHV_SIMS", "500"))
diagnosands <- diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "^T[123]_arm_", design_file = design_file)

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# Each weekly step is labeled by its experiment, and each pooled step by its method, so the outputs are
# relabeled on write: a weekly estimator is "<experiment> Covariates", a pooled one "<inquiry> DL" and so on.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |>
    mutate(estimator = if_else(str_starts(estimator, "Pooled, "), str_c(inquiry, " ", str_remove(estimator, "Pooled, ")), str_c(inquiry, " Covariates"))) |>
    write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Figure 1 prints each weekly estimate and its standard error (signed so a positive value means the advertisement
# worked) and the DerSimonian-Laird pooled estimate; Table S2 prints the pooled estimate, tau, and the Q test.
source(design_file)
maintained <- file.path(path.expand(maintained_dir), "maintained", "output")
published_weekly <-
  read_csv(file.path(maintained, "figure_1_sate_time_series.csv"), show_col_types = FALSE) |>
  filter(dv == "Favorability", est_type == "Weekly estimates", !is.na(ad_id)) |>
  transmute(inquiry = str_c(date, "_ad", ad_id), published_estimate = estimate, published_se = std.error)
published_pooled <-
  read_csv(file.path(maintained, "table_s2_heterogeneity.csv"), show_col_types = FALSE) |>
  filter(estimand == "sates", dv == "Favorability", str_detect(method, "^(DL|REML)")) |>
  transmute(estimator = if_else(str_detect(method, "^DL"), "Pooled, DL", "Pooled, REML"), mean_published = estimate, se_published = std.error, sd_published = tau, q_p_published = p.value)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = mutate(dat, A1 = as.numeric(arm == "A1"), A2 = as.numeric(arm == "A2"), A3 = as.numeric(arm == "A3"))))
real_estimates <- draw_estimates(real) |> as_tibble()
real_weekly <-
  real_estimates |>
  filter(!str_starts(estimator, "Pooled")) |>
  select(inquiry, declared_estimate = estimate, declared_se = std.error) |>
  left_join(published_weekly, by = "inquiry") |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8)
real_pooled <-
  real_estimates |>
  filter(estimator %in% c("Pooled, DL", "Pooled, REML")) |>
  select(estimator, term, estimate, std.error, p.value) |>
  pivot_wider(names_from = term, values_from = c(estimate, std.error, p.value)) |>
  select(estimator, mean_declared = estimate_mean, se_declared = std.error_mean, sd_declared = estimate_sd, q_p_declared = p.value_sd) |>
  left_join(published_pooled, by = "estimator") |>
  mutate(reproduces = abs(mean_declared - mean_published) < 1e-8 & abs(se_declared - se_published) < 1e-8 &
    abs(sd_declared - sd_published) < 1e-8 & abs(q_p_declared - q_p_published) < 1e-8)
write_csv(real_weekly, file.path(output_dir, "real_data_check.csv"))
write_csv(real_pooled, file.path(output_dir, "real_data_pooled.csv"))
print(count(real_weekly, reproduces)); print(real_pooled, width = Inf)

# Arms: the declared sample against Table S3 ----
published_s3 <- read_csv(file.path(maintained, "table_s3_design.csv"), show_col_types = FALSE)
arm_check <-
  dat |>
  count(date, arm) |>
  mutate(share = n / sum(n), .by = date) |>
  left_join(
    as_tibble(week_probs) |> mutate(date = sort(unique(dat$date))) |> pivot_longer(-date, names_to = "arm", values_to = "designed_share") |> mutate(arm = factor(arm, levels = levels(dat$arm))),
    by = c("date", "arm"))
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
arm_summary <- arm_check |> summarize(weeks = n_distinct(date), arms = n(), respondents = sum(n), max_abs_gap = max(abs(share - designed_share)))
print(arm_summary)

# Support: potential outcomes off their support (integers 1 to 5, or -5 to -1 for attack advertisements) ----
slot_sign <- experiments |> select(date, slot, sign) |> distinct() |> pivot_wider(names_from = slot, values_from = sign, names_prefix = "s")
support_check <-
  imap(schedules, \(s, m) {
    s <- left_join(s, slot_sign, by = "date")
    columns <- names(s)[str_detect(names(s), "^T[123]_arm_")]
    tibble(
      design = m,
      column = columns,
      off_support = map_int(columns, \(column) {
        sign_k <- s[[str_c("s", str_sub(column, 2, 2))]]
        x <- s[[column]] * sign_k
        sum(!(x %in% 1:5) & !is.na(x))
      })
    )
  }) |>
  list_rbind() |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes, week by week ----
# Within a week, units outside an arm are a random sample of the same population, so their imputed outcomes
# in that arm should match the arm's observed ones. The comparison is within week (the weeks differ in size,
# candidate, and sign), for the arm's own outcome (A2 reads T2, the other arms T1), then summarized over the
# weeks the arm was fielded: the mean difference in the weighted means as a share of the observed SD, and the
# mean ratio of the imputed to the observed weighted SD.
weighted_summary <- \(x, w) tibble(mean = weighted.mean(x, w), sd = sqrt(weighted.mean((x - weighted.mean(x, w))^2, w)))
fidelity_by_week <-
  expand_grid(model = c("Copula OLS, rho = 0", "Forest, rho = 0", "Constant, observed DIM"), arm = c("Control", "A1", "A2", "Two")) |>
  pmap(\(model, arm) {
    s <- schedules[[model]]
    own <- if (arm == "A2") "T2" else "T1"
    column <- str_c(own, "_arm_", arm)
    tibble(date = s$date, assigned = dat$arm == arm, x = s[[column]], w = s$weights) |>
      filter(!is.na(x)) |>
      filter(any(assigned), .by = date) |>
      summarize(
        n_observed = sum(assigned), n_imputed = sum(!assigned),
        o = list(weighted_summary(x[assigned], w[assigned])), i = list(weighted_summary(x[!assigned], w[!assigned])),
        .by = date
      ) |>
      mutate(model = model, arm = arm, outcome = own, observed_mean = map_dbl(o, "mean"), imputed_mean = map_dbl(i, "mean"),
        observed_sd = map_dbl(o, "sd"), imputed_sd = map_dbl(i, "sd")) |>
      select(-o, -i)
  }) |>
  list_rbind()
fidelity_check <-
  fidelity_by_week |>
  summarize(
    mean_difference_in_sd = weighted.mean((imputed_mean - observed_mean) / observed_sd, n_observed),
    mean_abs_difference_in_sd = weighted.mean(abs(imputed_mean - observed_mean) / observed_sd, n_observed),
    sd_ratio = weighted.mean(imputed_sd / observed_sd, n_observed),
    weeks = n(), n_observed = sum(n_observed), n_imputed = sum(n_imputed),
    .by = c(model, arm, outcome)
  )
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

# Heterogeneity: DL's between-experiment SD and the Q test, by the true SD ----
# The page asks whether the paper's DL estimate of 0.068 (Q test p = 0.09) is evidence of heterogeneity: how
# often DL reaches it under the sharp null, under a common effect for every advertisement, and under the
# heterogeneous model, whose 59 true effects have SD 0.07.
heterogeneity_check <-
  read_rds(file.path(output_dir, "diagnosis.rds"))$simulations_df |>
  filter(estimator == "Pooled, DL", inquiry == "pooled_sd",
    model %in% c("Sharp null", "Ex ante, effect = 0.05, slope = 0", heterogeneous_name)) |>
  summarize(true_sd = mean(estimand), mean_dl_sd = mean(estimate), q05 = quantile(estimate, 0.05), median = median(estimate),
    q95 = quantile(estimate, 0.95), share_at_least_published = mean(estimate >= 0.068), share_zero = mean(estimate < 1e-6),
    q_test_rejects = mean(p.value < 0.05), sims = n(), .by = model)
write_csv(heterogeneity_check, file.path(output_dir, "heterogeneity_check.csv"))
print(heterogeneity_check, width = Inf)
