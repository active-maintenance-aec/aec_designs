# Galos and Coppock (2023): the real-data check ----
# Applies the declared answer strategies to the published estimates, cell by cell, and compares each pooled
# estimate, SE, p value, and tau with the maintained reproduction's output files (table_1_meta_regression.csv,
# table_2_ethnicity_meta_regression.csv, figure_s3_3_survey_field_comparison.csv), read and not typed. The fixed
# effects models are Models 4 and 5 of Table 1. It then moves one estimate by one SE and confirms the check
# fails. It also writes each cell's parameters for the diagnosis (parameters.csv). Run from the repository root.

suppressMessages(source("studies/galos_coppock_2023_study_meta/meta_design.R"))

repro <- "~/git_projects/active_maintenance/galos_coppock_2023/maintained/output"
output_dir <- "studies/galos_coppock_2023_study_meta/output"

# Published values, as written by the maintained scripts ----
t1 <- read_csv(file.path(repro, "table_1_meta_regression.csv"), show_col_types = FALSE)
t2 <- read_csv(file.path(repro, "table_2_ethnicity_meta_regression.csv"), show_col_types = FALSE)
s3 <- read_csv(file.path(repro, "figure_s3_3_survey_field_comparison.csv"), show_col_types = FALSE)
published <-
  bind_rows(
    t1 |> filter(model == "Model 1", term == "fraction_female") |> transmute(cell = "field", method = "published", inquiry = "slope", published_estimate = estimate, published_se = std.error, published_p = p.value),
    t1 |> filter(model == "Model 1", term == "fraction_female") |> transmute(cell = "field", method = "published", inquiry = "tau", published_estimate = sqrt(tau.squared), published_se = NA_real_, published_p = NA_real_),
    t1 |> filter(model == "Model 4", term == "fraction_female") |> transmute(cell = "field", method = "country_year_fe", inquiry = "slope", published_estimate = estimate, published_se = std.error, published_p = p.value),
    t1 |> filter(model == "Model 5", term == "fraction_female") |> transmute(cell = "field", method = "study_fe", inquiry = "slope", published_estimate = estimate, published_se = std.error, published_p = p.value),
    s3 |> filter(experiment_type == "Survey experiments", term == "fraction_female") |> transmute(cell = "survey", method = "published", inquiry = "slope", published_estimate = estimate, published_se = std.error, published_p = p.value),
    t2 |> filter(model == "Model 3", term == "fraction_female") |> transmute(cell = "ethnicity", method = "published", inquiry = "slope", published_estimate = estimate, published_se = std.error, published_p = p.value),
    t2 |> filter(model == "Model 3", term == "fraction_female:ethnicity_fctMajority") |> transmute(cell = "ethnicity", method = "published", inquiry = "difference", published_estimate = estimate, published_se = std.error, published_p = p.value),
    t2 |> filter(model == "Model 3", term == "fraction_female") |> transmute(cell = "ethnicity", method = "published", inquiry = "tau", published_estimate = sqrt(tau.squared), published_se = NA_real_, published_p = NA_real_))

# The declared estimators on the real estimates ----
methods <- c(published = "rma.uni, REML (paper)", clustered = "rma.uni, CR2 by study", nested = "rma.mv nested, CR2 by study", study_fe = "rma.uni, study fixed effects", country_year_fe = "rma.uni, country and year fixed effects")
apply_all <- function(real) {
  expand_grid(cell = names(cell_data), method = names(methods)) |>
    pmap(\(cell, method) estimate_gradient(real[[cell]], method) |> mutate(cell = cell, method = method)) |>
    list_rbind()
}
real <- map(set_names(names(cell_data)), real_data)
declared_all <- apply_all(real) |> mutate(estimator = methods[method])
write_csv(declared_all, file.path(output_dir, "real_data_all_estimators.csv"))

compare <- function(declared_all, published) {
  declared_all |>
    select(cell, method, estimator, inquiry, declared_estimate = estimate, declared_se = std.error, declared_p = p.value) |>
    inner_join(published, by = c("cell", "method", "inquiry")) |>
    mutate(
      estimate_gap = declared_estimate - published_estimate, se_gap = declared_se - published_se, p_gap = declared_p - published_p,
      reproduces = abs(estimate_gap) < 1e-6 & (is.na(se_gap) | abs(se_gap) < 1e-6) & (is.na(p_gap) | abs(p_gap) < 1e-8))
}
real_data_check <- compare(declared_all, published)
stopifnot(nrow(real_data_check) == nrow(published), !anyNA(real_data_check$declared_estimate))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)

# The check must fail when an estimate moves by one SE ----
moved <- real
moved$field$estimate[1] <- moved$field$estimate[1] + moved$field$se[1]
moved_check <- compare(apply_all(moved) |> mutate(estimator = methods[method]), published) |> filter(cell == "field")
write_csv(moved_check, file.path(output_dir, "real_data_check_moved.csv"))
stopifnot(!all(moved_check$reproduces))
print(str_glue("Moving one field estimate by one SE: {sum(!moved_check$reproduces)} of {nrow(moved_check)} rows fail"))

# Parameters for the diagnosis ----
nested_icc <- function(cell) {
  dat <- real[[cell]]
  mods <- model.matrix(if (cell == "ethnicity") ~ x * maj else ~ x, dat)[, -1, drop = FALSE]
  fit <- metafor::rma.mv(yi = dat$estimate, V = dat$se^2, mods = mods, random = ~ 1 | paper / est, data = data.frame(paper = dat$paper, est = dat$est))
  tibble(sigma2_study = fit$sigma2[1], sigma2_estimate = fit$sigma2[2], icc_estimated = fit$sigma2[1] / sum(fit$sigma2), tau_nested = sqrt(sum(fit$sigma2)))
}
coef_of <- function(cell, name) {
  v <- NULL
  if (cell == "field") v <- c(a = t1$estimate[t1$model == "Model 1" & t1$term == "intercept"], shift = 0, gap = 0)
  if (cell == "survey") v <- c(a = s3$estimate[s3$experiment_type == "Survey experiments" & s3$term == "intercept"], shift = 0, gap = 0)
  if (cell == "ethnicity") v <- c(a = t2$estimate[t2$model == "Model 3" & t2$term == "intercept"], shift = t2$estimate[t2$model == "Model 3" & t2$term == "ethnicity_fctMajority"], gap = t2$estimate[t2$model == "Model 3" & t2$term == "fraction_female:ethnicity_fctMajority"])
  v[[name]]
}
parameters <-
  names(cell_data) |>
  map(\(cell) {
    dat <- real[[cell]]
    pub <- published |> filter(cell == !!cell, method == "published")
    ref <- declared_all |> filter(cell == !!cell, method == "published")
    tibble(
      cell, estimates = nrow(dat), studies = n_distinct(dat$paper), estimates_per_study = nrow(dat) / n_distinct(dat$paper),
      a = coef_of(cell, "a"), b = pub$published_estimate[pub$inquiry == "slope"], shift = coef_of(cell, "shift"), gap = coef_of(cell, "gap"),
      tau = ref$estimate[ref$inquiry == "tau"], se_slope = pub$published_se[pub$inquiry == "slope"],
      x_mean = mean(dat$x), x_p5 = quantile(dat$x, 0.05), x_p95 = quantile(dat$x, 0.95), x_sd = sd(dat$x),
      mean_estimate = mean(dat$estimate), weighted_mean_estimate = weighted.mean(dat$estimate, 1 / dat$se^2),
      cor_estimate_se = cor(dat$estimate, dat$se), cor_x_se = cor(dat$x, dat$se), se_p25 = quantile(dat$se, 0.25), se_p50 = median(dat$se), se_p75 = quantile(dat$se, 0.75),
      share_significant = mean(abs(dat$estimate / dat$se) > 1.96),
      funnel_slope = coef(lm(estimate ~ x + se, data = dat, weights = 1 / (se^2 + tau^2)))[["se"]]) |>
      bind_cols(nested_icc(cell))
  }) |>
  list_rbind()
write_csv(parameters, file.path(output_dir, "parameters.csv"))
print(parameters, width = Inf)
