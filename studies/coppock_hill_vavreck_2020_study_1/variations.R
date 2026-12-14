# Coppock, Hill, and Vavreck (2020), Study 1: variations for a future design ----
# Run from the repository root. Holds three models fixed: ex ante constant effects of 0.05 and 0.1 scale points for
# every advertisement, which trace out power for the pooled average effect, and Copula OLS at rho = 0, an ex post model
# whose experiment effects differ (the pooled standard deviation is 0.12), which checks the standard errors and
# the heterogeneity estimate. A follow-up study targets the pooled average and the between-experiment standard
# deviation, so only those two inquiries are kept. Varies the number of respondents in every experiment
# (half, as run, and double the weekly samples) and the pooled estimator: the published DerSimonian-Laird
# estimate with the weekly covariate adjustment, the same without the covariates, and the plain mean of the
# weekly estimates with the adjustment. The realized respondents are a finite population, so every variation
# (the as-run sample size included) resamples rows within each week from the completed schedule with
# replacement. The as-run assignment, complete random assignment within a week with the week's shares, is defined for
# any N, so the baseline variation is the design as run. The number of experiments is not varied (the weeks and
# their advertisements are the as-run list), and neither is the blocking of respondents (the weekly fits adjust
# for the covariates additively). Writes output/variations.csv.

source("studies/coppock_hill_vavreck_2020_study_1/data.R")

library(future)
plan(multisession, workers = 3)
options(future.globals.maxSize = 1.5 * 1024^3)

source("studies/coppock_hill_vavreck_2020_study_1/schedules.R")
print(check_schedules(schedules |> map(\(s) mutate(s, unit = row_number())), output_dir, "^T[123]_arm_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, -unit, -T1, -T2, -T3))
source("studies/coppock_hill_vavreck_2020_study_1/design.R", local = TRUE)

# Resample respondents within each week; `multiplier` scales every week's sample size ----
resample_weeks <- function(data, multiplier) {
  rows <- unlist(purrr::map(split(seq_len(nrow(data)), as.character(data$date)), \(i) sample(i, size = round(multiplier * length(i)), replace = TRUE)))
  data[rows, ]
}

# The pooled estimates: the weekly fits with or without the covariates, pooled by DL or by the plain mean ----
pool_variants <- function(data, experiments, method, adjust) {
  fits <- purrr::map(seq_len(nrow(experiments)), \(i) {
    e <- experiments[i, ]
    arms <- experiments$arm[experiments$date == e$date]
    d <- data[data$date == e$date & data$arm != "Two", ]
    formula <- stats::reformulate(c(arms, if (adjust) c("pid_7_pre", "ideo5_pre", "female_pre")), response = e$signed_outcome)
    fit <- estimatr::lm_robust(formula, data = d, weights = weights, se_type = "HC2")
    c(estimate = unname(stats::coef(fit)[e$arm]), std.error = unname(fit$std.error[e$arm]))
  })
  fits <- do.call(rbind, fits)
  if (method == "mean") {
    se <- sqrt(sum(fits[, "std.error"]^2)) / nrow(fits)
    return(data.frame(term = c("mean", "sd"), inquiry = c("pooled_mean", "pooled_sd"),
      estimate = c(mean(fits[, "estimate"]), stats::sd(fits[, "estimate"])), std.error = c(se, NA_real_), p.value = NA_real_,
      conf.low = c(mean(fits[, "estimate"]) - 1.96 * se, NA_real_), conf.high = c(mean(fits[, "estimate"]) + 1.96 * se, NA_real_)))
  }
  pooled <- metafor::rma(yi = fits[, "estimate"], sei = fits[, "std.error"], method = method)
  data.frame(term = c("mean", "sd"), inquiry = c("pooled_mean", "pooled_sd"),
    estimate = c(as.numeric(pooled$beta), sqrt(pooled$tau2)), std.error = c(pooled$se, NA_real_), p.value = c(pooled$pval, pooled$QEp),
    conf.low = c(pooled$ci.lb, NA_real_), conf.high = c(pooled$ci.ub, NA_real_))
}

# The design, with the weekly sample size as a parameter ----
model <- variation_models[1]
multiplier <- 1

variation <-
  declare_model(data = schedules[[model]], handler = resample_weeks, multiplier = multiplier) +
  declare_inquiry(handler = experiment_inquiries, experiments = !!experiments) +
  declare_assignment(arm = block_ra(blocks = date, block_prob_each = !!week_probs, conditions = !!arms)) +
  declare_measurement(
    T1 = reveal_outcomes(T1 ~ arm),
    T2 = reveal_outcomes(T2 ~ arm),
    T3 = reveal_outcomes(T3 ~ arm)
  ) +
  declare_measurement(
    A1 = as.numeric(arm == "A1"),
    A2 = as.numeric(arm == "A2"),
    A3 = as.numeric(arm == "A3")
  ) +
  declare_estimator(handler = label_estimator(pool_variants), experiments = !!experiments, method = "DL", adjust = TRUE, label = "DL, covariates") +
  declare_estimator(handler = label_estimator(pool_variants), experiments = !!experiments, method = "DL", adjust = FALSE, label = "DL, no covariates") +
  declare_estimator(handler = label_estimator(pool_variants), experiments = !!experiments, method = "mean", adjust = TRUE, label = "Mean, covariates")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CHV_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, multiplier = c(0.5, 1, 2))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  as_tibble(diagnose_design(by_n, sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  filter(inquiry %in% c("pooled_mean", "pooled_sd")) |>
  mutate(method = estimator) |>
  left_join(select(models, model = design, family, rho, effect), by = "model") |>
  select(model, family, rho, effect, multiplier, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
