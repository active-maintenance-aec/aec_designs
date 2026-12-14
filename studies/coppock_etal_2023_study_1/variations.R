# Coppock, Gross, Porter, Thorson, and Wood (2023), Study 1: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante effects of 2 points for misinformation (the
# misinformation arm moves, the fact-check arm stays at control) and -4 points for the fact-check arm,
# which trace out power for the paper's two pooled contrasts, and Copula OLS at rho = 0, a
# heterogeneous-effects model that checks the standard errors, with the zero-effect model for size.
# The compared estimators are the paper's pooled random-effects estimators (REML, with and without the
# covariates) and a pooled regression with experiment fixed effects (unclustered and clustered on the
# respondent); every one relies only on random assignment, so no ex post model is chosen to break an
# assumption. The inquiries are the two pooled contrasts; the per-experiment effects are dropped, since
# a follow-up pools. Varies the number of respondents (a quarter to twice the as-run 17,629, each with
# all of their topics), the number of experiments pooled (6, 12, and the as-run 24, the first experiments
# in the panel order, whose respondents are the panels' respondents),
# and the control share (0.2 and 0.5, the other two arms splitting the rest; the as-run share is 1/3,
# with Panel 5 topic 2 at 0.2). The realized rows are a finite population, so every variation (the
# as-run one included) resamples respondent-topic rows from the completed schedule with replacement:
# the resampling unit is the respondent, who brings all of their rows (a respondent's potential outcomes
# across topics stay tied, which matters for the clustered fixed-effects estimator), and a resampled
# respondent gets a new label each time it is drawn. The as-run assignment, independent draws over
# three arms, is defined for any N, so the baseline is the design as run (the control share is 1/3 in
# every experiment, so Panel 5 topic 2's 0.2 is not carried).
# Writes output/variations.csv.

source("studies/coppock_etal_2023_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_etal_2023_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, effect = 0, slope = 0", "Ex ante, misinformation arm, effect = 2, slope = 0",
  "Ex ante, factcheck arm, effect = -4, slope = 0", "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) select(s, -unit, -panel, -republican_claim))
# The 13 schedules and the data frames they came from are not needed again; dropping them keeps the
# globals each worker receives under future.globals.maxSize.
rm(cell_sets, raw, dat_model, dummies, answered, dat)
options(future.globals.maxSize = 2 * 1024^3)

# The design, with respondents per experiment, experiments pooled, and the control share as parameters ----
experiments <- c(
  "p1L_1", "p1L_2", "p1L_3", "p1M_1", "p1M_2", "p1M_3", "p2M_1", "p2M_2", "p2M_3", "p3L_1", "p3L_2", "p3L_3",
  "p4M_1", "p4M_2", "p4M_3", "p5L_1", "p5L_2", "p5L_3", "p6M_1", "p6M_2", "p6M_3", "p7L_1", "p7L_2", "p7L_3"
)
covariates_adjusted <- c(
  "lucid_pid_7n", "lucid_age", "lucid_race", "lucid_hhin", "political_knowledge_pre", "political_interest_pre",
  "cognitive_reflection_pre", "need_for_cognition_pre", "extraversion_pre", "agreeableness_pre",
  "conscientiousness_pre", "emotional_stability_pre", "openness_to_experience_pre"
)

# The same function as design.R: one random-effects meta-analysis (REML) of the per-experiment regressions.
pool_experiments <- function(data, experiments, covariates) {
  fits <- lapply(experiments, function(e) {
    fit <- estimatr::lm_robust(stats::reformulate(c("Zm", covariates), response = "Y"),
      data = data[data$experiment == e, ], se_type = "HC2")
    cbind(estimate = unname(fit$coefficients[c("Zmcontrol", "Zmfactcheck")]),
      std.error = unname(fit$std.error[c("Zmcontrol", "Zmfactcheck")]))
  })
  pooled <- lapply(1:2, function(k) {
    f <- do.call(rbind, lapply(fits, function(x) x[k, ]))
    m <- metafor::rma.uni(yi = f[, "estimate"], sei = f[, "std.error"], method = "REML")
    c(estimate = as.numeric(m$beta), std.error = m$se, p.value = m$pval, conf.low = m$ci.lb, conf.high = m$ci.ub)
  })
  data.frame(term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_pooled", "factcheck_pooled"),
    estimate = sapply(pooled, "[[", "estimate"), std.error = sapply(pooled, "[[", "std.error"),
    p.value = sapply(pooled, "[[", "p.value"), conf.low = sapply(pooled, "[[", "conf.low"), conf.high = sapply(pooled, "[[", "conf.high"))
}

# Respondents and rows in the first k experiments, so `scale` multiplies the as-run sample.
respondents_in <- map_int(c(6, 12, 24), \(k) n_distinct(schedules[[1]]$respondent[schedules[[1]]$experiment %in% experiments[1:k]])) |> set_names(c(6, 12, 24))
rows_in <- map_int(c(6, 12, 24), \(k) sum(schedules[[1]]$experiment %in% experiments[1:k])) |> set_names(c(6, 12, 24))

model <- variation_models[1]
scale <- 1
n_experiments <- 24
share <- NA_real_

variation <-
  declare_model(data = filter(schedules[[model]], experiment %in% head(experiments, n_experiments)),
    N = c(respondent = round(scale * respondents_in[[as.character(n_experiments)]])), unique_labels = TRUE, handler = resample_data) +
  declare_inquiry(
    control_pooled = mean(tapply(Y_Z_control - Y_Z_misinformation, experiment, mean, na.rm = TRUE)),
    factcheck_pooled = mean(tapply(Y_Z_factcheck - Y_Z_misinformation, experiment, mean, na.rm = TRUE))
  ) +
  declare_assignment(Z = {
    u <- runif(N)
    p_c <- if (is.na(share)) p_control else share
    p_m <- if (is.na(share)) p_misinformation else (1 - share) / 2
    factor(case_when(u < p_c ~ "control", u < p_c + p_m ~ "misinformation", .default = "factcheck"),
      levels = c("control", "misinformation", "factcheck"))
  }) +
  declare_measurement(
    Zm = relevel(Z, ref = "misinformation"),
    Y = reveal_outcomes(Y ~ Z)
  ) +
  declare_estimator(handler = label_estimator(pool_experiments), experiments = head(experiments, n_experiments), covariates = covariates_adjusted, label = "REML, covariates") +
  declare_estimator(handler = label_estimator(pool_experiments), experiments = head(experiments, n_experiments), covariates = character(0), label = "REML, no covariates") +
  declare_estimator(Y ~ Zm, .method = lm_robust, fixed_effects = ~ experiment, se_type = "HC2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_pooled", "factcheck_pooled"), label = "Fixed effects, HC2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, fixed_effects = ~ experiment, clusters = respondent, se_type = "CR0",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_pooled", "factcheck_pooled"), label = "Fixed effects, clustered")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CE_SIMS", "500"))
by_scale <- redesign(variation, model = variation_models, scale = c(0.25, 0.5, 1, 2))
by_experiments <- redesign(variation, model = variation_models, n_experiments = c(6, 12))
by_share <- redesign(variation, model = variation_models, share = c(0.2, 0.5))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_scale, by_experiments, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = estimator,
    scale = replace_na(scale, 1),
    n_experiments = replace_na(n_experiments, 24),
    n = round(scale * rows_in[as.character(n_experiments)]),
    share = replace_na(share, 1 / 3)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, scale, n_experiments, share, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
