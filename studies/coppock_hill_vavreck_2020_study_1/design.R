# Coppock, Hill, and Vavreck (2020), Study 1: 59 advertisement-by-week experiments in the 2016 campaign ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model` picks one, and
# redesign() swaps it. The respondents are the 34,000 completes of 29 weekly waves. Each week is its own
# experiment on a fresh sample: a placebo advertisement (Control), one or two campaign advertisements (`A1`,
# `A2`, and in the first week `A3`, ordered by ad id), and in 17 weeks a "Two Ads" arm that shows both. Each
# campaign advertisement targets one candidate. Its outcome is that candidate's favorability, signed so a
# positive effect means the advertisement did what it was meant to (`T1`, `T2`, `T3` are the outcomes of the
# first, second, and third advertisement of the week). The 59 inquiries are the weighted average effect of an
# advertisement on its own signed outcome among that week's respondents, as the paper's regressions weight
# them. The two pooled inquiries are the average of the 59 true effects and their standard deviation. The
# published estimators are weighted lm_robust (HC2) fits within a week of the target candidate's favorability on
# every campaign advertisement of the week and three covariates; the "Two Ads" arm has no ad id in the
# deposit, so the paper's regressions drop it. The pooled estimators are the random-effects meta-analysis
# of the 59 estimates (DerSimonian-Laird, the published one; REML as an alternative) and the plain mean of the
# 59 estimates. Assignment is complete random assignment within each week, with equal shares over the arms fielded
# (Two Ads takes a double share in the weeks of April 25 to June 6); the realized arm sizes of the deposit's
# Table S3 are within 2.5 points of those shares, and less dispersed than independent draws would give.

# The assignment shares of each week ----
# Rows are weeks in date order, columns the five arms; an arm not fielded that week has probability 0.
arms <- c("Control", "A1", "A2", "A3", "Two")
week_probs <-
  dat |>
  distinct(date, arm) |>
  mutate(
    share = if_else(arm == "Two" & date >= as.Date("2016-04-25") & date <= as.Date("2016-06-06"), 2, 1),
    prob = share / sum(share),
    .by = date
  ) |>
  complete(date, arm, fill = list(prob = 0)) |>
  select(date, arm, prob) |>
  pivot_wider(names_from = arm, values_from = prob) |>
  arrange(date) |>
  select(all_of(arms)) |>
  as.matrix()

# The 59 weighted average effects and their mean and standard deviation (the pooled inquiries) ----
experiment_inquiries <- function(data, experiments) {
  effects <- purrr::map_dbl(seq_len(nrow(experiments)), \(i) {
    e <- experiments[i, ]
    stats::weighted.mean(
      data[[stringr::str_c(e$signed_outcome, "_arm_", e$arm)]] - data[[stringr::str_c(e$signed_outcome, "_arm_Control")]],
      data$weights * (data$date == e$date), na.rm = TRUE)
  })
  data.frame(
    inquiry = c(experiments$experiment, "pooled_mean", "pooled_sd"),
    estimand = c(effects, mean(effects), stats::sd(effects))
  )
}

# Pooling the 59 weekly estimates: refits the weekly regressions and pools them ----
# method "DL" and "REML" are metafor::rma() random effects; "mean" is the unweighted mean of the estimates.
# The second row is the between-experiment standard deviation, with the Q test's p-value for homogeneity.
pool_experiments <- function(data, experiments, method) {
  fits <- purrr::map(seq_len(nrow(experiments)), \(i) {
    e <- experiments[i, ]
    arms <- experiments$arm[experiments$date == e$date]
    d <- data[data$date == e$date & data$arm != "Two", ]
    formula <- stats::reformulate(c(arms, "pid_7_pre", "ideo5_pre", "female_pre"), response = e$signed_outcome)
    fit <- estimatr::lm_robust(formula, data = d, weights = weights, se_type = "HC2")
    c(estimate = unname(stats::coef(fit)[e$arm]), std.error = unname(fit$std.error[e$arm]))
  })
  fits <- do.call(rbind, fits)
  if (method == "mean") {
    return(data.frame(
      term = c("mean", "sd"), inquiry = c("pooled_mean", "pooled_sd"),
      estimate = c(mean(fits[, "estimate"]), stats::sd(fits[, "estimate"])),
      std.error = c(sqrt(sum(fits[, "std.error"]^2)) / nrow(fits), NA_real_), p.value = NA_real_,
      conf.low = c(mean(fits[, "estimate"]) - 1.96 * sqrt(sum(fits[, "std.error"]^2)) / nrow(fits), NA_real_),
      conf.high = c(mean(fits[, "estimate"]) + 1.96 * sqrt(sum(fits[, "std.error"]^2)) / nrow(fits), NA_real_)))
  }
  pooled <- metafor::rma(yi = fits[, "estimate"], sei = fits[, "std.error"], method = method)
  data.frame(
    term = c("mean", "sd"), inquiry = c("pooled_mean", "pooled_sd"),
    estimate = c(as.numeric(pooled$beta), sqrt(pooled$tau2)),
    std.error = c(pooled$se, NA_real_), p.value = c(pooled$pval, pooled$QEp),
    conf.low = c(pooled$ci.lb, NA_real_), conf.high = c(pooled$ci.ub, NA_real_))
}

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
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
  declare_estimator(T1 ~ A1 + A2 + A3 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-03-14" & arm != "Two", term = "A1", inquiry = "2016-03-14_ad4", label = "2016-03-14_ad4") +
  declare_estimator(T2 ~ A1 + A2 + A3 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-03-14" & arm != "Two", term = "A2", inquiry = "2016-03-14_ad5", label = "2016-03-14_ad5") +
  declare_estimator(T3 ~ A1 + A2 + A3 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-03-14" & arm != "Two", term = "A3", inquiry = "2016-03-14_ad6", label = "2016-03-14_ad6") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-03-21" & arm != "Two", term = "A1", inquiry = "2016-03-21_ad8", label = "2016-03-21_ad8") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-03-21" & arm != "Two", term = "A2", inquiry = "2016-03-21_ad9", label = "2016-03-21_ad9") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-03-28" & arm != "Two", term = "A1", inquiry = "2016-03-28_ad11", label = "2016-03-28_ad11") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-03-28" & arm != "Two", term = "A2", inquiry = "2016-03-28_ad12", label = "2016-03-28_ad12") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-05" & arm != "Two", term = "A1", inquiry = "2016-04-05_ad8", label = "2016-04-05_ad8") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-05" & arm != "Two", term = "A2", inquiry = "2016-04-05_ad9", label = "2016-04-05_ad9") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-11" & arm != "Two", term = "A1", inquiry = "2016-04-11_ad17", label = "2016-04-11_ad17") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-11" & arm != "Two", term = "A2", inquiry = "2016-04-11_ad18", label = "2016-04-11_ad18") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-18" & arm != "Two", term = "A1", inquiry = "2016-04-18_ad20", label = "2016-04-18_ad20") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-18" & arm != "Two", term = "A2", inquiry = "2016-04-18_ad21", label = "2016-04-18_ad21") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-25" & arm != "Two", term = "A1", inquiry = "2016-04-25_ad23", label = "2016-04-25_ad23") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-04-25" & arm != "Two", term = "A2", inquiry = "2016-04-25_ad24", label = "2016-04-25_ad24") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-09" & arm != "Two", term = "A1", inquiry = "2016-05-09_ad26", label = "2016-05-09_ad26") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-09" & arm != "Two", term = "A2", inquiry = "2016-05-09_ad27", label = "2016-05-09_ad27") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-16" & arm != "Two", term = "A1", inquiry = "2016-05-16_ad11", label = "2016-05-16_ad11") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-16" & arm != "Two", term = "A2", inquiry = "2016-05-16_ad30", label = "2016-05-16_ad30") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-23" & arm != "Two", term = "A1", inquiry = "2016-05-23_ad8", label = "2016-05-23_ad8") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-23" & arm != "Two", term = "A2", inquiry = "2016-05-23_ad33", label = "2016-05-23_ad33") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-30" & arm != "Two", term = "A1", inquiry = "2016-05-30_ad11", label = "2016-05-30_ad11") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-05-30" & arm != "Two", term = "A2", inquiry = "2016-05-30_ad30", label = "2016-05-30_ad30") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-06-06" & arm != "Two", term = "A1", inquiry = "2016-06-06_ad38", label = "2016-06-06_ad38") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-06-06" & arm != "Two", term = "A2", inquiry = "2016-06-06_ad39", label = "2016-06-06_ad39") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-06-20" & arm != "Two", term = "A1", inquiry = "2016-06-20_ad33", label = "2016-06-20_ad33") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-06-20" & arm != "Two", term = "A2", inquiry = "2016-06-20_ad42", label = "2016-06-20_ad42") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-07-04" & arm != "Two", term = "A1", inquiry = "2016-07-04_ad44", label = "2016-07-04_ad44") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-07-04" & arm != "Two", term = "A2", inquiry = "2016-07-04_ad45", label = "2016-07-04_ad45") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-07-18" & arm != "Two", term = "A1", inquiry = "2016-07-18_ad47", label = "2016-07-18_ad47") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-07-18" & arm != "Two", term = "A2", inquiry = "2016-07-18_ad48", label = "2016-07-18_ad48") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-01" & arm != "Two", term = "A1", inquiry = "2016-08-01_ad50", label = "2016-08-01_ad50") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-01" & arm != "Two", term = "A2", inquiry = "2016-08-01_ad51", label = "2016-08-01_ad51") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-15" & arm != "Two", term = "A1", inquiry = "2016-08-15_ad47", label = "2016-08-15_ad47") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-15" & arm != "Two", term = "A2", inquiry = "2016-08-15_ad54", label = "2016-08-15_ad54") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-22" & arm != "Two", term = "A1", inquiry = "2016-08-22_ad56", label = "2016-08-22_ad56") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-22" & arm != "Two", term = "A2", inquiry = "2016-08-22_ad57", label = "2016-08-22_ad57") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-29" & arm != "Two", term = "A1", inquiry = "2016-08-29_ad58", label = "2016-08-29_ad58") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-08-29" & arm != "Two", term = "A2", inquiry = "2016-08-29_ad59", label = "2016-08-29_ad59") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-05" & arm != "Two", term = "A1", inquiry = "2016-09-05_ad60", label = "2016-09-05_ad60") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-05" & arm != "Two", term = "A2", inquiry = "2016-09-05_ad99", label = "2016-09-05_ad99") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-12" & arm != "Two", term = "A1", inquiry = "2016-09-12_ad61", label = "2016-09-12_ad61") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-12" & arm != "Two", term = "A2", inquiry = "2016-09-12_ad62", label = "2016-09-12_ad62") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-19" & arm != "Two", term = "A1", inquiry = "2016-09-19_ad74", label = "2016-09-19_ad74") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-19" & arm != "Two", term = "A2", inquiry = "2016-09-19_ad75", label = "2016-09-19_ad75") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-26" & arm != "Two", term = "A1", inquiry = "2016-09-26_ad63", label = "2016-09-26_ad63") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-09-26" & arm != "Two", term = "A2", inquiry = "2016-09-26_ad64", label = "2016-09-26_ad64") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-03" & arm != "Two", term = "A1", inquiry = "2016-10-03_ad65", label = "2016-10-03_ad65") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-03" & arm != "Two", term = "A2", inquiry = "2016-10-03_ad66", label = "2016-10-03_ad66") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-10" & arm != "Two", term = "A1", inquiry = "2016-10-10_ad8", label = "2016-10-10_ad8") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-10" & arm != "Two", term = "A2", inquiry = "2016-10-10_ad63", label = "2016-10-10_ad63") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-17" & arm != "Two", term = "A1", inquiry = "2016-10-17_ad67", label = "2016-10-17_ad67") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-17" & arm != "Two", term = "A2", inquiry = "2016-10-17_ad68", label = "2016-10-17_ad68") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-24" & arm != "Two", term = "A1", inquiry = "2016-10-24_ad69", label = "2016-10-24_ad69") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-24" & arm != "Two", term = "A2", inquiry = "2016-10-24_ad70", label = "2016-10-24_ad70") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-31" & arm != "Two", term = "A1", inquiry = "2016-10-31_ad71", label = "2016-10-31_ad71") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-10-31" & arm != "Two", term = "A2", inquiry = "2016-10-31_ad72", label = "2016-10-31_ad72") +
  declare_estimator(T1 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-11-07" & arm != "Two", term = "A1", inquiry = "2016-11-07_ad76", label = "2016-11-07_ad76") +
  declare_estimator(T2 ~ A1 + A2 + pid_7_pre + ideo5_pre + female_pre, .method = lm_robust, weights = weights, se_type = "HC2", subset = date == "2016-11-07" & arm != "Two", term = "A2", inquiry = "2016-11-07_ad77", label = "2016-11-07_ad77") +
  declare_estimator(handler = label_estimator(pool_experiments), experiments = !!experiments, method = "DL", label = "Pooled, DL") +
  declare_estimator(handler = label_estimator(pool_experiments), experiments = !!experiments, method = "REML", label = "Pooled, REML") +
  declare_estimator(handler = label_estimator(pool_experiments), experiments = !!experiments, method = "mean", label = "Pooled, mean")
