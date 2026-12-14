# Coppock and Green (2022), Study 4 (the consistency correction): the correction experiment in two samples ----
# `schedules` holds one completed schedule of potential outcomes per model (schedules.R); `model`
# picks one, and redesign() swaps it. 4,039 respondents in two Lucid samples (the original, 1,087, and the
# replication, 2,952) were each assigned, with probability one half, to a correction of an
# inconsistency in their stated preferences or to a control (independently of the other experiments
# in the survey). The correction can matter only to a respondent who is screened in by two
# pre-treatment answers that conflict (`screened`: smaller government with more education spending, or
# larger government with less), 327 original and 720 replication respondents. The outcome is average
# federal spending preferences (`spend`, on [-1, 1]). The inquiries are defined on the screened
# respondents, split by the government-size answer (`gov`), where the correction should push spending
# in opposite directions: the average effect in each sample by group (four inquiries, the paper's
# Table 4) and the replication's minus the original's in each group (two). Assignment covered
# everyone and the analysis subsets: the screened group's arm sizes are random (realized shares 0.483
# and 0.506 treated in the two samples), because the screen does not enter the assignment. The published
# estimator is lm_robust (HC2) of spending on the correction within each sample and group
# ("DIM"); the alternative is Lin's covariate adjustment on party identification and
# education ("Lin"). The difference between samples is the interaction coefficient of one regression
# with the sample interacted (same HC2 standard error as the two fits combined). The assignment
# is simple random assignment at one half, decided from those realized shares (the procedure is not documented).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    original_small = mean(tau[sample == "original" & screened == 1 & gov == "small"], na.rm = TRUE),
    original_large = mean(tau[sample == "original" & screened == 1 & gov == "large"], na.rm = TRUE),
    replication_small = mean(tau[sample == "replication" & screened == 1 & gov == "small"], na.rm = TRUE),
    replication_large = mean(tau[sample == "replication" & screened == 1 & gov == "large"], na.rm = TRUE),
    diff_small = mean(tau[sample == "replication" & screened == 1 & gov == "small"], na.rm = TRUE) -
      mean(tau[sample == "original" & screened == 1 & gov == "small"], na.rm = TRUE),
    diff_large = mean(tau[sample == "replication" & screened == 1 & gov == "large"], na.rm = TRUE) -
      mean(tau[sample == "original" & screened == 1 & gov == "large"], na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("control", "correction"))) +
  declare_measurement(spend = reveal_outcomes(spend ~ Z)) +
  declare_estimator(spend ~ Z, .method = lm_robust, subset = sample == "original" & screened == 1 & gov == "small",
    term = "Zcorrection", inquiry = "original_small", label = "DIM, original small") +
  declare_estimator(spend ~ Z, .method = lm_robust, subset = sample == "original" & screened == 1 & gov == "large",
    term = "Zcorrection", inquiry = "original_large", label = "DIM, original large") +
  declare_estimator(spend ~ Z, .method = lm_robust, subset = sample == "replication" & screened == 1 & gov == "small",
    term = "Zcorrection", inquiry = "replication_small", label = "DIM, replication small") +
  declare_estimator(spend ~ Z, .method = lm_robust, subset = sample == "replication" & screened == 1 & gov == "large",
    term = "Zcorrection", inquiry = "replication_large", label = "DIM, replication large") +
  declare_estimator(spend ~ Z * sample, .method = lm_robust, subset = screened == 1 & gov == "small",
    term = "Zcorrection:samplereplication", inquiry = "diff_small", label = "DIM, difference small") +
  declare_estimator(spend ~ Z * sample, .method = lm_robust, subset = screened == 1 & gov == "large",
    term = "Zcorrection:samplereplication", inquiry = "diff_large", label = "DIM, difference large") +
  declare_estimator(spend ~ Z, .method = lm_lin, covariates = ~ pid_7 + educ_5, subset = sample == "original" & screened == 1 & gov == "small",
    term = "Zcorrection", inquiry = "original_small", label = "Lin, original small") +
  declare_estimator(spend ~ Z, .method = lm_lin, covariates = ~ pid_7 + educ_5, subset = sample == "original" & screened == 1 & gov == "large",
    term = "Zcorrection", inquiry = "original_large", label = "Lin, original large") +
  declare_estimator(spend ~ Z, .method = lm_lin, covariates = ~ pid_7 + educ_5, subset = sample == "replication" & screened == 1 & gov == "small",
    term = "Zcorrection", inquiry = "replication_small", label = "Lin, replication small") +
  declare_estimator(spend ~ Z, .method = lm_lin, covariates = ~ pid_7 + educ_5, subset = sample == "replication" & screened == 1 & gov == "large",
    term = "Zcorrection", inquiry = "replication_large", label = "Lin, replication large")
