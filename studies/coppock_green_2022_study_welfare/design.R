# Coppock and Green (2022), the welfare wording experiment: the experiment in two samples ----
# `schedules` holds one completed schedule of potential outcomes per model (schedules.R); `model`
# picks one, and redesign() swaps it. 4,063 respondents in the two Lucid samples of Study 2 (the original,
# 1,087, and the replication, 2,976) were each asked whether the government spends too much, about the
# right amount, or too little on welfare, in one of two wordings (`Z`): "aid to the poor" (control) or
# "welfare". Each respondent then answered two items that are the same for everyone: whether the
# government should reduce income inequality and whether Medicaid is a good thing. The three outcomes
# (the paper's Appendix Table C4) are the target question (`welfare_good`, 1 to 3), `gov_reduce_ineq`
# (1 to 7), and `medicaid_good` (0 or 1). The inquiries are the average effect of the welfare wording on
# each outcome in each sample (six, the paper's Table C4) and the replication's effect minus the
# original's on each outcome (three, not reported by the paper). Assignment is simple random assignment
# at one half, decided from the realized arm sizes (assignment_procedure(): 519 and 568 in the original,
# 1,466 and 1,510 in the replication). The wording is crossed with the exemption wording of Study 2
# (`Z_gays`), which is independent of it in the data and not declared. The published estimator is
# lm_robust (HC2) of each outcome on the arm within a sample ("DIM"); the alternative is Lin's adjustment
# for party identification, sex, education, and age ("Lin"). A cross-sample difference is the
# interaction coefficient of one lm_robust with the sample interacted (the two fits' combined HC2
# standard error).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    original_welfare_good = mean(tau_welfare_good[sample == "original"], na.rm = TRUE),
    original_gov_reduce_ineq = mean(tau_gov_reduce_ineq[sample == "original"], na.rm = TRUE),
    original_medicaid_good = mean(tau_medicaid_good[sample == "original"], na.rm = TRUE),
    replication_welfare_good = mean(tau_welfare_good[sample == "replication"], na.rm = TRUE),
    replication_gov_reduce_ineq = mean(tau_gov_reduce_ineq[sample == "replication"], na.rm = TRUE),
    replication_medicaid_good = mean(tau_medicaid_good[sample == "replication"], na.rm = TRUE),
    diff_welfare_good = mean(tau_welfare_good[sample == "replication"], na.rm = TRUE) - mean(tau_welfare_good[sample == "original"], na.rm = TRUE),
    diff_gov_reduce_ineq = mean(tau_gov_reduce_ineq[sample == "replication"], na.rm = TRUE) - mean(tau_gov_reduce_ineq[sample == "original"], na.rm = TRUE),
    diff_medicaid_good = mean(tau_medicaid_good[sample == "replication"], na.rm = TRUE) - mean(tau_medicaid_good[sample == "original"], na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("control", "welfare"))) +
  declare_measurement(
    welfare_good = reveal_outcomes(welfare_good ~ Z),
    gov_reduce_ineq = reveal_outcomes(gov_reduce_ineq ~ Z),
    medicaid_good = reveal_outcomes(medicaid_good ~ Z)
  ) +
  declare_estimator(welfare_good ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zwelfare", inquiry = "original_welfare_good", label = "original_welfare_good DIM") +
  declare_estimator(gov_reduce_ineq ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zwelfare", inquiry = "original_gov_reduce_ineq", label = "original_gov_reduce_ineq DIM") +
  declare_estimator(medicaid_good ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zwelfare", inquiry = "original_medicaid_good", label = "original_medicaid_good DIM") +
  declare_estimator(welfare_good ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zwelfare", inquiry = "replication_welfare_good", label = "replication_welfare_good DIM") +
  declare_estimator(gov_reduce_ineq ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zwelfare", inquiry = "replication_gov_reduce_ineq", label = "replication_gov_reduce_ineq DIM") +
  declare_estimator(medicaid_good ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zwelfare", inquiry = "replication_medicaid_good", label = "replication_medicaid_good DIM") +
  declare_estimator(welfare_good ~ Z * sample, .method = lm_robust,
    term = "Zwelfare:samplereplication", inquiry = "diff_welfare_good", label = "diff_welfare_good DIM") +
  declare_estimator(gov_reduce_ineq ~ Z * sample, .method = lm_robust,
    term = "Zwelfare:samplereplication", inquiry = "diff_gov_reduce_ineq", label = "diff_gov_reduce_ineq DIM") +
  declare_estimator(medicaid_good ~ Z * sample, .method = lm_robust,
    term = "Zwelfare:samplereplication", inquiry = "diff_medicaid_good", label = "diff_medicaid_good DIM") +
  declare_estimator(welfare_good ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zwelfare", inquiry = "original_welfare_good", label = "original_welfare_good Lin") +
  declare_estimator(gov_reduce_ineq ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zwelfare", inquiry = "original_gov_reduce_ineq", label = "original_gov_reduce_ineq Lin") +
  declare_estimator(medicaid_good ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zwelfare", inquiry = "original_medicaid_good", label = "original_medicaid_good Lin") +
  declare_estimator(welfare_good ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zwelfare", inquiry = "replication_welfare_good", label = "replication_welfare_good Lin") +
  declare_estimator(gov_reduce_ineq ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zwelfare", inquiry = "replication_gov_reduce_ineq", label = "replication_gov_reduce_ineq Lin") +
  declare_estimator(medicaid_good ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zwelfare", inquiry = "replication_medicaid_good", label = "replication_medicaid_good Lin")
