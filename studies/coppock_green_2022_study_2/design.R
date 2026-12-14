# Coppock and Green (2022), Study 2 (the religious exemption prime): the experiment in two samples ----
# `schedules` holds one completed schedule of potential outcomes per model (schedules.R); `model`
# picks one, and redesign() swaps it. 4,063 respondents in two Lucid samples (the original, 1,087,
# and the replication, 2,976) were each asked whether employers may refuse to hire gay men and
# lesbians for religious reasons, in one of two wordings (`Z`): the neutral wording (control) or
# the wording that invokes religious conviction (exemption). Each respondent then answered four
# church-state items, the same for everyone. The five outcomes (the paper's Table 2) are the target
# question (`employers`, 1 to 7), whether local officials may decline to issue marriage licenses
# (`officials`, 0 or 1), support for a marriage amendment (`ssm_amend`), prayer at football games
# (`prayer`), and support for a prayer amendment (`prayer_amend`), each 1 to 7. The inquiries are
# the average effect of the exemption wording on each outcome in each sample (ten, the paper's
# Table 2) and the replication's effect minus the original's on each outcome (five, not reported
# by the paper). Assignment is simple random assignment at one half, decided from the realized arm
# sizes (assignment_procedure(): chi-square 1.43 on 2 df, lower tail 0.51; 563 and 524 in the
# original, 1,493 and 1,483 in the replication). The published estimator is lm_robust (HC2) of
# each outcome on the arm within a sample ("DIM"); the alternative is Lin's adjustment for party
# identification, sex, education, and age ("Lin"). A cross-sample difference is the interaction
# coefficient of one lm_robust with the sample interacted (the two fits' combined HC2 standard
# error).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    original_employers = mean(tau_employers[sample == "original"], na.rm = TRUE),
    original_officials = mean(tau_officials[sample == "original"], na.rm = TRUE),
    original_ssm_amend = mean(tau_ssm_amend[sample == "original"], na.rm = TRUE),
    original_prayer = mean(tau_prayer[sample == "original"], na.rm = TRUE),
    original_prayer_amend = mean(tau_prayer_amend[sample == "original"], na.rm = TRUE),
    replication_employers = mean(tau_employers[sample == "replication"], na.rm = TRUE),
    replication_officials = mean(tau_officials[sample == "replication"], na.rm = TRUE),
    replication_ssm_amend = mean(tau_ssm_amend[sample == "replication"], na.rm = TRUE),
    replication_prayer = mean(tau_prayer[sample == "replication"], na.rm = TRUE),
    replication_prayer_amend = mean(tau_prayer_amend[sample == "replication"], na.rm = TRUE),
    diff_employers = mean(tau_employers[sample == "replication"], na.rm = TRUE) - mean(tau_employers[sample == "original"], na.rm = TRUE),
    diff_officials = mean(tau_officials[sample == "replication"], na.rm = TRUE) - mean(tau_officials[sample == "original"], na.rm = TRUE),
    diff_ssm_amend = mean(tau_ssm_amend[sample == "replication"], na.rm = TRUE) - mean(tau_ssm_amend[sample == "original"], na.rm = TRUE),
    diff_prayer = mean(tau_prayer[sample == "replication"], na.rm = TRUE) - mean(tau_prayer[sample == "original"], na.rm = TRUE),
    diff_prayer_amend = mean(tau_prayer_amend[sample == "replication"], na.rm = TRUE) - mean(tau_prayer_amend[sample == "original"], na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("control", "exemption"))) +
  declare_measurement(
    employers = reveal_outcomes(employers ~ Z),
    officials = reveal_outcomes(officials ~ Z),
    ssm_amend = reveal_outcomes(ssm_amend ~ Z),
    prayer = reveal_outcomes(prayer ~ Z),
    prayer_amend = reveal_outcomes(prayer_amend ~ Z)
  ) +
  declare_estimator(employers ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zexemption", inquiry = "original_employers", label = "original_employers DIM") +
  declare_estimator(officials ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zexemption", inquiry = "original_officials", label = "original_officials DIM") +
  declare_estimator(ssm_amend ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zexemption", inquiry = "original_ssm_amend", label = "original_ssm_amend DIM") +
  declare_estimator(prayer ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zexemption", inquiry = "original_prayer", label = "original_prayer DIM") +
  declare_estimator(prayer_amend ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Zexemption", inquiry = "original_prayer_amend", label = "original_prayer_amend DIM") +
  declare_estimator(employers ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_employers", label = "replication_employers DIM") +
  declare_estimator(officials ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_officials", label = "replication_officials DIM") +
  declare_estimator(ssm_amend ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_ssm_amend", label = "replication_ssm_amend DIM") +
  declare_estimator(prayer ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_prayer", label = "replication_prayer DIM") +
  declare_estimator(prayer_amend ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_prayer_amend", label = "replication_prayer_amend DIM") +
  declare_estimator(employers ~ Z * sample, .method = lm_robust,
    term = "Zexemption:samplereplication", inquiry = "diff_employers", label = "diff_employers DIM") +
  declare_estimator(officials ~ Z * sample, .method = lm_robust,
    term = "Zexemption:samplereplication", inquiry = "diff_officials", label = "diff_officials DIM") +
  declare_estimator(ssm_amend ~ Z * sample, .method = lm_robust,
    term = "Zexemption:samplereplication", inquiry = "diff_ssm_amend", label = "diff_ssm_amend DIM") +
  declare_estimator(prayer ~ Z * sample, .method = lm_robust,
    term = "Zexemption:samplereplication", inquiry = "diff_prayer", label = "diff_prayer DIM") +
  declare_estimator(prayer_amend ~ Z * sample, .method = lm_robust,
    term = "Zexemption:samplereplication", inquiry = "diff_prayer_amend", label = "diff_prayer_amend DIM") +
  declare_estimator(employers ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zexemption", inquiry = "original_employers", label = "original_employers Lin") +
  declare_estimator(officials ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zexemption", inquiry = "original_officials", label = "original_officials Lin") +
  declare_estimator(ssm_amend ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zexemption", inquiry = "original_ssm_amend", label = "original_ssm_amend Lin") +
  declare_estimator(prayer ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zexemption", inquiry = "original_prayer", label = "original_prayer Lin") +
  declare_estimator(prayer_amend ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Zexemption", inquiry = "original_prayer_amend", label = "original_prayer_amend Lin") +
  declare_estimator(employers ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_employers", label = "replication_employers Lin") +
  declare_estimator(officials ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_officials", label = "replication_officials Lin") +
  declare_estimator(ssm_amend ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_ssm_amend", label = "replication_ssm_amend Lin") +
  declare_estimator(prayer ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_prayer", label = "replication_prayer Lin") +
  declare_estimator(prayer_amend ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zexemption", inquiry = "replication_prayer_amend", label = "replication_prayer_amend Lin")
