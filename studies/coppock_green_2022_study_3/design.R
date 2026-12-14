# Coppock and Green (2022), Study 3 (inequality information): the experiment in two samples ----
# `schedules` holds one completed schedule of potential outcomes per model (schedules.R); `model`
# picks one, and redesign() swaps it. 2,207 respondents in two surveys read information about income
# inequality and answered a manipulation check (`manip`, whether inequality has grown, 0 or 1) and the
# economic system justification index (`esj`, in standard units). The original (Trump and White's TESS
# survey, 1,020 respondents) assigned each respondent to a control passage or the inequality
# information (`Z`: control or treatment); the replication (the paper's Lucid run, 1,187) added a
# pure control, which sees neither passage. In the original only a random third were asked the
# justification item (the deposit's question version 3), so `esj` is NA for the other 684 in every
# schedule; that second randomization is held at its realized value. The inquiries are the information's
# average effect on each outcome in each sample (the paper's Table 3), the pure control's effect on each
# outcome in the replication (also Table 3), and the replication's information effect minus the
# original's (not reported by the paper). Assignment: the original is complete random assignment of
# 1,020 respondents to two arms (510 each); the replication is simple random assignment at the realized
# shares (the equal-thirds chi-square is 11.8 on 2 df, so the sizes are not those of equal shares),
# decided from the realized arm sizes (assignment_procedure()). The published estimator is lm_robust
# (HC2) of each outcome on the arm within a sample ("DIM"); the alternative is Lin's adjustment for party
# identification, sex, education, and age ("Lin"). The cross-sample difference is the interaction
# coefficient of one lm_robust with the sample interacted, on the control and information arms.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    original_manip = mean(tau_manip[sample == "original"], na.rm = TRUE),
    original_esj = mean(tau_esj[sample == "original"], na.rm = TRUE),
    replication_manip = mean(tau_manip[sample == "replication"], na.rm = TRUE),
    replication_esj = mean(tau_esj[sample == "replication"], na.rm = TRUE),
    pure_manip = mean(tau_pure_manip[sample == "replication"], na.rm = TRUE),
    pure_esj = mean(tau_pure_esj[sample == "replication"], na.rm = TRUE),
    diff_manip = mean(tau_manip[sample == "replication"], na.rm = TRUE) - mean(tau_manip[sample == "original"], na.rm = TRUE),
    diff_esj = mean(tau_esj[sample == "replication"], na.rm = TRUE) - mean(tau_esj[sample == "original"], na.rm = TRUE)
  ) +
  declare_assignment(
    Z = {
      arm <- rep(NA_character_, N)
      arm[sample == "original"] <- as.character(complete_ra(sum(sample == "original"), conditions = c("control", "treatment")))
      arm[sample == "replication"] <- as.character(simple_ra(sum(sample == "replication"), prob_each = c(343, 438, 406) / 1187,
        conditions = c("control", "treatment", "pure_control")))
      factor(arm, levels = c("control", "treatment", "pure_control"))
    }
  ) +
  declare_measurement(
    manip = reveal_outcomes(manip ~ Z),
    esj = reveal_outcomes(esj ~ Z)
  ) +
  declare_estimator(manip ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Ztreatment", inquiry = "original_manip", label = "original_manip DIM") +
  declare_estimator(esj ~ Z, .method = lm_robust, subset = sample == "original",
    term = "Ztreatment", inquiry = "original_esj", label = "original_esj DIM") +
  declare_estimator(manip ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Ztreatment", inquiry = "replication_manip", label = "replication_manip DIM") +
  declare_estimator(esj ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Ztreatment", inquiry = "replication_esj", label = "replication_esj DIM") +
  declare_estimator(manip ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zpure_control", inquiry = "pure_manip", label = "pure_manip DIM") +
  declare_estimator(esj ~ Z, .method = lm_robust, subset = sample == "replication",
    term = "Zpure_control", inquiry = "pure_esj", label = "pure_esj DIM") +
  declare_estimator(manip ~ Z * sample, .method = lm_robust, subset = Z != "pure_control",
    term = "Ztreatment:samplereplication", inquiry = "diff_manip", label = "diff_manip DIM") +
  declare_estimator(esj ~ Z * sample, .method = lm_robust, subset = Z != "pure_control",
    term = "Ztreatment:samplereplication", inquiry = "diff_esj", label = "diff_esj DIM") +
  declare_estimator(manip ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Ztreatment", inquiry = "original_manip", label = "original_manip Lin") +
  declare_estimator(esj ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "original",
    term = "Ztreatment", inquiry = "original_esj", label = "original_esj Lin") +
  declare_estimator(manip ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Ztreatment", inquiry = "replication_manip", label = "replication_manip Lin") +
  declare_estimator(esj ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Ztreatment", inquiry = "replication_esj", label = "replication_esj Lin") +
  declare_estimator(manip ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zpure_control", inquiry = "pure_manip", label = "pure_manip Lin") +
  declare_estimator(esj ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = sample == "replication",
    term = "Zpure_control", inquiry = "pure_esj", label = "pure_esj Lin")
