# Coppock, Gross, Porter, Thorson, and Wood (2023), Study 1: 24 fact-check experiments ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. The unit is a respondent-topic row: 17,629 respondents each saw
# three topics, and each topic is its own experiment (`experiment`, a panel by topic; 24 in all),
# with three arms: control, misinformation, and misinformation followed by a fact-check. The outcome
# is belief certainty in the false claim, 0 to 100. The paper's two contrasts, in every experiment,
# are misinformation against control (the "misinformation effect") and the fact-check against
# misinformation (the "correction effect"). Its regressions take misinformation as the reference arm,
# so the coefficient on control is control minus misinformation and the paper flips its sign; the
# inquiries here keep the regression's sign (`control_*` is control minus misinformation, minus the
# paper's misinformation effect; `factcheck_*` is fact-check minus misinformation, the correction effect).
# The paper pools the 24 estimates of each contrast with a random-effects meta-analysis (REML), so the
# pooled inquiry is the average of the 24 experiments' effects, each experiment weighted equally.
# Each respondent-topic row is assigned by an independent draw over the three arms, with probabilities
# 1/3 each except Panel 5, topic 2 (0.4, 0.2, 0.4); assignment is independent across a respondent's
# three topics.

experiments <- c("p1L_1", "p1L_2", "p1L_3", "p1M_1", "p1M_2", "p1M_3", "p2M_1", "p2M_2", "p2M_3", "p3L_1", "p3L_2", "p3L_3", "p4M_1", "p4M_2", "p4M_3", "p5L_1", "p5L_2", "p5L_3", "p6M_1", "p6M_2", "p6M_3", "p7L_1", "p7L_2", "p7L_3")
covariates_adjusted <- c("lucid_pid_7n", "lucid_age", "lucid_race", "lucid_hhin", "political_knowledge_pre", "political_interest_pre", "cognitive_reflection_pre", "need_for_cognition_pre", "extraversion_pre", "agreeableness_pre", "conscientiousness_pre", "emotional_stability_pre", "openness_to_experience_pre")

# One random-effects meta-analysis (REML) of the 24 per-experiment regressions, each fit as the paper
# fits it: the outcome on the arm (misinformation is the reference), HC2 standard errors, with the
# published covariates or without. Returns one row per contrast. No stock estimator meta-analyzes
# regressions fit to different subsets, so this one is a function: every call is namespaced, and it is
# passed by object (see the guide's traps).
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

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    control_p1L_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p1L_1"], na.rm = TRUE),
    factcheck_p1L_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p1L_1"], na.rm = TRUE),
    control_p1L_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p1L_2"], na.rm = TRUE),
    factcheck_p1L_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p1L_2"], na.rm = TRUE),
    control_p1L_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p1L_3"], na.rm = TRUE),
    factcheck_p1L_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p1L_3"], na.rm = TRUE),
    control_p1M_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p1M_1"], na.rm = TRUE),
    factcheck_p1M_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p1M_1"], na.rm = TRUE),
    control_p1M_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p1M_2"], na.rm = TRUE),
    factcheck_p1M_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p1M_2"], na.rm = TRUE),
    control_p1M_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p1M_3"], na.rm = TRUE),
    factcheck_p1M_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p1M_3"], na.rm = TRUE),
    control_p2M_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p2M_1"], na.rm = TRUE),
    factcheck_p2M_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p2M_1"], na.rm = TRUE),
    control_p2M_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p2M_2"], na.rm = TRUE),
    factcheck_p2M_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p2M_2"], na.rm = TRUE),
    control_p2M_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p2M_3"], na.rm = TRUE),
    factcheck_p2M_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p2M_3"], na.rm = TRUE),
    control_p3L_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p3L_1"], na.rm = TRUE),
    factcheck_p3L_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p3L_1"], na.rm = TRUE),
    control_p3L_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p3L_2"], na.rm = TRUE),
    factcheck_p3L_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p3L_2"], na.rm = TRUE),
    control_p3L_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p3L_3"], na.rm = TRUE),
    factcheck_p3L_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p3L_3"], na.rm = TRUE),
    control_p4M_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p4M_1"], na.rm = TRUE),
    factcheck_p4M_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p4M_1"], na.rm = TRUE),
    control_p4M_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p4M_2"], na.rm = TRUE),
    factcheck_p4M_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p4M_2"], na.rm = TRUE),
    control_p4M_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p4M_3"], na.rm = TRUE),
    factcheck_p4M_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p4M_3"], na.rm = TRUE),
    control_p5L_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p5L_1"], na.rm = TRUE),
    factcheck_p5L_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p5L_1"], na.rm = TRUE),
    control_p5L_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p5L_2"], na.rm = TRUE),
    factcheck_p5L_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p5L_2"], na.rm = TRUE),
    control_p5L_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p5L_3"], na.rm = TRUE),
    factcheck_p5L_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p5L_3"], na.rm = TRUE),
    control_p6M_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p6M_1"], na.rm = TRUE),
    factcheck_p6M_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p6M_1"], na.rm = TRUE),
    control_p6M_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p6M_2"], na.rm = TRUE),
    factcheck_p6M_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p6M_2"], na.rm = TRUE),
    control_p6M_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p6M_3"], na.rm = TRUE),
    factcheck_p6M_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p6M_3"], na.rm = TRUE),
    control_p7L_1 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p7L_1"], na.rm = TRUE),
    factcheck_p7L_1 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p7L_1"], na.rm = TRUE),
    control_p7L_2 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p7L_2"], na.rm = TRUE),
    factcheck_p7L_2 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p7L_2"], na.rm = TRUE),
    control_p7L_3 = mean((Y_Z_control - Y_Z_misinformation)[experiment == "p7L_3"], na.rm = TRUE),
    factcheck_p7L_3 = mean((Y_Z_factcheck - Y_Z_misinformation)[experiment == "p7L_3"], na.rm = TRUE),
    control_pooled = mean(tapply(Y_Z_control - Y_Z_misinformation, experiment, mean, na.rm = TRUE)),
    factcheck_pooled = mean(tapply(Y_Z_factcheck - Y_Z_misinformation, experiment, mean, na.rm = TRUE))
  ) +
  declare_assignment(Z = {
    u <- runif(N)
    factor(case_when(u < p_control ~ "control", u < p_control + p_misinformation ~ "misinformation", .default = "factcheck"),
      levels = c("control", "misinformation", "factcheck"))
  }) +
  declare_measurement(
    Zm = relevel(Z, ref = "misinformation"),
    Y = reveal_outcomes(Y ~ Z)
  ) +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p1L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1L_1", "factcheck_p1L_1"), label = "DIM, p1L_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p1L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1L_2", "factcheck_p1L_2"), label = "DIM, p1L_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p1L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1L_3", "factcheck_p1L_3"), label = "DIM, p1L_3") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p1M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1M_1", "factcheck_p1M_1"), label = "DIM, p1M_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p1M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1M_2", "factcheck_p1M_2"), label = "DIM, p1M_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p1M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1M_3", "factcheck_p1M_3"), label = "DIM, p1M_3") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p2M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p2M_1", "factcheck_p2M_1"), label = "DIM, p2M_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p2M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p2M_2", "factcheck_p2M_2"), label = "DIM, p2M_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p2M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p2M_3", "factcheck_p2M_3"), label = "DIM, p2M_3") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p3L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p3L_1", "factcheck_p3L_1"), label = "DIM, p3L_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p3L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p3L_2", "factcheck_p3L_2"), label = "DIM, p3L_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p3L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p3L_3", "factcheck_p3L_3"), label = "DIM, p3L_3") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p4M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p4M_1", "factcheck_p4M_1"), label = "DIM, p4M_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p4M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p4M_2", "factcheck_p4M_2"), label = "DIM, p4M_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p4M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p4M_3", "factcheck_p4M_3"), label = "DIM, p4M_3") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p5L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p5L_1", "factcheck_p5L_1"), label = "DIM, p5L_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p5L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p5L_2", "factcheck_p5L_2"), label = "DIM, p5L_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p5L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p5L_3", "factcheck_p5L_3"), label = "DIM, p5L_3") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p6M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p6M_1", "factcheck_p6M_1"), label = "DIM, p6M_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p6M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p6M_2", "factcheck_p6M_2"), label = "DIM, p6M_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p6M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p6M_3", "factcheck_p6M_3"), label = "DIM, p6M_3") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p7L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p7L_1", "factcheck_p7L_1"), label = "DIM, p7L_1") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p7L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p7L_2", "factcheck_p7L_2"), label = "DIM, p7L_2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, se_type = "HC2", subset = experiment == "p7L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p7L_3", "factcheck_p7L_3"), label = "DIM, p7L_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p1L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1L_1", "factcheck_p1L_1"), label = "Covariates, p1L_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p1L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1L_2", "factcheck_p1L_2"), label = "Covariates, p1L_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p1L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1L_3", "factcheck_p1L_3"), label = "Covariates, p1L_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p1M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1M_1", "factcheck_p1M_1"), label = "Covariates, p1M_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p1M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1M_2", "factcheck_p1M_2"), label = "Covariates, p1M_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p1M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p1M_3", "factcheck_p1M_3"), label = "Covariates, p1M_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p2M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p2M_1", "factcheck_p2M_1"), label = "Covariates, p2M_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p2M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p2M_2", "factcheck_p2M_2"), label = "Covariates, p2M_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p2M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p2M_3", "factcheck_p2M_3"), label = "Covariates, p2M_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p3L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p3L_1", "factcheck_p3L_1"), label = "Covariates, p3L_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p3L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p3L_2", "factcheck_p3L_2"), label = "Covariates, p3L_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p3L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p3L_3", "factcheck_p3L_3"), label = "Covariates, p3L_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p4M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p4M_1", "factcheck_p4M_1"), label = "Covariates, p4M_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p4M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p4M_2", "factcheck_p4M_2"), label = "Covariates, p4M_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p4M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p4M_3", "factcheck_p4M_3"), label = "Covariates, p4M_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p5L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p5L_1", "factcheck_p5L_1"), label = "Covariates, p5L_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p5L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p5L_2", "factcheck_p5L_2"), label = "Covariates, p5L_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p5L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p5L_3", "factcheck_p5L_3"), label = "Covariates, p5L_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p6M_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p6M_1", "factcheck_p6M_1"), label = "Covariates, p6M_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p6M_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p6M_2", "factcheck_p6M_2"), label = "Covariates, p6M_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p6M_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p6M_3", "factcheck_p6M_3"), label = "Covariates, p6M_3") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p7L_1",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p7L_1", "factcheck_p7L_1"), label = "Covariates, p7L_1") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p7L_2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p7L_2", "factcheck_p7L_2"), label = "Covariates, p7L_2") +
  declare_estimator(Y ~ Zm + lucid_pid_7n + lucid_age + lucid_race + lucid_hhin + political_knowledge_pre + political_interest_pre + cognitive_reflection_pre + need_for_cognition_pre + extraversion_pre + agreeableness_pre + conscientiousness_pre + emotional_stability_pre + openness_to_experience_pre, .method = lm_robust, se_type = "HC2", subset = experiment == "p7L_3",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_p7L_3", "factcheck_p7L_3"), label = "Covariates, p7L_3") +
  declare_estimator(handler = label_estimator(pool_experiments), experiments = experiments, covariates = covariates_adjusted, label = "REML, covariates") +
  declare_estimator(handler = label_estimator(pool_experiments), experiments = experiments, covariates = character(0), label = "REML, no covariates") +
  declare_estimator(Y ~ Zm, .method = lm_robust, fixed_effects = ~ experiment, se_type = "HC2",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_pooled", "factcheck_pooled"), label = "Fixed effects, HC2") +
  declare_estimator(Y ~ Zm, .method = lm_robust, fixed_effects = ~ experiment, clusters = respondent, se_type = "CR0",
    term = c("Zmcontrol", "Zmfactcheck"), inquiry = c("control_pooled", "factcheck_pooled"), label = "Fixed effects, clustered")
