# Coppock, Green, and Porter (2026), field experiment: the two partner organizations ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. The unit of assignment is the household and the
# unit of measurement is the person. The inquiry is the average effect on the people who answered
# the follow-up survey, pooled across the two organizations. Assignment is blocked and clustered:
# households are assigned within the fielded blocks, every person inheriting their household's
# arm, at probability 0.5 in every block. Every estimator clusters on the household with Stata
# small-sample standard errors, as the published ones do.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_party_id = mean(party_id_Z_treatment - party_id_Z_control, na.rm = TRUE),
    ATE_evaluation = mean(evaluation_Z_treatment - evaluation_Z_control, na.rm = TRUE),
    ATE_identification = mean(identification_Z_treatment - identification_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(Z = block_and_cluster_ra(blocks = blocks, clusters = hhid_anon, prob = 0.5, conditions = c("control", "treatment"))) +
  declare_measurement(
    party_id = reveal_outcomes(party_id ~ Z),
    evaluation = reveal_outcomes(evaluation ~ Z),
    identification = reveal_outcomes(identification ~ Z)
  ) +
  declare_estimator(party_id ~ Z + pid_3_pre_nona + org, .method = lm_robust, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_party_id", label = "Published party_id") +
  declare_estimator(party_id ~ Z, .method = lm_robust, fixed_effects = ~blocks_after_attrition, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_party_id", label = "Block FE party_id") +
  declare_estimator(party_id ~ Z + pid_3_pre_nona + org + identification_pre + identification_pre_missing, .method = lm_robust,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_party_id", label = "OLS pre party_id") +
  declare_estimator(party_id ~ Z, .method = lm_lin, covariates = ~ org2 + democrat + independent + republican + identification_pre + identification_pre_missing,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_party_id", label = "Lin party_id") +
  declare_estimator(evaluation ~ Z + pid_3_pre_nona + org, .method = lm_robust, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_evaluation", label = "Published evaluation") +
  declare_estimator(evaluation ~ Z, .method = lm_robust, fixed_effects = ~blocks_after_attrition, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_evaluation", label = "Block FE evaluation") +
  declare_estimator(evaluation ~ Z + pid_3_pre_nona + org + evaluation_pre + evaluation_pre_missing, .method = lm_robust,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_evaluation", label = "OLS pre evaluation") +
  declare_estimator(evaluation ~ Z, .method = lm_lin, covariates = ~ org2 + democrat + independent + republican + evaluation_pre + evaluation_pre_missing,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_evaluation", label = "Lin evaluation") +
  declare_estimator(identification ~ Z + pid_3_pre_nona + org, .method = lm_robust, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_identification", label = "Published identification") +
  declare_estimator(identification ~ Z, .method = lm_robust, fixed_effects = ~blocks_after_attrition, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_identification", label = "Block FE identification") +
  declare_estimator(identification ~ Z + pid_3_pre_nona + org + identification_pre + identification_pre_missing, .method = lm_robust,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_identification", label = "OLS pre identification") +
  declare_estimator(identification ~ Z, .method = lm_lin, covariates = ~ org2 + democrat + independent + republican + identification_pre + identification_pre_missing,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_identification", label = "Lin identification")
