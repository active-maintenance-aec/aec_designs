# Guess and Coppock (2020), Study 1: counter-attitudinal information about gun control ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Three arms: control (no article), positive information (an
# article for gun control), and negative information (an article against it). Two outcomes, both
# measured in a pre-treatment wave and again after treatment: support for gun control (W2_Q1,
# binary) and a composite scale of four items (W2_scale). The paper's inquiries are conditional
# average effects among opponents and proponents, the groups defined by the pre-treatment support
# item (`pro`): each information arm against control, for each outcome, so eight inquiries. All are
# weighted by the wave 2 weight (weight2), as the paper's regressions are. The published
# estimators are weighted lm_robust (HC2) fits of the outcome on the arm within each group, alone
# ("DIM") and with the demographic, party, and ideology covariates ("Covariates"); neither adjusts
# for the pre-treatment outcome, which the paper uses only to define the groups. Two alternatives
# adjust for the pre-treatment scale ("W1", and "Covariates + W1"). Each regression fits all three
# arms, as in the paper, so one step per outcome, group, and method returns both arms' effects (its
# `term` picks each arm for its inquiry), and the label's stem before the comma names the method. Respondents are assigned by independent draws
# over the three arms (arm sizes 730, 702, and 690; the procedure is not documented).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    scale_pos_opponent = weighted.mean(W2_scale_Z_pro_information - W2_scale_Z_control, weight2 * (pro == 0), na.rm = TRUE),
    scale_pos_proponent = weighted.mean(W2_scale_Z_pro_information - W2_scale_Z_control, weight2 * (pro == 1), na.rm = TRUE),
    scale_neg_opponent = weighted.mean(W2_scale_Z_con_information - W2_scale_Z_control, weight2 * (pro == 0), na.rm = TRUE),
    scale_neg_proponent = weighted.mean(W2_scale_Z_con_information - W2_scale_Z_control, weight2 * (pro == 1), na.rm = TRUE),
    support_pos_opponent = weighted.mean(W2_Q1_Z_pro_information - W2_Q1_Z_control, weight2 * (pro == 0), na.rm = TRUE),
    support_pos_proponent = weighted.mean(W2_Q1_Z_pro_information - W2_Q1_Z_control, weight2 * (pro == 1), na.rm = TRUE),
    support_neg_opponent = weighted.mean(W2_Q1_Z_con_information - W2_Q1_Z_control, weight2 * (pro == 0), na.rm = TRUE),
    support_neg_proponent = weighted.mean(W2_Q1_Z_con_information - W2_Q1_Z_control, weight2 * (pro == 1), na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "pro_information", "con_information"))) +
  declare_measurement(
    W2_scale = reveal_outcomes(W2_scale ~ Z),
    W2_Q1 = reveal_outcomes(W2_Q1 ~ Z)
  ) +
  declare_estimator(W2_scale ~ Z, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_opponent", "scale_neg_opponent"), label = "DIM, scale, opponents") +
  declare_estimator(W2_scale ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_opponent", "scale_neg_opponent"), label = "Covariates, scale, opponents") +
  declare_estimator(W2_scale ~ Z + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_opponent", "scale_neg_opponent"), label = "W1, scale, opponents") +
  declare_estimator(W2_scale ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_opponent", "scale_neg_opponent"), label = "Covariates + W1, scale, opponents") +
  declare_estimator(W2_scale ~ Z, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_proponent", "scale_neg_proponent"), label = "DIM, scale, proponents") +
  declare_estimator(W2_scale ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_proponent", "scale_neg_proponent"), label = "Covariates, scale, proponents") +
  declare_estimator(W2_scale ~ Z + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_proponent", "scale_neg_proponent"), label = "W1, scale, proponents") +
  declare_estimator(W2_scale ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("scale_pos_proponent", "scale_neg_proponent"), label = "Covariates + W1, scale, proponents") +
  declare_estimator(W2_Q1 ~ Z, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_opponent", "support_neg_opponent"), label = "DIM, support, opponents") +
  declare_estimator(W2_Q1 ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_opponent", "support_neg_opponent"), label = "Covariates, support, opponents") +
  declare_estimator(W2_Q1 ~ Z + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_opponent", "support_neg_opponent"), label = "W1, support, opponents") +
  declare_estimator(W2_Q1 ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 0,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_opponent", "support_neg_opponent"), label = "Covariates + W1, support, opponents") +
  declare_estimator(W2_Q1 ~ Z, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_proponent", "support_neg_proponent"), label = "DIM, support, proponents") +
  declare_estimator(W2_Q1 ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_proponent", "support_neg_proponent"), label = "Covariates, support, proponents") +
  declare_estimator(W2_Q1 ~ Z + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_proponent", "support_neg_proponent"), label = "W1, support, proponents") +
  declare_estimator(W2_Q1 ~ Z + ppagecat + PPREG4 + PPEDUCAT + hispanic + PPGENDER + PPINCIMP + PPMARIT + working + XPARTY7 + IDEO + w1_scale_filled + w1_scale_missing, .method = lm_robust, weights = weight2, se_type = "HC2", subset = pro == 1,
    term = c("Zpro_information", "Zcon_information"), inquiry = c("support_pos_proponent", "support_neg_proponent"), label = "Covariates + W1, support, proponents")
