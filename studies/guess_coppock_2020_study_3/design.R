# Guess and Coppock (2020), Study 3: information about capital punishment, read twice ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Six arms, assigned as the pair of study summaries a
# respondent read in sequence: Null Null (NN, the control), Pro Con (PC), Pro Null (PN), Pro Pro
# (PP), Con Null (CN), and Con Con (CC). Two outcomes, both asked before and after the readings:
# support for capital punishment (support_recode_T2) and belief that it deters murder
# (deter_recode_T2), each an integer from 1 to 7. The paper codes the arms as counts of readings:
# the number of pro readings (PN is 1, PP is 2), the number of con readings (CN is 1, CC is 2),
# and an indicator for NN, so Pro Con, one reading of each, is the reference (a respondent in it has
# a count of zero for both). The published regression fits the outcome on those three terms within
# the pre-treatment proponents and within the opponents (groups defined by the pre-treatment
# support item, `pro`). The coefficient on the pro count is therefore a slope in readings,
# estimated from the PC, PN, and PP arms and the intercept it shares with the con slope, not the
# difference between two arms. The inquiries are the least-squares coefficients of that same
# regression on the six arms' potential outcomes with the arms weighted equally: the model's
# population fills in all six outcomes for every respondent, the group's mean of each arm's
# outcome is taken, and the coefficient on the pro count is (PN + 17 PP - 15 PC - 6 CN + 3 CC) / 35
# (the con count's is the mirror image), which equals the per-reading effect whenever effects are
# linear in the number of readings and the Pro Con arm has no net effect. Eight inquiries: two
# outcomes, two counts, two groups. The published estimators are the unweighted lm_robust (HC2)
# fits, without covariates ("Unadjusted") and with the paper's covariates, which include the two
# pre-treatment outcomes ("Covariates"); a third adjusts for the two pre-treatment outcomes alone
# ("T1 outcomes"). The published coding sits in the formulas, in the answer strategy. Respondents
# are assigned by independent draws over the six arms (arm sizes NN 112, PC 118, PN 120, PP 101, CN 115, and CC 116 in the declared
# sample; the procedure is not documented).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    support_pos_opponent = (mean(support_recode_T2_Z_PN[pro == 0]) + 17 * mean(support_recode_T2_Z_PP[pro == 0]) - 15 * mean(support_recode_T2_Z_PC[pro == 0]) - 6 * mean(support_recode_T2_Z_CN[pro == 0]) + 3 * mean(support_recode_T2_Z_CC[pro == 0])) / 35,
    support_pos_proponent = (mean(support_recode_T2_Z_PN[pro == 1]) + 17 * mean(support_recode_T2_Z_PP[pro == 1]) - 15 * mean(support_recode_T2_Z_PC[pro == 1]) - 6 * mean(support_recode_T2_Z_CN[pro == 1]) + 3 * mean(support_recode_T2_Z_CC[pro == 1])) / 35,
    support_neg_opponent = (mean(support_recode_T2_Z_CN[pro == 0]) + 17 * mean(support_recode_T2_Z_CC[pro == 0]) - 15 * mean(support_recode_T2_Z_PC[pro == 0]) - 6 * mean(support_recode_T2_Z_PN[pro == 0]) + 3 * mean(support_recode_T2_Z_PP[pro == 0])) / 35,
    support_neg_proponent = (mean(support_recode_T2_Z_CN[pro == 1]) + 17 * mean(support_recode_T2_Z_CC[pro == 1]) - 15 * mean(support_recode_T2_Z_PC[pro == 1]) - 6 * mean(support_recode_T2_Z_PN[pro == 1]) + 3 * mean(support_recode_T2_Z_PP[pro == 1])) / 35,
    deter_pos_opponent = (mean(deter_recode_T2_Z_PN[pro == 0]) + 17 * mean(deter_recode_T2_Z_PP[pro == 0]) - 15 * mean(deter_recode_T2_Z_PC[pro == 0]) - 6 * mean(deter_recode_T2_Z_CN[pro == 0]) + 3 * mean(deter_recode_T2_Z_CC[pro == 0])) / 35,
    deter_pos_proponent = (mean(deter_recode_T2_Z_PN[pro == 1]) + 17 * mean(deter_recode_T2_Z_PP[pro == 1]) - 15 * mean(deter_recode_T2_Z_PC[pro == 1]) - 6 * mean(deter_recode_T2_Z_CN[pro == 1]) + 3 * mean(deter_recode_T2_Z_CC[pro == 1])) / 35,
    deter_neg_opponent = (mean(deter_recode_T2_Z_CN[pro == 0]) + 17 * mean(deter_recode_T2_Z_CC[pro == 0]) - 15 * mean(deter_recode_T2_Z_PC[pro == 0]) - 6 * mean(deter_recode_T2_Z_PN[pro == 0]) + 3 * mean(deter_recode_T2_Z_PP[pro == 0])) / 35,
    deter_neg_proponent = (mean(deter_recode_T2_Z_CN[pro == 1]) + 17 * mean(deter_recode_T2_Z_CC[pro == 1]) - 15 * mean(deter_recode_T2_Z_PC[pro == 1]) - 6 * mean(deter_recode_T2_Z_PN[pro == 1]) + 3 * mean(deter_recode_T2_Z_PP[pro == 1])) / 35
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("NN", "PC", "PN", "PP", "CN", "CC"))) +
  declare_measurement(
    support_recode_T2 = reveal_outcomes(support_recode_T2 ~ Z),
    deter_recode_T2 = reveal_outcomes(deter_recode_T2 ~ Z)
  ) +
  declare_estimator(support_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN"), .method = lm_robust, se_type = "HC2", subset = pro == 0,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("support_pos_opponent", "support_neg_opponent"), label = "Unadjusted, support, opponents") +
  declare_estimator(support_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1 + age + female + ideology + educ + race, .method = lm_robust, se_type = "HC2", subset = pro == 0,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("support_pos_opponent", "support_neg_opponent"), label = "Covariates, support, opponents") +
  declare_estimator(support_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1, .method = lm_robust, se_type = "HC2", subset = pro == 0,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("support_pos_opponent", "support_neg_opponent"), label = "T1 outcomes, support, opponents") +
  declare_estimator(support_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN"), .method = lm_robust, se_type = "HC2", subset = pro == 1,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("support_pos_proponent", "support_neg_proponent"), label = "Unadjusted, support, proponents") +
  declare_estimator(support_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1 + age + female + ideology + educ + race, .method = lm_robust, se_type = "HC2", subset = pro == 1,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("support_pos_proponent", "support_neg_proponent"), label = "Covariates, support, proponents") +
  declare_estimator(support_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1, .method = lm_robust, se_type = "HC2", subset = pro == 1,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("support_pos_proponent", "support_neg_proponent"), label = "T1 outcomes, support, proponents") +
  declare_estimator(deter_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN"), .method = lm_robust, se_type = "HC2", subset = pro == 0,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("deter_pos_opponent", "deter_neg_opponent"), label = "Unadjusted, deter, opponents") +
  declare_estimator(deter_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1 + age + female + ideology + educ + race, .method = lm_robust, se_type = "HC2", subset = pro == 0,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("deter_pos_opponent", "deter_neg_opponent"), label = "Covariates, deter, opponents") +
  declare_estimator(deter_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1, .method = lm_robust, se_type = "HC2", subset = pro == 0,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("deter_pos_opponent", "deter_neg_opponent"), label = "T1 outcomes, deter, opponents") +
  declare_estimator(deter_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN"), .method = lm_robust, se_type = "HC2", subset = pro == 1,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("deter_pos_proponent", "deter_neg_proponent"), label = "Unadjusted, deter, proponents") +
  declare_estimator(deter_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1 + age + female + ideology + educ + race, .method = lm_robust, se_type = "HC2", subset = pro == 1,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("deter_pos_proponent", "deter_neg_proponent"), label = "Covariates, deter, proponents") +
  declare_estimator(deter_recode_T2 ~ I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN") + support_recode_T1 + deter_recode_T1, .method = lm_robust, se_type = "HC2", subset = pro == 1,
    term = c('I((Z == "PN") + 2 * (Z == "PP"))', 'I((Z == "CN") + 2 * (Z == "CC"))'), inquiry = c("deter_pos_proponent", "deter_neg_proponent"), label = "T1 outcomes, deter, proponents")
