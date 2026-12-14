# Guess and Coppock (2020), Study 2: information about the minimum wage, in two videos ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Seven arms, assigned as the type of the pair of videos a
# respondent watched in sequence: a placebo pair (Placebo), two pro videos (ProYoung_ProOld), two con
# videos (ConYoung_ConOld), and four pro-and-con pairs (ProOld_ConOld, ProOld_ConYoung,
# ProYoung_ConOld, ProYoung_ConYoung). The experiment randomized 13 conditions, the 12 ordered pairs
# of two different persuasive videos and the placebo pair; the deposit's seven types ignore the
# order, and the declaration does too (each type's share is its number of conditions over 13).
# Two outcomes, both asked before and after the videos: the dollar amount the respondent would set
# the minimum wage at (amount_T2, 0 to 25) and support for raising it (favor_T2_recode, 1 to 7). The
# paper fits, within each of three groups defined by the pre-treatment items (opponents, moderates,
# and proponents of a raise), the outcome on the information the videos carry: an indicator for two
# pro videos, an indicator for two con videos, and an indicator for the placebo, so the four
# pro-and-con types share the intercept and are the reference. The coefficient on each information
# indicator is therefore a contrast of an arm with the average of the four pro-and-con arms
# weighted by their realized sizes. The inquiries are that contrast on the model's seven potential
# outcomes, the group's mean of the information arm minus the equal-weighted mean of the four
# pro-and-con arms (equal because the four have equal assignment probabilities). Twelve inquiries:
# two outcomes, two information arms, three groups. The published estimators are the unweighted
# lm_robust (HC2) fits, without covariates ("Unadjusted") and with the paper's covariates, which
# include the two pre-treatment items ("Covariates"); a third adjusts for the two pre-treatment
# items alone ("T1 outcomes"). Respondents are assigned by independent draws over the 13
# conditions (arm sizes 93, 162, 165, 195, 169, 192, and 193; the procedure is not documented).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    amount_pos_opponent = mean(amount_T2_Z_ProYoung_ProOld[group == "con_raise"]) - (mean(amount_T2_Z_ProOld_ConOld[group == "con_raise"]) + mean(amount_T2_Z_ProOld_ConYoung[group == "con_raise"]) + mean(amount_T2_Z_ProYoung_ConOld[group == "con_raise"]) + mean(amount_T2_Z_ProYoung_ConYoung[group == "con_raise"])) / 4,
    amount_pos_moderate = mean(amount_T2_Z_ProYoung_ProOld[group == "inconsistent_raise"]) - (mean(amount_T2_Z_ProOld_ConOld[group == "inconsistent_raise"]) + mean(amount_T2_Z_ProOld_ConYoung[group == "inconsistent_raise"]) + mean(amount_T2_Z_ProYoung_ConOld[group == "inconsistent_raise"]) + mean(amount_T2_Z_ProYoung_ConYoung[group == "inconsistent_raise"])) / 4,
    amount_pos_proponent = mean(amount_T2_Z_ProYoung_ProOld[group == "pro_raise"]) - (mean(amount_T2_Z_ProOld_ConOld[group == "pro_raise"]) + mean(amount_T2_Z_ProOld_ConYoung[group == "pro_raise"]) + mean(amount_T2_Z_ProYoung_ConOld[group == "pro_raise"]) + mean(amount_T2_Z_ProYoung_ConYoung[group == "pro_raise"])) / 4,
    amount_neg_opponent = mean(amount_T2_Z_ConYoung_ConOld[group == "con_raise"]) - (mean(amount_T2_Z_ProOld_ConOld[group == "con_raise"]) + mean(amount_T2_Z_ProOld_ConYoung[group == "con_raise"]) + mean(amount_T2_Z_ProYoung_ConOld[group == "con_raise"]) + mean(amount_T2_Z_ProYoung_ConYoung[group == "con_raise"])) / 4,
    amount_neg_moderate = mean(amount_T2_Z_ConYoung_ConOld[group == "inconsistent_raise"]) - (mean(amount_T2_Z_ProOld_ConOld[group == "inconsistent_raise"]) + mean(amount_T2_Z_ProOld_ConYoung[group == "inconsistent_raise"]) + mean(amount_T2_Z_ProYoung_ConOld[group == "inconsistent_raise"]) + mean(amount_T2_Z_ProYoung_ConYoung[group == "inconsistent_raise"])) / 4,
    amount_neg_proponent = mean(amount_T2_Z_ConYoung_ConOld[group == "pro_raise"]) - (mean(amount_T2_Z_ProOld_ConOld[group == "pro_raise"]) + mean(amount_T2_Z_ProOld_ConYoung[group == "pro_raise"]) + mean(amount_T2_Z_ProYoung_ConOld[group == "pro_raise"]) + mean(amount_T2_Z_ProYoung_ConYoung[group == "pro_raise"])) / 4,
    favor_pos_opponent = mean(favor_T2_recode_Z_ProYoung_ProOld[group == "con_raise"]) - (mean(favor_T2_recode_Z_ProOld_ConOld[group == "con_raise"]) + mean(favor_T2_recode_Z_ProOld_ConYoung[group == "con_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConOld[group == "con_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConYoung[group == "con_raise"])) / 4,
    favor_pos_moderate = mean(favor_T2_recode_Z_ProYoung_ProOld[group == "inconsistent_raise"]) - (mean(favor_T2_recode_Z_ProOld_ConOld[group == "inconsistent_raise"]) + mean(favor_T2_recode_Z_ProOld_ConYoung[group == "inconsistent_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConOld[group == "inconsistent_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConYoung[group == "inconsistent_raise"])) / 4,
    favor_pos_proponent = mean(favor_T2_recode_Z_ProYoung_ProOld[group == "pro_raise"]) - (mean(favor_T2_recode_Z_ProOld_ConOld[group == "pro_raise"]) + mean(favor_T2_recode_Z_ProOld_ConYoung[group == "pro_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConOld[group == "pro_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConYoung[group == "pro_raise"])) / 4,
    favor_neg_opponent = mean(favor_T2_recode_Z_ConYoung_ConOld[group == "con_raise"]) - (mean(favor_T2_recode_Z_ProOld_ConOld[group == "con_raise"]) + mean(favor_T2_recode_Z_ProOld_ConYoung[group == "con_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConOld[group == "con_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConYoung[group == "con_raise"])) / 4,
    favor_neg_moderate = mean(favor_T2_recode_Z_ConYoung_ConOld[group == "inconsistent_raise"]) - (mean(favor_T2_recode_Z_ProOld_ConOld[group == "inconsistent_raise"]) + mean(favor_T2_recode_Z_ProOld_ConYoung[group == "inconsistent_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConOld[group == "inconsistent_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConYoung[group == "inconsistent_raise"])) / 4,
    favor_neg_proponent = mean(favor_T2_recode_Z_ConYoung_ConOld[group == "pro_raise"]) - (mean(favor_T2_recode_Z_ProOld_ConOld[group == "pro_raise"]) + mean(favor_T2_recode_Z_ProOld_ConYoung[group == "pro_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConOld[group == "pro_raise"]) + mean(favor_T2_recode_Z_ProYoung_ConYoung[group == "pro_raise"])) / 4
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(1, 2, 2, 2, 2, 2, 2) / 13, conditions = c("Placebo", "ConYoung_ConOld", "ProOld_ConOld", "ProOld_ConYoung", "ProYoung_ConOld", "ProYoung_ConYoung", "ProYoung_ProOld"))) +
  declare_measurement(
    amount_T2 = reveal_outcomes(amount_T2 ~ Z),
    favor_T2_recode = reveal_outcomes(favor_T2_recode ~ Z)
  ) +
  declare_measurement(
    positive_information = 1 * (Z == "ProYoung_ProOld"),
    negative_information = 1 * (Z == "ConYoung_ConOld"),
    placebo = 1 * (Z == "Placebo")
  ) +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo, .method = lm_robust, se_type = "HC2", subset = group == "con_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_opponent", "amount_neg_opponent"), label = "Unadjusted, amount, opponents") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo + favor_T1_recode + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "con_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_opponent", "amount_neg_opponent"), label = "T1 outcomes, amount, opponents") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo + favor_T1_recode + age + male + ideology + partyid + education + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "con_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_opponent", "amount_neg_opponent"), label = "Covariates, amount, opponents") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo, .method = lm_robust, se_type = "HC2", subset = group == "inconsistent_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_moderate", "amount_neg_moderate"), label = "Unadjusted, amount, moderates") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo + favor_T1_recode + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "inconsistent_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_moderate", "amount_neg_moderate"), label = "T1 outcomes, amount, moderates") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo + favor_T1_recode + age + male + ideology + partyid + education + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "inconsistent_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_moderate", "amount_neg_moderate"), label = "Covariates, amount, moderates") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo, .method = lm_robust, se_type = "HC2", subset = group == "pro_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_proponent", "amount_neg_proponent"), label = "Unadjusted, amount, proponents") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo + favor_T1_recode + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "pro_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_proponent", "amount_neg_proponent"), label = "T1 outcomes, amount, proponents") +
  declare_estimator(amount_T2 ~ positive_information + negative_information + placebo + favor_T1_recode + age + male + ideology + partyid + education + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "pro_raise",
    term = c("positive_information", "negative_information"), inquiry = c("amount_pos_proponent", "amount_neg_proponent"), label = "Covariates, amount, proponents") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo, .method = lm_robust, se_type = "HC2", subset = group == "con_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_opponent", "favor_neg_opponent"), label = "Unadjusted, favor, opponents") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo + favor_T1_recode + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "con_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_opponent", "favor_neg_opponent"), label = "T1 outcomes, favor, opponents") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo + favor_T1_recode + age + male + ideology + partyid + education + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "con_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_opponent", "favor_neg_opponent"), label = "Covariates, favor, opponents") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo, .method = lm_robust, se_type = "HC2", subset = group == "inconsistent_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_moderate", "favor_neg_moderate"), label = "Unadjusted, favor, moderates") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo + favor_T1_recode + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "inconsistent_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_moderate", "favor_neg_moderate"), label = "T1 outcomes, favor, moderates") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo + favor_T1_recode + age + male + ideology + partyid + education + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "inconsistent_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_moderate", "favor_neg_moderate"), label = "Covariates, favor, moderates") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo, .method = lm_robust, se_type = "HC2", subset = group == "pro_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_proponent", "favor_neg_proponent"), label = "Unadjusted, favor, proponents") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo + favor_T1_recode + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "pro_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_proponent", "favor_neg_proponent"), label = "T1 outcomes, favor, proponents") +
  declare_estimator(favor_T2_recode ~ positive_information + negative_information + placebo + favor_T1_recode + age + male + ideology + partyid + education + amount_T1, .method = lm_robust, se_type = "HC2", subset = group == "pro_raise",
    term = c("positive_information", "negative_information"), inquiry = c("favor_pos_proponent", "favor_neg_proponent"), label = "Covariates, favor, proponents") 
