# Graham and Coppock (2021), Study 2a: three question formats over five topics ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent is assigned one of three formats and answers
# about all five topics in that format: the change question (change), and the counterfactual format
# with the information shown (cf_treatment) or not shown (cf_control). The paper compares what each
# format says about the effect of the information with the experimental benchmark, which only the
# counterfactual formats provide, by topic and party (Democrats and Republicans; pure independents
# are not analysed). Kavanaugh is two topics, by the respondent's own senator's vote (a
# pre-treatment attribute), so six columns cover five topics. The inquiries, per topic and party
# (12 cells): `ate_` the effect of the information on the level (1 to 6), the experimental
# benchmark; `ml_change_` and `ml_cf_` the mean reported change under each format (the
# more-minus-less statistic, which the paper sets beside the benchmark and never contrasts, so the
# contrast its argument rests on is the pair `ate_` and `ml_`). The counterfactual format reports a
# change answer equal to the sign of its individual effect estimate `tau`, so `ml_cf_` averages the
# sign over both informations, equally weighted. Respondents are assigned by complete random
# assignment over the three formats (arm sizes 823, 824, and 828; the procedure is not documented).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate_biden_hill_democrat = weighted.mean(Y_biden_hill_info_treatment - Y_biden_hill_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_biden_hill_republican = weighted.mean(Y_biden_hill_info_treatment - Y_biden_hill_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_dream_democrat = weighted.mean(Y_dream_info_treatment - Y_dream_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_dream_republican = weighted.mean(Y_dream_info_treatment - Y_dream_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_torture_democrat = weighted.mean(Y_torture_info_treatment - Y_torture_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_torture_republican = weighted.mean(Y_torture_info_treatment - Y_torture_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_coal_democrat = weighted.mean(Y_coal_info_treatment - Y_coal_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_coal_republican = weighted.mean(Y_coal_info_treatment - Y_coal_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_kav_against_democrat = weighted.mean(Y_kav_against_info_treatment - Y_kav_against_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_kav_against_republican = weighted.mean(Y_kav_against_info_treatment - Y_kav_against_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_kav_for_democrat = weighted.mean(Y_kav_for_info_treatment - Y_kav_for_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_kav_for_republican = weighted.mean(Y_kav_for_info_treatment - Y_kav_for_info_control, pid_3 == "Republican", na.rm = TRUE),
    ml_change_biden_hill_democrat = weighted.mean(YC_biden_hill_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_biden_hill_democrat = weighted.mean((sign(tau_biden_hill_info_treatment) + sign(tau_biden_hill_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_biden_hill_republican = weighted.mean(YC_biden_hill_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_biden_hill_republican = weighted.mean((sign(tau_biden_hill_info_treatment) + sign(tau_biden_hill_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_dream_democrat = weighted.mean(YC_dream_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_dream_democrat = weighted.mean((sign(tau_dream_info_treatment) + sign(tau_dream_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_dream_republican = weighted.mean(YC_dream_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_dream_republican = weighted.mean((sign(tau_dream_info_treatment) + sign(tau_dream_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_torture_democrat = weighted.mean(YC_torture_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_torture_democrat = weighted.mean((sign(tau_torture_info_treatment) + sign(tau_torture_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_torture_republican = weighted.mean(YC_torture_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_torture_republican = weighted.mean((sign(tau_torture_info_treatment) + sign(tau_torture_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_coal_democrat = weighted.mean(YC_coal_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_coal_democrat = weighted.mean((sign(tau_coal_info_treatment) + sign(tau_coal_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_coal_republican = weighted.mean(YC_coal_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_coal_republican = weighted.mean((sign(tau_coal_info_treatment) + sign(tau_coal_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_kav_against_democrat = weighted.mean(YC_kav_against_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_kav_against_democrat = weighted.mean((sign(tau_kav_against_info_treatment) + sign(tau_kav_against_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_kav_against_republican = weighted.mean(YC_kav_against_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_kav_against_republican = weighted.mean((sign(tau_kav_against_info_treatment) + sign(tau_kav_against_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_kav_for_democrat = weighted.mean(YC_kav_for_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_kav_for_democrat = weighted.mean((sign(tau_kav_for_info_treatment) + sign(tau_kav_for_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_kav_for_republican = weighted.mean(YC_kav_for_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_kav_for_republican = weighted.mean((sign(tau_kav_for_info_treatment) + sign(tau_kav_for_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE)
  ) +
  declare_assignment(arm = complete_ra(N, prob_each = c(1/3, 1/3, 1/3), conditions = c("change", "cf_treatment", "cf_control"))) +
  declare_measurement(
    cf_info = case_when(arm == "cf_treatment" ~ "treatment", arm == "cf_control" ~ "control"),
    Y_biden_hill = case_when(arm == "cf_treatment" ~ Y_biden_hill_info_treatment, arm == "cf_control" ~ Y_biden_hill_info_control),
    tau_biden_hill = case_when(arm == "cf_treatment" ~ tau_biden_hill_info_treatment, arm == "cf_control" ~ tau_biden_hill_info_control),
    YC_biden_hill = case_when(arm == "change" ~ YC_biden_hill_fmt_change, arm == "cf_treatment" ~ sign(tau_biden_hill_info_treatment), arm == "cf_control" ~ sign(tau_biden_hill_info_control)),
    Y_dream = case_when(arm == "cf_treatment" ~ Y_dream_info_treatment, arm == "cf_control" ~ Y_dream_info_control),
    tau_dream = case_when(arm == "cf_treatment" ~ tau_dream_info_treatment, arm == "cf_control" ~ tau_dream_info_control),
    YC_dream = case_when(arm == "change" ~ YC_dream_fmt_change, arm == "cf_treatment" ~ sign(tau_dream_info_treatment), arm == "cf_control" ~ sign(tau_dream_info_control)),
    Y_torture = case_when(arm == "cf_treatment" ~ Y_torture_info_treatment, arm == "cf_control" ~ Y_torture_info_control),
    tau_torture = case_when(arm == "cf_treatment" ~ tau_torture_info_treatment, arm == "cf_control" ~ tau_torture_info_control),
    YC_torture = case_when(arm == "change" ~ YC_torture_fmt_change, arm == "cf_treatment" ~ sign(tau_torture_info_treatment), arm == "cf_control" ~ sign(tau_torture_info_control)),
    Y_coal = case_when(arm == "cf_treatment" ~ Y_coal_info_treatment, arm == "cf_control" ~ Y_coal_info_control),
    tau_coal = case_when(arm == "cf_treatment" ~ tau_coal_info_treatment, arm == "cf_control" ~ tau_coal_info_control),
    YC_coal = case_when(arm == "change" ~ YC_coal_fmt_change, arm == "cf_treatment" ~ sign(tau_coal_info_treatment), arm == "cf_control" ~ sign(tau_coal_info_control)),
    Y_kav_against = case_when(arm == "cf_treatment" ~ Y_kav_against_info_treatment, arm == "cf_control" ~ Y_kav_against_info_control),
    tau_kav_against = case_when(arm == "cf_treatment" ~ tau_kav_against_info_treatment, arm == "cf_control" ~ tau_kav_against_info_control),
    YC_kav_against = case_when(arm == "change" ~ YC_kav_against_fmt_change, arm == "cf_treatment" ~ sign(tau_kav_against_info_treatment), arm == "cf_control" ~ sign(tau_kav_against_info_control)),
    Y_kav_for = case_when(arm == "cf_treatment" ~ Y_kav_for_info_treatment, arm == "cf_control" ~ Y_kav_for_info_control),
    tau_kav_for = case_when(arm == "cf_treatment" ~ tau_kav_for_info_treatment, arm == "cf_control" ~ tau_kav_for_info_control),
    YC_kav_for = case_when(arm == "change" ~ YC_kav_for_fmt_change, arm == "cf_treatment" ~ sign(tau_kav_for_info_treatment), arm == "cf_control" ~ sign(tau_kav_for_info_control))
  ) +
  declare_estimator(Y_biden_hill ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_biden_hill_democrat", label = "ate_biden_hill_democrat DIM") +
  declare_estimator(Y_biden_hill ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_biden_hill_democrat", label = "ate_biden_hill_democrat Lin") +
  declare_estimator(tau_biden_hill ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_biden_hill_democrat", label = "ate_biden_hill_democrat CATE") +
  declare_estimator(Y_biden_hill ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_biden_hill_republican", label = "ate_biden_hill_republican DIM") +
  declare_estimator(Y_biden_hill ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_biden_hill_republican", label = "ate_biden_hill_republican Lin") +
  declare_estimator(tau_biden_hill ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_biden_hill_republican", label = "ate_biden_hill_republican CATE") +
  declare_estimator(Y_dream ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_dream_democrat", label = "ate_dream_democrat DIM") +
  declare_estimator(Y_dream ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_dream_democrat", label = "ate_dream_democrat Lin") +
  declare_estimator(tau_dream ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_dream_democrat", label = "ate_dream_democrat CATE") +
  declare_estimator(Y_dream ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_dream_republican", label = "ate_dream_republican DIM") +
  declare_estimator(Y_dream ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_dream_republican", label = "ate_dream_republican Lin") +
  declare_estimator(tau_dream ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_dream_republican", label = "ate_dream_republican CATE") +
  declare_estimator(Y_torture ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_torture_democrat", label = "ate_torture_democrat DIM") +
  declare_estimator(Y_torture ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_torture_democrat", label = "ate_torture_democrat Lin") +
  declare_estimator(tau_torture ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_torture_democrat", label = "ate_torture_democrat CATE") +
  declare_estimator(Y_torture ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_torture_republican", label = "ate_torture_republican DIM") +
  declare_estimator(Y_torture ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_torture_republican", label = "ate_torture_republican Lin") +
  declare_estimator(tau_torture ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_torture_republican", label = "ate_torture_republican CATE") +
  declare_estimator(Y_coal ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_coal_democrat", label = "ate_coal_democrat DIM") +
  declare_estimator(Y_coal ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_coal_democrat", label = "ate_coal_democrat Lin") +
  declare_estimator(tau_coal ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_coal_democrat", label = "ate_coal_democrat CATE") +
  declare_estimator(Y_coal ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_coal_republican", label = "ate_coal_republican DIM") +
  declare_estimator(Y_coal ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_coal_republican", label = "ate_coal_republican Lin") +
  declare_estimator(tau_coal ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_coal_republican", label = "ate_coal_republican CATE") +
  declare_estimator(Y_kav_against ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_kav_against_democrat", label = "ate_kav_against_democrat DIM") +
  declare_estimator(Y_kav_against ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_kav_against_democrat", label = "ate_kav_against_democrat Lin") +
  declare_estimator(tau_kav_against ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_kav_against_democrat", label = "ate_kav_against_democrat CATE") +
  declare_estimator(Y_kav_against ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_kav_against_republican", label = "ate_kav_against_republican DIM") +
  declare_estimator(Y_kav_against ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_kav_against_republican", label = "ate_kav_against_republican Lin") +
  declare_estimator(tau_kav_against ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_kav_against_republican", label = "ate_kav_against_republican CATE") +
  declare_estimator(Y_kav_for ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_kav_for_democrat", label = "ate_kav_for_democrat DIM") +
  declare_estimator(Y_kav_for ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_kav_for_democrat", label = "ate_kav_for_democrat Lin") +
  declare_estimator(tau_kav_for ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_kav_for_democrat", label = "ate_kav_for_democrat CATE") +
  declare_estimator(Y_kav_for ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_kav_for_republican", label = "ate_kav_for_republican DIM") +
  declare_estimator(Y_kav_for ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_kav_for_republican", label = "ate_kav_for_republican Lin") +
  declare_estimator(tau_kav_for ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_kav_for_republican", label = "ate_kav_for_republican CATE") +
  declare_estimator(YC_biden_hill ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_biden_hill_democrat", label = "ml_change_biden_hill_democrat ML") +
  declare_estimator(YC_biden_hill ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_biden_hill_democrat", label = "ml_cf_biden_hill_democrat ML") +
  declare_estimator(YC_biden_hill ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_biden_hill_republican", label = "ml_change_biden_hill_republican ML") +
  declare_estimator(YC_biden_hill ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_biden_hill_republican", label = "ml_cf_biden_hill_republican ML") +
  declare_estimator(YC_dream ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_dream_democrat", label = "ml_change_dream_democrat ML") +
  declare_estimator(YC_dream ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_dream_democrat", label = "ml_cf_dream_democrat ML") +
  declare_estimator(YC_dream ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_dream_republican", label = "ml_change_dream_republican ML") +
  declare_estimator(YC_dream ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_dream_republican", label = "ml_cf_dream_republican ML") +
  declare_estimator(YC_torture ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_torture_democrat", label = "ml_change_torture_democrat ML") +
  declare_estimator(YC_torture ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_torture_democrat", label = "ml_cf_torture_democrat ML") +
  declare_estimator(YC_torture ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_torture_republican", label = "ml_change_torture_republican ML") +
  declare_estimator(YC_torture ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_torture_republican", label = "ml_cf_torture_republican ML") +
  declare_estimator(YC_coal ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_coal_democrat", label = "ml_change_coal_democrat ML") +
  declare_estimator(YC_coal ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_coal_democrat", label = "ml_cf_coal_democrat ML") +
  declare_estimator(YC_coal ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_coal_republican", label = "ml_change_coal_republican ML") +
  declare_estimator(YC_coal ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_coal_republican", label = "ml_cf_coal_republican ML") +
  declare_estimator(YC_kav_against ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_kav_against_democrat", label = "ml_change_kav_against_democrat ML") +
  declare_estimator(YC_kav_against ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_kav_against_democrat", label = "ml_cf_kav_against_democrat ML") +
  declare_estimator(YC_kav_against ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_kav_against_republican", label = "ml_change_kav_against_republican ML") +
  declare_estimator(YC_kav_against ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_kav_against_republican", label = "ml_cf_kav_against_republican ML") +
  declare_estimator(YC_kav_for ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_kav_for_democrat", label = "ml_change_kav_for_democrat ML") +
  declare_estimator(YC_kav_for ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_kav_for_democrat", label = "ml_cf_kav_for_democrat ML") +
  declare_estimator(YC_kav_for ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_kav_for_republican", label = "ml_change_kav_for_republican ML") +
  declare_estimator(YC_kav_for ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_kav_for_republican", label = "ml_cf_kav_for_republican ML")

