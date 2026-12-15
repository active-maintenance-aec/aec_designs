# Graham and Coppock (2021), Study 1: four question formats over eight topics ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent is assigned one of four formats and answers
# about all eight topics in that format: the change question (change), the level question and then
# the change question (change_level), and the counterfactual format with the information shown
# (cf_treatment) or not shown (cf_control). The paper compares what each format says about the
# effect of the information with the experimental benchmark, which only the counterfactual
# formats provide, by topic and party (Democrats and Republicans; pure independents are not
# analysed). The inquiries, per topic and party (16 cells): `ate_` the effect of the information
# on the level (1 to 7), the experimental benchmark; `ml_change_`, `ml_change_level_`, and `ml_cf_`
# the mean reported change under each format (the more-minus-less statistic, which the paper sets
# beside the benchmark and never contrasts, so the contrast its argument rests on is the pair
# `ate_` and `ml_`); `any_` and `mean_` the effect of asking the level question first on the share
# reporting any change and on the mean reported change (Figure 3). The counterfactual format reports
# a change answer equal to the sign of its individual effect estimate `tau`, so `ml_cf_` averages the
# sign over both informations, equally weighted. Respondents are assigned by complete random
# assignment over the four formats (arm sizes 105, 104, 105, and 103; the procedure is not
# documented).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate_blocked_democrat = weighted.mean(Y_blocked_info_treatment - Y_blocked_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_blocked_republican = weighted.mean(Y_blocked_info_treatment - Y_blocked_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_death_democrat = weighted.mean(Y_death_info_treatment - Y_death_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_death_republican = weighted.mean(Y_death_info_treatment - Y_death_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_disputed_democrat = weighted.mean(Y_disputed_info_treatment - Y_disputed_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_disputed_republican = weighted.mean(Y_disputed_info_treatment - Y_disputed_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_trump_democrat = weighted.mean(Y_trump_info_treatment - Y_trump_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_trump_republican = weighted.mean(Y_trump_info_treatment - Y_trump_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_immigration_democrat = weighted.mean(Y_immigration_info_treatment - Y_immigration_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_immigration_republican = weighted.mean(Y_immigration_info_treatment - Y_immigration_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_charters_democrat = weighted.mean(Y_charters_info_treatment - Y_charters_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_charters_republican = weighted.mean(Y_charters_info_treatment - Y_charters_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_tax_democrat = weighted.mean(Y_tax_info_treatment - Y_tax_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_tax_republican = weighted.mean(Y_tax_info_treatment - Y_tax_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_undisputed_democrat = weighted.mean(Y_undisputed_info_treatment - Y_undisputed_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_undisputed_republican = weighted.mean(Y_undisputed_info_treatment - Y_undisputed_info_control, pid_3 == "Republican", na.rm = TRUE),
    ml_change_blocked_democrat = weighted.mean(YC_blocked_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_blocked_democrat = weighted.mean(YC_blocked_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_blocked_democrat = weighted.mean((sign(tau_blocked_info_treatment) + sign(tau_blocked_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_blocked_republican = weighted.mean(YC_blocked_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_blocked_republican = weighted.mean(YC_blocked_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_blocked_republican = weighted.mean((sign(tau_blocked_info_treatment) + sign(tau_blocked_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_death_democrat = weighted.mean(YC_death_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_death_democrat = weighted.mean(YC_death_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_death_democrat = weighted.mean((sign(tau_death_info_treatment) + sign(tau_death_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_death_republican = weighted.mean(YC_death_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_death_republican = weighted.mean(YC_death_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_death_republican = weighted.mean((sign(tau_death_info_treatment) + sign(tau_death_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_disputed_democrat = weighted.mean(YC_disputed_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_disputed_democrat = weighted.mean(YC_disputed_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_disputed_democrat = weighted.mean((sign(tau_disputed_info_treatment) + sign(tau_disputed_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_disputed_republican = weighted.mean(YC_disputed_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_disputed_republican = weighted.mean(YC_disputed_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_disputed_republican = weighted.mean((sign(tau_disputed_info_treatment) + sign(tau_disputed_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_trump_democrat = weighted.mean(YC_trump_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_trump_democrat = weighted.mean(YC_trump_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_trump_democrat = weighted.mean((sign(tau_trump_info_treatment) + sign(tau_trump_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_trump_republican = weighted.mean(YC_trump_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_trump_republican = weighted.mean(YC_trump_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_trump_republican = weighted.mean((sign(tau_trump_info_treatment) + sign(tau_trump_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_immigration_democrat = weighted.mean(YC_immigration_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_immigration_democrat = weighted.mean(YC_immigration_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_immigration_democrat = weighted.mean((sign(tau_immigration_info_treatment) + sign(tau_immigration_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_immigration_republican = weighted.mean(YC_immigration_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_immigration_republican = weighted.mean(YC_immigration_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_immigration_republican = weighted.mean((sign(tau_immigration_info_treatment) + sign(tau_immigration_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_charters_democrat = weighted.mean(YC_charters_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_charters_democrat = weighted.mean(YC_charters_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_charters_democrat = weighted.mean((sign(tau_charters_info_treatment) + sign(tau_charters_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_charters_republican = weighted.mean(YC_charters_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_charters_republican = weighted.mean(YC_charters_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_charters_republican = weighted.mean((sign(tau_charters_info_treatment) + sign(tau_charters_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_tax_democrat = weighted.mean(YC_tax_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_tax_democrat = weighted.mean(YC_tax_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_tax_democrat = weighted.mean((sign(tau_tax_info_treatment) + sign(tau_tax_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_tax_republican = weighted.mean(YC_tax_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_tax_republican = weighted.mean(YC_tax_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_tax_republican = weighted.mean((sign(tau_tax_info_treatment) + sign(tau_tax_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    ml_change_undisputed_democrat = weighted.mean(YC_undisputed_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_level_undisputed_democrat = weighted.mean(YC_undisputed_fmt_change_level, pid_3 == "Democrat", na.rm = TRUE),
    ml_cf_undisputed_democrat = weighted.mean((sign(tau_undisputed_info_treatment) + sign(tau_undisputed_info_control)) / 2, pid_3 == "Democrat", na.rm = TRUE),
    ml_change_undisputed_republican = weighted.mean(YC_undisputed_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    ml_change_level_undisputed_republican = weighted.mean(YC_undisputed_fmt_change_level, pid_3 == "Republican", na.rm = TRUE),
    ml_cf_undisputed_republican = weighted.mean((sign(tau_undisputed_info_treatment) + sign(tau_undisputed_info_control)) / 2, pid_3 == "Republican", na.rm = TRUE),
    any_blocked_democrat = weighted.mean(as.numeric(YC_blocked_fmt_change_level != 0) - as.numeric(YC_blocked_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_blocked_democrat = weighted.mean(YC_blocked_fmt_change_level - YC_blocked_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_blocked_republican = weighted.mean(as.numeric(YC_blocked_fmt_change_level != 0) - as.numeric(YC_blocked_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_blocked_republican = weighted.mean(YC_blocked_fmt_change_level - YC_blocked_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    any_death_democrat = weighted.mean(as.numeric(YC_death_fmt_change_level != 0) - as.numeric(YC_death_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_death_democrat = weighted.mean(YC_death_fmt_change_level - YC_death_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_death_republican = weighted.mean(as.numeric(YC_death_fmt_change_level != 0) - as.numeric(YC_death_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_death_republican = weighted.mean(YC_death_fmt_change_level - YC_death_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    any_disputed_democrat = weighted.mean(as.numeric(YC_disputed_fmt_change_level != 0) - as.numeric(YC_disputed_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_disputed_democrat = weighted.mean(YC_disputed_fmt_change_level - YC_disputed_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_disputed_republican = weighted.mean(as.numeric(YC_disputed_fmt_change_level != 0) - as.numeric(YC_disputed_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_disputed_republican = weighted.mean(YC_disputed_fmt_change_level - YC_disputed_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    any_trump_democrat = weighted.mean(as.numeric(YC_trump_fmt_change_level != 0) - as.numeric(YC_trump_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_trump_democrat = weighted.mean(YC_trump_fmt_change_level - YC_trump_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_trump_republican = weighted.mean(as.numeric(YC_trump_fmt_change_level != 0) - as.numeric(YC_trump_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_trump_republican = weighted.mean(YC_trump_fmt_change_level - YC_trump_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    any_immigration_democrat = weighted.mean(as.numeric(YC_immigration_fmt_change_level != 0) - as.numeric(YC_immigration_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_immigration_democrat = weighted.mean(YC_immigration_fmt_change_level - YC_immigration_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_immigration_republican = weighted.mean(as.numeric(YC_immigration_fmt_change_level != 0) - as.numeric(YC_immigration_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_immigration_republican = weighted.mean(YC_immigration_fmt_change_level - YC_immigration_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    any_charters_democrat = weighted.mean(as.numeric(YC_charters_fmt_change_level != 0) - as.numeric(YC_charters_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_charters_democrat = weighted.mean(YC_charters_fmt_change_level - YC_charters_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_charters_republican = weighted.mean(as.numeric(YC_charters_fmt_change_level != 0) - as.numeric(YC_charters_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_charters_republican = weighted.mean(YC_charters_fmt_change_level - YC_charters_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    any_tax_democrat = weighted.mean(as.numeric(YC_tax_fmt_change_level != 0) - as.numeric(YC_tax_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_tax_democrat = weighted.mean(YC_tax_fmt_change_level - YC_tax_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_tax_republican = weighted.mean(as.numeric(YC_tax_fmt_change_level != 0) - as.numeric(YC_tax_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_tax_republican = weighted.mean(YC_tax_fmt_change_level - YC_tax_fmt_change, pid_3 == "Republican", na.rm = TRUE),
    any_undisputed_democrat = weighted.mean(as.numeric(YC_undisputed_fmt_change_level != 0) - as.numeric(YC_undisputed_fmt_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    mean_undisputed_democrat = weighted.mean(YC_undisputed_fmt_change_level - YC_undisputed_fmt_change, pid_3 == "Democrat", na.rm = TRUE),
    any_undisputed_republican = weighted.mean(as.numeric(YC_undisputed_fmt_change_level != 0) - as.numeric(YC_undisputed_fmt_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_undisputed_republican = weighted.mean(YC_undisputed_fmt_change_level - YC_undisputed_fmt_change, pid_3 == "Republican", na.rm = TRUE)
  ) +
  declare_assignment(arm = complete_ra(N, prob_each = c(0.25, 0.25, 0.25, 0.25), conditions = c("change", "change_level", "cf_treatment", "cf_control"))) +
  declare_measurement(
    cf_info = case_when(arm == "cf_treatment" ~ "treatment", arm == "cf_control" ~ "control"),
    fmt = case_when(arm == "change" ~ "change", arm == "change_level" ~ "change_level"),
    Y_blocked = case_when(arm == "cf_treatment" ~ Y_blocked_info_treatment, arm == "cf_control" ~ Y_blocked_info_control),
    tau_blocked = case_when(arm == "cf_treatment" ~ tau_blocked_info_treatment, arm == "cf_control" ~ tau_blocked_info_control),
    YC_blocked = case_when(arm == "change" ~ YC_blocked_fmt_change, arm == "change_level" ~ YC_blocked_fmt_change_level, arm == "cf_treatment" ~ sign(tau_blocked_info_treatment), arm == "cf_control" ~ sign(tau_blocked_info_control)),
    any_blocked = as.numeric(YC_blocked != 0),
    Y_death = case_when(arm == "cf_treatment" ~ Y_death_info_treatment, arm == "cf_control" ~ Y_death_info_control),
    tau_death = case_when(arm == "cf_treatment" ~ tau_death_info_treatment, arm == "cf_control" ~ tau_death_info_control),
    YC_death = case_when(arm == "change" ~ YC_death_fmt_change, arm == "change_level" ~ YC_death_fmt_change_level, arm == "cf_treatment" ~ sign(tau_death_info_treatment), arm == "cf_control" ~ sign(tau_death_info_control)),
    any_death = as.numeric(YC_death != 0),
    Y_disputed = case_when(arm == "cf_treatment" ~ Y_disputed_info_treatment, arm == "cf_control" ~ Y_disputed_info_control),
    tau_disputed = case_when(arm == "cf_treatment" ~ tau_disputed_info_treatment, arm == "cf_control" ~ tau_disputed_info_control),
    YC_disputed = case_when(arm == "change" ~ YC_disputed_fmt_change, arm == "change_level" ~ YC_disputed_fmt_change_level, arm == "cf_treatment" ~ sign(tau_disputed_info_treatment), arm == "cf_control" ~ sign(tau_disputed_info_control)),
    any_disputed = as.numeric(YC_disputed != 0),
    Y_trump = case_when(arm == "cf_treatment" ~ Y_trump_info_treatment, arm == "cf_control" ~ Y_trump_info_control),
    tau_trump = case_when(arm == "cf_treatment" ~ tau_trump_info_treatment, arm == "cf_control" ~ tau_trump_info_control),
    YC_trump = case_when(arm == "change" ~ YC_trump_fmt_change, arm == "change_level" ~ YC_trump_fmt_change_level, arm == "cf_treatment" ~ sign(tau_trump_info_treatment), arm == "cf_control" ~ sign(tau_trump_info_control)),
    any_trump = as.numeric(YC_trump != 0),
    Y_immigration = case_when(arm == "cf_treatment" ~ Y_immigration_info_treatment, arm == "cf_control" ~ Y_immigration_info_control),
    tau_immigration = case_when(arm == "cf_treatment" ~ tau_immigration_info_treatment, arm == "cf_control" ~ tau_immigration_info_control),
    YC_immigration = case_when(arm == "change" ~ YC_immigration_fmt_change, arm == "change_level" ~ YC_immigration_fmt_change_level, arm == "cf_treatment" ~ sign(tau_immigration_info_treatment), arm == "cf_control" ~ sign(tau_immigration_info_control)),
    any_immigration = as.numeric(YC_immigration != 0),
    Y_charters = case_when(arm == "cf_treatment" ~ Y_charters_info_treatment, arm == "cf_control" ~ Y_charters_info_control),
    tau_charters = case_when(arm == "cf_treatment" ~ tau_charters_info_treatment, arm == "cf_control" ~ tau_charters_info_control),
    YC_charters = case_when(arm == "change" ~ YC_charters_fmt_change, arm == "change_level" ~ YC_charters_fmt_change_level, arm == "cf_treatment" ~ sign(tau_charters_info_treatment), arm == "cf_control" ~ sign(tau_charters_info_control)),
    any_charters = as.numeric(YC_charters != 0),
    Y_tax = case_when(arm == "cf_treatment" ~ Y_tax_info_treatment, arm == "cf_control" ~ Y_tax_info_control),
    tau_tax = case_when(arm == "cf_treatment" ~ tau_tax_info_treatment, arm == "cf_control" ~ tau_tax_info_control),
    YC_tax = case_when(arm == "change" ~ YC_tax_fmt_change, arm == "change_level" ~ YC_tax_fmt_change_level, arm == "cf_treatment" ~ sign(tau_tax_info_treatment), arm == "cf_control" ~ sign(tau_tax_info_control)),
    any_tax = as.numeric(YC_tax != 0),
    Y_undisputed = case_when(arm == "cf_treatment" ~ Y_undisputed_info_treatment, arm == "cf_control" ~ Y_undisputed_info_control),
    tau_undisputed = case_when(arm == "cf_treatment" ~ tau_undisputed_info_treatment, arm == "cf_control" ~ tau_undisputed_info_control),
    YC_undisputed = case_when(arm == "change" ~ YC_undisputed_fmt_change, arm == "change_level" ~ YC_undisputed_fmt_change_level, arm == "cf_treatment" ~ sign(tau_undisputed_info_treatment), arm == "cf_control" ~ sign(tau_undisputed_info_control)),
    any_undisputed = as.numeric(YC_undisputed != 0)
  ) +
  declare_estimator(Y_blocked ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_blocked_democrat", label = "ate_blocked_democrat DIM") +
  declare_estimator(Y_blocked ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_blocked_democrat", label = "ate_blocked_democrat Lin") +
  declare_estimator(tau_blocked ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_blocked_democrat", label = "ate_blocked_democrat CATE") +
  declare_estimator(Y_blocked ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_blocked_republican", label = "ate_blocked_republican DIM") +
  declare_estimator(Y_blocked ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_blocked_republican", label = "ate_blocked_republican Lin") +
  declare_estimator(tau_blocked ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_blocked_republican", label = "ate_blocked_republican CATE") +
  declare_estimator(Y_death ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_death_democrat", label = "ate_death_democrat DIM") +
  declare_estimator(Y_death ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_death_democrat", label = "ate_death_democrat Lin") +
  declare_estimator(tau_death ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_death_democrat", label = "ate_death_democrat CATE") +
  declare_estimator(Y_death ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_death_republican", label = "ate_death_republican DIM") +
  declare_estimator(Y_death ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_death_republican", label = "ate_death_republican Lin") +
  declare_estimator(tau_death ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_death_republican", label = "ate_death_republican CATE") +
  declare_estimator(Y_disputed ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_disputed_democrat", label = "ate_disputed_democrat DIM") +
  declare_estimator(Y_disputed ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_disputed_democrat", label = "ate_disputed_democrat Lin") +
  declare_estimator(tau_disputed ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_disputed_democrat", label = "ate_disputed_democrat CATE") +
  declare_estimator(Y_disputed ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_disputed_republican", label = "ate_disputed_republican DIM") +
  declare_estimator(Y_disputed ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_disputed_republican", label = "ate_disputed_republican Lin") +
  declare_estimator(tau_disputed ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_disputed_republican", label = "ate_disputed_republican CATE") +
  declare_estimator(Y_trump ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_trump_democrat", label = "ate_trump_democrat DIM") +
  declare_estimator(Y_trump ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_trump_democrat", label = "ate_trump_democrat Lin") +
  declare_estimator(tau_trump ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_trump_democrat", label = "ate_trump_democrat CATE") +
  declare_estimator(Y_trump ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_trump_republican", label = "ate_trump_republican DIM") +
  declare_estimator(Y_trump ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_trump_republican", label = "ate_trump_republican Lin") +
  declare_estimator(tau_trump ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_trump_republican", label = "ate_trump_republican CATE") +
  declare_estimator(Y_immigration ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_immigration_democrat", label = "ate_immigration_democrat DIM") +
  declare_estimator(Y_immigration ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_immigration_democrat", label = "ate_immigration_democrat Lin") +
  declare_estimator(tau_immigration ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_immigration_democrat", label = "ate_immigration_democrat CATE") +
  declare_estimator(Y_immigration ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_immigration_republican", label = "ate_immigration_republican DIM") +
  declare_estimator(Y_immigration ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_immigration_republican", label = "ate_immigration_republican Lin") +
  declare_estimator(tau_immigration ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_immigration_republican", label = "ate_immigration_republican CATE") +
  declare_estimator(Y_charters ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_charters_democrat", label = "ate_charters_democrat DIM") +
  declare_estimator(Y_charters ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_charters_democrat", label = "ate_charters_democrat Lin") +
  declare_estimator(tau_charters ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_charters_democrat", label = "ate_charters_democrat CATE") +
  declare_estimator(Y_charters ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_charters_republican", label = "ate_charters_republican DIM") +
  declare_estimator(Y_charters ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_charters_republican", label = "ate_charters_republican Lin") +
  declare_estimator(tau_charters ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_charters_republican", label = "ate_charters_republican CATE") +
  declare_estimator(Y_tax ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_tax_democrat", label = "ate_tax_democrat DIM") +
  declare_estimator(Y_tax ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_tax_democrat", label = "ate_tax_democrat Lin") +
  declare_estimator(tau_tax ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_tax_democrat", label = "ate_tax_democrat CATE") +
  declare_estimator(Y_tax ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_tax_republican", label = "ate_tax_republican DIM") +
  declare_estimator(Y_tax ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_tax_republican", label = "ate_tax_republican Lin") +
  declare_estimator(tau_tax ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_tax_republican", label = "ate_tax_republican CATE") +
  declare_estimator(Y_undisputed ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_undisputed_democrat", label = "ate_undisputed_democrat DIM") +
  declare_estimator(Y_undisputed ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_undisputed_democrat", label = "ate_undisputed_democrat Lin") +
  declare_estimator(tau_undisputed ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_undisputed_democrat", label = "ate_undisputed_democrat CATE") +
  declare_estimator(Y_undisputed ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_undisputed_republican", label = "ate_undisputed_republican DIM") +
  declare_estimator(Y_undisputed ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_undisputed_republican", label = "ate_undisputed_republican Lin") +
  declare_estimator(tau_undisputed ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_undisputed_republican", label = "ate_undisputed_republican CATE") +
  declare_estimator(YC_blocked ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_blocked_democrat", label = "ml_change_blocked_democrat ML") +
  declare_estimator(YC_blocked ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_blocked_democrat", label = "ml_change_level_blocked_democrat ML") +
  declare_estimator(YC_blocked ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_blocked_democrat", label = "ml_cf_blocked_democrat ML") +
  declare_estimator(YC_blocked ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_blocked_republican", label = "ml_change_blocked_republican ML") +
  declare_estimator(YC_blocked ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_blocked_republican", label = "ml_change_level_blocked_republican ML") +
  declare_estimator(YC_blocked ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_blocked_republican", label = "ml_cf_blocked_republican ML") +
  declare_estimator(YC_death ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_death_democrat", label = "ml_change_death_democrat ML") +
  declare_estimator(YC_death ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_death_democrat", label = "ml_change_level_death_democrat ML") +
  declare_estimator(YC_death ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_death_democrat", label = "ml_cf_death_democrat ML") +
  declare_estimator(YC_death ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_death_republican", label = "ml_change_death_republican ML") +
  declare_estimator(YC_death ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_death_republican", label = "ml_change_level_death_republican ML") +
  declare_estimator(YC_death ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_death_republican", label = "ml_cf_death_republican ML") +
  declare_estimator(YC_disputed ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_disputed_democrat", label = "ml_change_disputed_democrat ML") +
  declare_estimator(YC_disputed ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_disputed_democrat", label = "ml_change_level_disputed_democrat ML") +
  declare_estimator(YC_disputed ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_disputed_democrat", label = "ml_cf_disputed_democrat ML") +
  declare_estimator(YC_disputed ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_disputed_republican", label = "ml_change_disputed_republican ML") +
  declare_estimator(YC_disputed ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_disputed_republican", label = "ml_change_level_disputed_republican ML") +
  declare_estimator(YC_disputed ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_disputed_republican", label = "ml_cf_disputed_republican ML") +
  declare_estimator(YC_trump ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_trump_democrat", label = "ml_change_trump_democrat ML") +
  declare_estimator(YC_trump ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_trump_democrat", label = "ml_change_level_trump_democrat ML") +
  declare_estimator(YC_trump ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_trump_democrat", label = "ml_cf_trump_democrat ML") +
  declare_estimator(YC_trump ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_trump_republican", label = "ml_change_trump_republican ML") +
  declare_estimator(YC_trump ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_trump_republican", label = "ml_change_level_trump_republican ML") +
  declare_estimator(YC_trump ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_trump_republican", label = "ml_cf_trump_republican ML") +
  declare_estimator(YC_immigration ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_immigration_democrat", label = "ml_change_immigration_democrat ML") +
  declare_estimator(YC_immigration ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_immigration_democrat", label = "ml_change_level_immigration_democrat ML") +
  declare_estimator(YC_immigration ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_immigration_democrat", label = "ml_cf_immigration_democrat ML") +
  declare_estimator(YC_immigration ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_immigration_republican", label = "ml_change_immigration_republican ML") +
  declare_estimator(YC_immigration ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_immigration_republican", label = "ml_change_level_immigration_republican ML") +
  declare_estimator(YC_immigration ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_immigration_republican", label = "ml_cf_immigration_republican ML") +
  declare_estimator(YC_charters ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_charters_democrat", label = "ml_change_charters_democrat ML") +
  declare_estimator(YC_charters ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_charters_democrat", label = "ml_change_level_charters_democrat ML") +
  declare_estimator(YC_charters ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_charters_democrat", label = "ml_cf_charters_democrat ML") +
  declare_estimator(YC_charters ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_charters_republican", label = "ml_change_charters_republican ML") +
  declare_estimator(YC_charters ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_charters_republican", label = "ml_change_level_charters_republican ML") +
  declare_estimator(YC_charters ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_charters_republican", label = "ml_cf_charters_republican ML") +
  declare_estimator(YC_tax ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_tax_democrat", label = "ml_change_tax_democrat ML") +
  declare_estimator(YC_tax ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_tax_democrat", label = "ml_change_level_tax_democrat ML") +
  declare_estimator(YC_tax ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_tax_democrat", label = "ml_cf_tax_democrat ML") +
  declare_estimator(YC_tax ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_tax_republican", label = "ml_change_tax_republican ML") +
  declare_estimator(YC_tax ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_tax_republican", label = "ml_change_level_tax_republican ML") +
  declare_estimator(YC_tax ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_tax_republican", label = "ml_cf_tax_republican ML") +
  declare_estimator(YC_undisputed ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_undisputed_democrat", label = "ml_change_undisputed_democrat ML") +
  declare_estimator(YC_undisputed ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_change_level_undisputed_democrat", label = "ml_change_level_undisputed_democrat ML") +
  declare_estimator(YC_undisputed ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Democrat", term = "(Intercept)", inquiry = "ml_cf_undisputed_democrat", label = "ml_cf_undisputed_democrat ML") +
  declare_estimator(YC_undisputed ~ 1, clusters = id, subset = arm == "change" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_undisputed_republican", label = "ml_change_undisputed_republican ML") +
  declare_estimator(YC_undisputed ~ 1, clusters = id, subset = arm == "change_level" & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_change_level_undisputed_republican", label = "ml_change_level_undisputed_republican ML") +
  declare_estimator(YC_undisputed ~ 1, clusters = id, subset = arm %in% c("cf_treatment", "cf_control") & pid_3 == "Republican", term = "(Intercept)", inquiry = "ml_cf_undisputed_republican", label = "ml_cf_undisputed_republican ML") +
  declare_estimator(any_blocked ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_blocked_democrat", label = "any_blocked_democrat Sub") +
  declare_estimator(YC_blocked ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_blocked_democrat", label = "mean_blocked_democrat Sub") +
  declare_estimator(any_blocked ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_blocked_republican", label = "any_blocked_republican Sub") +
  declare_estimator(YC_blocked ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_blocked_republican", label = "mean_blocked_republican Sub") +
  declare_estimator(any_death ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_death_democrat", label = "any_death_democrat Sub") +
  declare_estimator(YC_death ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_death_democrat", label = "mean_death_democrat Sub") +
  declare_estimator(any_death ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_death_republican", label = "any_death_republican Sub") +
  declare_estimator(YC_death ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_death_republican", label = "mean_death_republican Sub") +
  declare_estimator(any_disputed ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_disputed_democrat", label = "any_disputed_democrat Sub") +
  declare_estimator(YC_disputed ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_disputed_democrat", label = "mean_disputed_democrat Sub") +
  declare_estimator(any_disputed ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_disputed_republican", label = "any_disputed_republican Sub") +
  declare_estimator(YC_disputed ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_disputed_republican", label = "mean_disputed_republican Sub") +
  declare_estimator(any_trump ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_trump_democrat", label = "any_trump_democrat Sub") +
  declare_estimator(YC_trump ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_trump_democrat", label = "mean_trump_democrat Sub") +
  declare_estimator(any_trump ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_trump_republican", label = "any_trump_republican Sub") +
  declare_estimator(YC_trump ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_trump_republican", label = "mean_trump_republican Sub") +
  declare_estimator(any_immigration ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_immigration_democrat", label = "any_immigration_democrat Sub") +
  declare_estimator(YC_immigration ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_immigration_democrat", label = "mean_immigration_democrat Sub") +
  declare_estimator(any_immigration ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_immigration_republican", label = "any_immigration_republican Sub") +
  declare_estimator(YC_immigration ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_immigration_republican", label = "mean_immigration_republican Sub") +
  declare_estimator(any_charters ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_charters_democrat", label = "any_charters_democrat Sub") +
  declare_estimator(YC_charters ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_charters_democrat", label = "mean_charters_democrat Sub") +
  declare_estimator(any_charters ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_charters_republican", label = "any_charters_republican Sub") +
  declare_estimator(YC_charters ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_charters_republican", label = "mean_charters_republican Sub") +
  declare_estimator(any_tax ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_tax_democrat", label = "any_tax_democrat Sub") +
  declare_estimator(YC_tax ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_tax_democrat", label = "mean_tax_democrat Sub") +
  declare_estimator(any_tax ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_tax_republican", label = "any_tax_republican Sub") +
  declare_estimator(YC_tax ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_tax_republican", label = "mean_tax_republican Sub") +
  declare_estimator(any_undisputed ~ fmt, clusters = id, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_undisputed_democrat", label = "any_undisputed_democrat Sub") +
  declare_estimator(YC_undisputed ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_undisputed_democrat", label = "mean_undisputed_democrat Sub") +
  declare_estimator(any_undisputed ~ fmt, clusters = id, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_undisputed_republican", label = "any_undisputed_republican Sub") +
  declare_estimator(YC_undisputed ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_undisputed_republican", label = "mean_undisputed_republican Sub")

