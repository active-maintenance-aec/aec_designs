# Graham and Coppock (2021), Study 1: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante effects of 0 and 0.5 scale points
# of the information on the level (and, paired by row, 0 and -0.1 of asking the level question first
# on the mean change answer), the constant-effect model at the observed differences in means (which
# carries the paper's own drop in the share reporting any change), and the copula OLS model at rho = 1
# (heterogeneous effects, which carries the counterfactual format's guesses as observed). The
# estimators compared (the difference in means, Lin's adjustment, and the counterfactual-format
# estimate) are all unbiased for their own targets under random assignment, so no ex post model is
# chosen to break an assumption. The mean reported change under each format (`ml_`) is a descriptive
# quantity with no hypothesis, and its estimators are not varied. Varies the number of respondents,
# the share assigned to the two counterfactual formats (split equally between them, the rest split
# equally between the change and change-plus-level formats), and blocking on party. The realized
# respondents are a finite population, so every variation (the original N included) resamples
# respondents from the completed schedule with replacement; parties keep their realized proportions.
# The as-run assignment, complete random assignment over the four formats, is defined for any N, so
# the baseline variation is the design as run. Standard errors are HC2 here, not clustered on id,
# because a resampled respondent with a repeated id is a copy that a new sample would not contain.
# Each axis is varied from the baseline (417 respondents, half in the counterfactual formats,
# unblocked). Each design's diagnosands are written to output/cells/ as it finishes, and a rerun
# reads the cells it finds there (delete the folder after any change to the design). Writes
# output/variations.csv.

source("studies/graham_coppock_2021_study_1/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/graham_coppock_2021_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "^(Y|tau|YC)_[a-z]+_(info|fmt)_"))

# Models, trimmed to the columns the design reads ----
# redesign() copies every schedule into every design; untrimmed, parallel jobs exceed memory.
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.5, slope = 0", "Constant, observed DIM", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, id, pid_3, all_of(covariates), matches("^(Y|tau|YC)_[a-z]+_(info|fmt)_")))



model <- variation_models[1]
n <- 417
cf_share <- 0.5
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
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
  declare_assignment(arm = if (blocked) {
    block_ra(blocks = pid_3, prob_each = c((1 - cf_share) / 2, (1 - cf_share) / 2, cf_share / 2, cf_share / 2),
      conditions = c("change", "change_level", "cf_treatment", "cf_control"))
  } else {
    complete_ra(N, prob_each = c((1 - cf_share) / 2, (1 - cf_share) / 2, cf_share / 2, cf_share / 2),
      conditions = c("change", "change_level", "cf_treatment", "cf_control"))
  }) +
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
  declare_estimator(any_blocked ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_blocked_democrat", label = "any_blocked_democrat Sub") +
  declare_estimator(YC_blocked ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_blocked_democrat", label = "mean_blocked_democrat Sub") +
  declare_estimator(any_blocked ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_blocked_republican", label = "any_blocked_republican Sub") +
  declare_estimator(YC_blocked ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_blocked_republican", label = "mean_blocked_republican Sub") +
  declare_estimator(any_death ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_death_democrat", label = "any_death_democrat Sub") +
  declare_estimator(YC_death ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_death_democrat", label = "mean_death_democrat Sub") +
  declare_estimator(any_death ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_death_republican", label = "any_death_republican Sub") +
  declare_estimator(YC_death ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_death_republican", label = "mean_death_republican Sub") +
  declare_estimator(any_disputed ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_disputed_democrat", label = "any_disputed_democrat Sub") +
  declare_estimator(YC_disputed ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_disputed_democrat", label = "mean_disputed_democrat Sub") +
  declare_estimator(any_disputed ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_disputed_republican", label = "any_disputed_republican Sub") +
  declare_estimator(YC_disputed ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_disputed_republican", label = "mean_disputed_republican Sub") +
  declare_estimator(any_trump ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_trump_democrat", label = "any_trump_democrat Sub") +
  declare_estimator(YC_trump ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_trump_democrat", label = "mean_trump_democrat Sub") +
  declare_estimator(any_trump ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_trump_republican", label = "any_trump_republican Sub") +
  declare_estimator(YC_trump ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_trump_republican", label = "mean_trump_republican Sub") +
  declare_estimator(any_immigration ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_immigration_democrat", label = "any_immigration_democrat Sub") +
  declare_estimator(YC_immigration ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_immigration_democrat", label = "mean_immigration_democrat Sub") +
  declare_estimator(any_immigration ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_immigration_republican", label = "any_immigration_republican Sub") +
  declare_estimator(YC_immigration ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_immigration_republican", label = "mean_immigration_republican Sub") +
  declare_estimator(any_charters ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_charters_democrat", label = "any_charters_democrat Sub") +
  declare_estimator(YC_charters ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_charters_democrat", label = "mean_charters_democrat Sub") +
  declare_estimator(any_charters ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_charters_republican", label = "any_charters_republican Sub") +
  declare_estimator(YC_charters ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_charters_republican", label = "mean_charters_republican Sub") +
  declare_estimator(any_tax ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_tax_democrat", label = "any_tax_democrat Sub") +
  declare_estimator(YC_tax ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_tax_democrat", label = "mean_tax_democrat Sub") +
  declare_estimator(any_tax ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_tax_republican", label = "any_tax_republican Sub") +
  declare_estimator(YC_tax ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_tax_republican", label = "mean_tax_republican Sub") +
  declare_estimator(any_undisputed ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "any_undisputed_democrat", label = "any_undisputed_democrat Sub") +
  declare_estimator(YC_undisputed ~ fmt, subset = pid_3 == "Democrat", term = "fmtchange_level", inquiry = "mean_undisputed_democrat", label = "mean_undisputed_democrat Sub") +
  declare_estimator(any_undisputed ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "any_undisputed_republican", label = "any_undisputed_republican Sub") +
  declare_estimator(YC_undisputed ~ fmt, subset = pid_3 == "Republican", term = "fmtchange_level", inquiry = "mean_undisputed_republican", label = "mean_undisputed_republican Sub")


# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df drops a
# parameter that a redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("GC1_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(417, 1000, 2000, 4000))
by_share <- redesign(variation, model = variation_models, cf_share = c(0.34, 0.66))
by_blocking <- redesign(variation, model = variation_models, blocked = TRUE)
all_designs <- c(by_n, by_share, by_blocking)

cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- imap(unname(all_designs), \(design, i) {
  path <- file.path(cell_dir, str_c("variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i, " of ", length(all_designs))
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  cells |>
  list_rbind() |>
  bind_rows(tibble(n = numeric(), cf_share = numeric(), blocked = logical())) |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 417),
    cf_share = replace_na(cf_share, 0.5),
    blocked = replace_na(blocked, FALSE),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope, yc_effect), by = "model") |>
  select(model, family, rho, effect, slope, yc_effect, n, cf_share, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = 40, width = Inf)

