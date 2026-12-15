# Graham and Coppock (2021), Study 2b: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante effects of the information on
# the share answering 1 on the level of 0 and 0.05 (every topic and party), the constant-effect model at the
# observed difference in means, and the copula OLS model at rho = 1 (heterogeneous effects, which
# carries the counterfactual format's guesses as observed). The estimators compared (the
# difference in means, Lin's adjustment, and the counterfactual-format estimate) are all unbiased
# for their own targets under random assignment, so no ex post model is chosen to break an
# assumption. The mean reported change under each format (`ml_`) is a descriptive quantity with no
# hypothesis, and its estimators are not varied. Varies the number of respondents, the share
# assigned to the two counterfactual formats (split equally between them, the rest split equally
# between the change and simultaneous formats), and blocking on party. The realized respondents are a finite population, so every
# variation (the original N included) resamples respondents from the completed schedule with
# replacement; parties keep their realized proportions. The as-run
# assignment, independent draws over the four formats, is defined for any N, so the
# baseline variation is the design as run. Standard errors are HC2 here. Each axis is varied from
# the baseline (1,110 respondents, half in the counterfactual formats, unblocked; blocking on party
# uses complete assignment within party, the nearest blocked design). Each
# design's diagnosands are written to output/cells/ as it finishes, and a rerun reads the cells it
# finds there (delete the folder after any change to the design). Writes output/variations.csv.

source("studies/graham_coppock_2021_study_2b/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/graham_coppock_2021_study_2b/schedules.R")
print(check_schedules(schedules, output_dir, "^(Y|tau|YC)_[a-z_]+_(info|fmt)_"))

# Models, trimmed to the columns the design reads ----
# redesign() copies every schedule into every design; untrimmed, parallel jobs exceed memory.
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.05, slope = 0", "Constant, observed DIM", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, id, pid_3, all_of(covariates), matches("^(Y|tau|YC)_[a-z_]+_(info|fmt)_")))



model <- variation_models[1]
n <- 1110
cf_share <- 0.5
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ate_biden_hill_democrat = weighted.mean(Y_biden_hill_info_treatment - Y_biden_hill_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_biden_hill_republican = weighted.mean(Y_biden_hill_info_treatment - Y_biden_hill_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_dream_democrat = weighted.mean(Y_dream_info_treatment - Y_dream_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_dream_republican = weighted.mean(Y_dream_info_treatment - Y_dream_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_torture_democrat = weighted.mean(Y_torture_info_treatment - Y_torture_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_torture_republican = weighted.mean(Y_torture_info_treatment - Y_torture_info_control, pid_3 == "Republican", na.rm = TRUE),
    ate_coal_democrat = weighted.mean(Y_coal_info_treatment - Y_coal_info_control, pid_3 == "Democrat", na.rm = TRUE),
    ate_coal_republican = weighted.mean(Y_coal_info_treatment - Y_coal_info_control, pid_3 == "Republican", na.rm = TRUE)
  ) +
  declare_assignment(arm = if (blocked) {
    block_ra(blocks = pid_3, prob_each = c((1 - cf_share) / 2, cf_share / 2, cf_share / 2, (1 - cf_share) / 2),
      conditions = c("change", "cf_treatment", "cf_control", "simultaneous"))
  } else {
    simple_ra(N, prob_each = c((1 - cf_share) / 2, cf_share / 2, cf_share / 2, (1 - cf_share) / 2),
      conditions = c("change", "cf_treatment", "cf_control", "simultaneous"))
  }) +
  declare_measurement(
    cf_info = case_when(arm == "cf_treatment" ~ "treatment", arm == "cf_control" ~ "control"),
    Y_biden_hill = case_when(arm == "cf_treatment" ~ Y_biden_hill_info_treatment, arm == "cf_control" ~ Y_biden_hill_info_control),
    tau_biden_hill = case_when(arm == "cf_treatment" ~ tau_biden_hill_info_treatment, arm == "cf_control" ~ tau_biden_hill_info_control),
    tau_sim_biden_hill = if_else(arm == "simultaneous", tau_sim_biden_hill_fmt_simultaneous, NA_real_),
    YC_biden_hill = case_when(arm == "change" ~ YC_biden_hill_fmt_change, arm == "cf_treatment" ~ sign(tau_biden_hill_info_treatment), arm == "cf_control" ~ sign(tau_biden_hill_info_control), arm == "simultaneous" ~ sign(tau_sim_biden_hill_fmt_simultaneous)),
    Y_dream = case_when(arm == "cf_treatment" ~ Y_dream_info_treatment, arm == "cf_control" ~ Y_dream_info_control),
    tau_dream = case_when(arm == "cf_treatment" ~ tau_dream_info_treatment, arm == "cf_control" ~ tau_dream_info_control),
    tau_sim_dream = if_else(arm == "simultaneous", tau_sim_dream_fmt_simultaneous, NA_real_),
    YC_dream = case_when(arm == "change" ~ YC_dream_fmt_change, arm == "cf_treatment" ~ sign(tau_dream_info_treatment), arm == "cf_control" ~ sign(tau_dream_info_control), arm == "simultaneous" ~ sign(tau_sim_dream_fmt_simultaneous)),
    Y_torture = case_when(arm == "cf_treatment" ~ Y_torture_info_treatment, arm == "cf_control" ~ Y_torture_info_control),
    tau_torture = case_when(arm == "cf_treatment" ~ tau_torture_info_treatment, arm == "cf_control" ~ tau_torture_info_control),
    tau_sim_torture = if_else(arm == "simultaneous", tau_sim_torture_fmt_simultaneous, NA_real_),
    YC_torture = case_when(arm == "change" ~ YC_torture_fmt_change, arm == "cf_treatment" ~ sign(tau_torture_info_treatment), arm == "cf_control" ~ sign(tau_torture_info_control), arm == "simultaneous" ~ sign(tau_sim_torture_fmt_simultaneous)),
    Y_coal = case_when(arm == "cf_treatment" ~ Y_coal_info_treatment, arm == "cf_control" ~ Y_coal_info_control),
    tau_coal = case_when(arm == "cf_treatment" ~ tau_coal_info_treatment, arm == "cf_control" ~ tau_coal_info_control),
    tau_sim_coal = if_else(arm == "simultaneous", tau_sim_coal_fmt_simultaneous, NA_real_),
    YC_coal = case_when(arm == "change" ~ YC_coal_fmt_change, arm == "cf_treatment" ~ sign(tau_coal_info_treatment), arm == "cf_control" ~ sign(tau_coal_info_control), arm == "simultaneous" ~ sign(tau_sim_coal_fmt_simultaneous))
  ) +
  declare_estimator(Y_biden_hill ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_biden_hill_democrat", label = "ate_biden_hill_democrat DIM") +
  declare_estimator(Y_biden_hill ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_biden_hill_democrat", label = "ate_biden_hill_democrat Lin") +
  declare_estimator(tau_biden_hill ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_biden_hill_democrat", label = "ate_biden_hill_democrat CATE") +
  declare_estimator(tau_sim_biden_hill ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_biden_hill_democrat", label = "ate_biden_hill_democrat Simultaneous") +
  declare_estimator(Y_biden_hill ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_biden_hill_republican", label = "ate_biden_hill_republican DIM") +
  declare_estimator(Y_biden_hill ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_biden_hill_republican", label = "ate_biden_hill_republican Lin") +
  declare_estimator(tau_biden_hill ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_biden_hill_republican", label = "ate_biden_hill_republican CATE") +
  declare_estimator(tau_sim_biden_hill ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_biden_hill_republican", label = "ate_biden_hill_republican Simultaneous") +
  declare_estimator(Y_dream ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_dream_democrat", label = "ate_dream_democrat DIM") +
  declare_estimator(Y_dream ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_dream_democrat", label = "ate_dream_democrat Lin") +
  declare_estimator(tau_dream ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_dream_democrat", label = "ate_dream_democrat CATE") +
  declare_estimator(tau_sim_dream ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_dream_democrat", label = "ate_dream_democrat Simultaneous") +
  declare_estimator(Y_dream ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_dream_republican", label = "ate_dream_republican DIM") +
  declare_estimator(Y_dream ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_dream_republican", label = "ate_dream_republican Lin") +
  declare_estimator(tau_dream ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_dream_republican", label = "ate_dream_republican CATE") +
  declare_estimator(tau_sim_dream ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_dream_republican", label = "ate_dream_republican Simultaneous") +
  declare_estimator(Y_torture ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_torture_democrat", label = "ate_torture_democrat DIM") +
  declare_estimator(Y_torture ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_torture_democrat", label = "ate_torture_democrat Lin") +
  declare_estimator(tau_torture ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_torture_democrat", label = "ate_torture_democrat CATE") +
  declare_estimator(tau_sim_torture ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_torture_democrat", label = "ate_torture_democrat Simultaneous") +
  declare_estimator(Y_torture ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_torture_republican", label = "ate_torture_republican DIM") +
  declare_estimator(Y_torture ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_torture_republican", label = "ate_torture_republican Lin") +
  declare_estimator(tau_torture ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_torture_republican", label = "ate_torture_republican CATE") +
  declare_estimator(tau_sim_torture ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_torture_republican", label = "ate_torture_republican Simultaneous") +
  declare_estimator(Y_coal ~ cf_info, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_coal_democrat", label = "ate_coal_democrat DIM") +
  declare_estimator(Y_coal ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Democrat", term = "cf_infotreatment", inquiry = "ate_coal_democrat", label = "ate_coal_democrat Lin") +
  declare_estimator(tau_coal ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_coal_democrat", label = "ate_coal_democrat CATE") +
  declare_estimator(tau_sim_coal ~ 1, subset = pid_3 == "Democrat", term = "(Intercept)", inquiry = "ate_coal_democrat", label = "ate_coal_democrat Simultaneous") +
  declare_estimator(Y_coal ~ cf_info, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_coal_republican", label = "ate_coal_republican DIM") +
  declare_estimator(Y_coal ~ cf_info, .method = lm_lin, covariates = ~ ideo_7n + age + female + educ_5 + white, subset = pid_3 == "Republican", term = "cf_infotreatment", inquiry = "ate_coal_republican", label = "ate_coal_republican Lin") +
  declare_estimator(tau_coal ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_coal_republican", label = "ate_coal_republican CATE") +
  declare_estimator(tau_sim_coal ~ 1, subset = pid_3 == "Republican", term = "(Intercept)", inquiry = "ate_coal_republican", label = "ate_coal_republican Simultaneous")


# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df drops a
# parameter that a redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("GC2B_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(1110, 2500, 5000))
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
    n = replace_na(n, 1110),
    cf_share = replace_na(cf_share, 0.5),
    blocked = replace_na(blocked, FALSE),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, cf_share, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = 40, width = Inf)

