# Guess and Coppock (2020), Study 3: variations for a future design ----
# Run from the repository root. Holds five models fixed: ex ante persuasion effects of 0.1 and 0.2
# scale points per reading (a pro reading moves every respondent up by that much and a con
# reading down, in both outcomes), ex ante backlash effects of 0.1 and 0.2 points per reading
# (counter-attitudinal readings move respondents against their direction), and Copula OLS at
# rho = 0, a heterogeneous-effects model that checks the standard errors. The persuasion models
# trace out power to detect an effect of information; the backlash models trace out power to
# detect the sign reversal that the paper looks for. Every compared estimator relies only on
# random assignment (the adjusted ones add pre-treatment covariates additively, as the paper
# does), so no ex post model is chosen to break an assumption. Varies the number of respondents,
# the allocation (the as-run sixths against fifths with no Null Null arm, which the pro and con
# counts do not use: its indicator absorbs it in the unadjusted fit), and blocking on the
# pre-treatment group, the variable that defines the paper's groups. The estimators vary in what
# they adjust for: nothing ("Unadjusted"), the two pre-treatment outcomes ("T1 outcomes"), or the
# paper's covariates, which include them ("Covariates"). The realized respondents are a finite
# population, so every variation (the original N included) resamples rows from the completed
# schedule with replacement. The as-run assignment, independent draws over the six arms with equal
# probabilities, is defined for any N, so the baseline variation is the design as run. Each axis is
# varied from the baseline (N = 682, equal sixths, unblocked). Writes output/variations.csv.

source("studies/guess_coppock_2020_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/guess_coppock_2020_study_3/schedules.R")
print(check_schedules(schedules, output_dir, "^(support|deter)_recode_T2_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, persuasion, effect = 0.1, slope = 0", "Ex ante, persuasion, effect = 0.2, slope = 0",
  "Ex ante, backlash, effect = 0.1, slope = 0", "Ex ante, backlash, effect = 0.2, slope = 0",
  "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) select(s, -unit, -anon_id))

# The design, with the number of respondents, the Null Null share, and blocking as parameters ----
model <- variation_models[1]
n <- 682
null_share <- 1 / 6
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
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
  declare_assignment(Z = if (blocked) {
    block_ra(blocks = pro, prob_each = c(null_share, rep((1 - null_share) / 5, 5)), conditions = c("NN", "PC", "PN", "PP", "CN", "CC"))
  } else {
    simple_ra(N, prob_each = c(null_share, rep((1 - null_share) / 5, 5)), conditions = c("NN", "PC", "PN", "PP", "CN", "CC"))
  }) +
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

# Diagnosis ----
sims <- as.numeric(Sys.getenv("GC3_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(682, 1500, 3000, 6000))
by_share <- redesign(variation, model = variation_models, null_share = 0)
by_blocking <- redesign(variation, model = variation_models, blocked = TRUE)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share, by_blocking) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_remove(estimator, ",.*"),
    n = replace_na(n, 682),
    null_share = replace_na(null_share, 1 / 6),
    blocked = replace_na(blocked, FALSE)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope, arm), by = "model") |>
  select(model, family, rho, effect, slope, arm, n, null_share, blocked, inquiry, method, n_sims, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
