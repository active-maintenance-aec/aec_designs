# Guess and Coppock (2020), Study 1: variations for a future design ----
# Run from the repository root. Holds five models fixed: ex ante effects of 0.1 and 0.2 for the
# positive-information arm and -0.1 and -0.2 for the negative-information arm (in the units of
# schedules.R: scale standard deviations, and a fifth of the support item's range per unit), which
# trace out power, and Copula OLS at rho = 0, a heterogeneous-effects model that checks the standard
# errors. Every compared estimator relies only on random assignment (the adjusted ones add
# pre-treatment covariates additively, as the paper does), so no ex post model is chosen to break
# an assumption. Varies the number of respondents, the share assigned to control (the other two arms
# split the rest), and blocking on the pre-treatment support item, the variable that defines the
# paper's groups. The estimators vary in what they adjust for: nothing ("DIM"), the paper's
# covariates, the pre-treatment scale ("W1"), or both. The realized respondents are a finite
# population, so every variation (the original N included) resamples rows from the completed
# schedule with replacement. The as-run assignment, independent draws over the three arms with equal
# probabilities, is defined for any N, so the baseline variation is the design as run. Each axis is
# varied from the baseline (N = 2,122, control share 1/3, unblocked). Writes output/variations.csv.

source("studies/guess_coppock_2020_study_1/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/guess_coppock_2020_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "^W2_(scale|Q1)_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, pro_information arm, effect = 0.1, slope = 0", "Ex ante, pro_information arm, effect = 0.2, slope = 0",
  "Ex ante, con_information arm, effect = -0.1, slope = 0", "Ex ante, con_information arm, effect = -0.2, slope = 0",
  "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) select(s, -unit, -anon_id))

# The design, with the number of respondents, the control share, and blocking as parameters ----
model <- variation_models[1]
n <- 2122
share <- 1 / 3
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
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
  declare_assignment(Z = if (blocked) {
    block_ra(blocks = pro, prob_each = c(share, (1 - share) / 2, (1 - share) / 2), conditions = c("control", "pro_information", "con_information"))
  } else {
    simple_ra(N, prob_each = c(share, (1 - share) / 2, (1 - share) / 2), conditions = c("control", "pro_information", "con_information"))
  }) +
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

# Diagnosis ----
sims <- as.numeric(Sys.getenv("GC1_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(2122, 4000, 8000))
by_share <- redesign(variation, model = variation_models, share = c(0.2, 0.5))
by_blocking <- redesign(variation, model = variation_models, blocked = TRUE)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share, by_blocking) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_remove(estimator, ",.*"),
    n = replace_na(n, 2122),
    share = replace_na(share, 1 / 3),
    blocked = replace_na(blocked, FALSE)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
