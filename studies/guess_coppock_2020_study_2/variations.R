# Guess and Coppock (2020), Study 2: variations for a future design ----
# Run from the repository root. Holds five models fixed: ex ante effects that keep each arm's own
# spread (the first ex ante family gives every arm the placebo's control column, so a shared
# outcome, and its covariate-adjusted standard errors come out about half the real data's), of 0.1 and 0.2 placebo
# standard deviations of the two-pro-videos arm (information that favors a raise lifts both outcomes)
# and of -0.1 and -0.2 of the two-con-videos arm (it lowers them), and Copula OLS at rho = 0, a
# heterogeneous-effects model that checks the standard errors. The ex ante models trace out power to
# detect an effect of information of a size the field cares about (the paper's own question is
# whether counter-attitudinal information moves attitudes the wrong way, and the power to detect a
# wrong-signed effect of a given size among opponents (a pro arm) equals the power to detect that
# effect with the right sign). Every compared estimator relies only on random assignment (the
# adjusted ones add pre-treatment covariates additively, as the paper does), so no ex post model is
# chosen to break an assumption. Varies the number of respondents, the allocation (the as-run
# shares against no placebo and against more respondents in the two information arms, whose
# contrasts are the inquiries), and blocking on the pre-treatment group, the variable that defines
# the paper's groups. The estimators vary in what they adjust for: nothing ("Unadjusted"), the two
# pre-treatment items ("T1 outcomes"), or the paper's covariates, which include them ("Covariates").
# The realized respondents are a finite population, so every variation (the original N included)
# resamples rows from the completed schedule with replacement. The as-run assignment, independent
# draws over the seven types at their shares of 13 conditions, is defined for any N, so the baseline
# variation is the design as run. Each axis is varied from the baseline (N = 1,169, as-run shares,
# unblocked). Writes output/variations.csv.

source("studies/guess_coppock_2020_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/guess_coppock_2020_study_2/schedules.R")
print(check_schedules(schedules, output_dir, "^(amount_T2|favor_T2_recode)_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, own spread, ProYoung_ProOld arm, effect = 0.1, slope = 0", "Ex ante, own spread, ProYoung_ProOld arm, effect = 0.2, slope = 0",
  "Ex ante, own spread, ConYoung_ConOld arm, effect = -0.1, slope = 0", "Ex ante, own spread, ConYoung_ConOld arm, effect = -0.2, slope = 0",
  "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) select(s, -unit, -anon_id))

# The design, with the number of respondents, the shares of the placebo and of each information arm, and blocking as parameters ----
# The four pro-and-con arms split the rest equally. The as-run shares are 1/13 for the placebo and 2/13 for each other arm.
model <- variation_models[1]
n <- 1169
placebo_share <- 1 / 13
info_share <- 2 / 13
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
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
  declare_assignment(Z = if (blocked) {
    block_ra(blocks = group, prob_each = c(placebo_share, info_share, rep((1 - placebo_share - 2 * info_share) / 4, 4), info_share), conditions = c("Placebo", "ConYoung_ConOld", "ProOld_ConOld", "ProOld_ConYoung", "ProYoung_ConOld", "ProYoung_ConYoung", "ProYoung_ProOld"))
  } else {
    simple_ra(N, prob_each = c(placebo_share, info_share, rep((1 - placebo_share - 2 * info_share) / 4, 4), info_share), conditions = c("Placebo", "ConYoung_ConOld", "ProOld_ConOld", "ProOld_ConYoung", "ProYoung_ConOld", "ProYoung_ConYoung", "ProYoung_ProOld"))
  }) +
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

# Diagnosis ----
sims <- as.numeric(Sys.getenv("GC2_SIMS", "500"))
sizes <- as.numeric(str_split_1(Sys.getenv("GC2_SIZES", "1169,2500,5000,10000,20000"), ","))
by_n <- redesign(variation, model = variation_models, n = sizes)
by_allocation <- redesign(variation, model = variation_models, placebo_share = 0, info_share = c(2 / 12, 1 / 4))
by_blocking <- redesign(variation, model = variation_models, blocked = TRUE)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_allocation, by_blocking) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_remove(estimator, ",.*"),
    n = replace_na(n, 1169),
    placebo_share = replace_na(placebo_share, 1 / 13),
    info_share = replace_na(info_share, 2 / 13),
    blocked = replace_na(blocked, FALSE)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope, arm), by = "model") |>
  select(model, family, rho, effect, slope, arm, n, placebo_share, info_share, blocked, inquiry, method, n_sims, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
