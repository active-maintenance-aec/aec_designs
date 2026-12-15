# Flores and Coppock (2018), Experiment 2: variations for a future design ----
# Run from the repository root. Holds five models fixed: Spanish-ad effects of 0, 0.1, and 0.2
# control-cell standard deviations on each candidate's four outcomes (and, for linked fate, the same
# effect of the Spanish survey), which trace out power, and the copula OLS model at rho = 0 and 1,
# which fills in the unrevealed cells with effects that vary across respondents. Every estimator relies
# only on random assignment, so the copula models serve to check the standard errors and coverage, not
# an estimator's assumption. Two axes vary. The number of respondents (840 to 6,700) always resamples
# respondents from the completed schedule with replacement, the original N included, because the 1,681
# are a finite population; the as-run assignment (independent draws over the eight cells) is defined for
# any N, so the baseline is the design as run. Whether the survey-language factor earns its place
# compares the 2 x 2 x 2 with an ad-only design, in which every respondent takes the survey in English
# and only the two ads' languages are assigned (four cells). The two designs share the eight ad
# inquiries; the ad-only design cannot answer the survey-language or interaction inquiries, so those are
# reported for the 2 x 2 x 2 alone. The ad inquiry differs in one respect: the 2 x 2 x 2 averages the ad's
# effect over the two survey languages, while the ad-only design measures it in the English survey; the two
# are equal under every ex ante model and differ by half the interaction under the copula models
# (mean_estimand shows both). Writes output/variations.csv.

source("studies/flores_coppock_2018_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/flores_coppock_2018_study_2/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
schedule_gate <- check_schedules(schedules, output_dir, "_Z_")
print(schedule_gate)
stopifnot(schedule_gate$max_difference == 0, schedule_gate$na_mismatch == 0)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0",
  "Copula OLS, rho = 0", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("_Z_")))

# The 2 x 2 x 2 as run, with the number of respondents as a parameter ----
model <- variation_models[1]
n <- 1681

factorial_design <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ad_vela_general = mean((vela_general_Z_vs_ce_se - vela_general_Z_ve_ce_se + vela_general_Z_vs_ce_ss - vela_general_Z_ve_ce_ss + vela_general_Z_vs_cs_se - vela_general_Z_ve_cs_se + vela_general_Z_vs_cs_ss - vela_general_Z_ve_cs_ss) / 4, na.rm = TRUE),
    ad_vela_like = mean((vela_like_Z_vs_ce_se - vela_like_Z_ve_ce_se + vela_like_Z_vs_ce_ss - vela_like_Z_ve_ce_ss + vela_like_Z_vs_cs_se - vela_like_Z_ve_cs_se + vela_like_Z_vs_cs_ss - vela_like_Z_ve_cs_ss) / 4, na.rm = TRUE),
    ad_vela_cares = mean((vela_cares_Z_vs_ce_se - vela_cares_Z_ve_ce_se + vela_cares_Z_vs_ce_ss - vela_cares_Z_ve_ce_ss + vela_cares_Z_vs_cs_se - vela_cares_Z_ve_cs_se + vela_cares_Z_vs_cs_ss - vela_cares_Z_ve_cs_ss) / 4, na.rm = TRUE),
    ad_vela_confidence = mean((vela_confidence_Z_vs_ce_se - vela_confidence_Z_ve_ce_se + vela_confidence_Z_vs_ce_ss - vela_confidence_Z_ve_ce_ss + vela_confidence_Z_vs_cs_se - vela_confidence_Z_ve_cs_se + vela_confidence_Z_vs_cs_ss - vela_confidence_Z_ve_cs_ss) / 4, na.rm = TRUE),
    ad_coffman_general = mean((coffman_general_Z_ve_cs_se - coffman_general_Z_ve_ce_se + coffman_general_Z_ve_cs_ss - coffman_general_Z_ve_ce_ss + coffman_general_Z_vs_cs_se - coffman_general_Z_vs_ce_se + coffman_general_Z_vs_cs_ss - coffman_general_Z_vs_ce_ss) / 4, na.rm = TRUE),
    ad_coffman_like = mean((coffman_like_Z_ve_cs_se - coffman_like_Z_ve_ce_se + coffman_like_Z_ve_cs_ss - coffman_like_Z_ve_ce_ss + coffman_like_Z_vs_cs_se - coffman_like_Z_vs_ce_se + coffman_like_Z_vs_cs_ss - coffman_like_Z_vs_ce_ss) / 4, na.rm = TRUE),
    ad_coffman_cares = mean((coffman_cares_Z_ve_cs_se - coffman_cares_Z_ve_ce_se + coffman_cares_Z_ve_cs_ss - coffman_cares_Z_ve_ce_ss + coffman_cares_Z_vs_cs_se - coffman_cares_Z_vs_ce_se + coffman_cares_Z_vs_cs_ss - coffman_cares_Z_vs_ce_ss) / 4, na.rm = TRUE),
    ad_coffman_confidence = mean((coffman_confidence_Z_ve_cs_se - coffman_confidence_Z_ve_ce_se + coffman_confidence_Z_ve_cs_ss - coffman_confidence_Z_ve_ce_ss + coffman_confidence_Z_vs_cs_se - coffman_confidence_Z_vs_ce_se + coffman_confidence_Z_vs_cs_ss - coffman_confidence_Z_vs_ce_ss) / 4, na.rm = TRUE),
    survey_linked_fate = mean((linked_fate_Z_ve_ce_ss - linked_fate_Z_ve_ce_se + linked_fate_Z_ve_cs_ss - linked_fate_Z_ve_cs_se + linked_fate_Z_vs_ce_ss - linked_fate_Z_vs_ce_se + linked_fate_Z_vs_cs_ss - linked_fate_Z_vs_cs_se) / 4, na.rm = TRUE),
    interaction_vela_general = mean((((vela_general_Z_vs_ce_ss - vela_general_Z_ve_ce_ss) - (vela_general_Z_vs_ce_se - vela_general_Z_ve_ce_se)) + ((vela_general_Z_vs_cs_ss - vela_general_Z_ve_cs_ss) - (vela_general_Z_vs_cs_se - vela_general_Z_ve_cs_se))) / 2, na.rm = TRUE),
    interaction_vela_like = mean((((vela_like_Z_vs_ce_ss - vela_like_Z_ve_ce_ss) - (vela_like_Z_vs_ce_se - vela_like_Z_ve_ce_se)) + ((vela_like_Z_vs_cs_ss - vela_like_Z_ve_cs_ss) - (vela_like_Z_vs_cs_se - vela_like_Z_ve_cs_se))) / 2, na.rm = TRUE),
    interaction_vela_cares = mean((((vela_cares_Z_vs_ce_ss - vela_cares_Z_ve_ce_ss) - (vela_cares_Z_vs_ce_se - vela_cares_Z_ve_ce_se)) + ((vela_cares_Z_vs_cs_ss - vela_cares_Z_ve_cs_ss) - (vela_cares_Z_vs_cs_se - vela_cares_Z_ve_cs_se))) / 2, na.rm = TRUE),
    interaction_vela_confidence = mean((((vela_confidence_Z_vs_ce_ss - vela_confidence_Z_ve_ce_ss) - (vela_confidence_Z_vs_ce_se - vela_confidence_Z_ve_ce_se)) + ((vela_confidence_Z_vs_cs_ss - vela_confidence_Z_ve_cs_ss) - (vela_confidence_Z_vs_cs_se - vela_confidence_Z_ve_cs_se))) / 2, na.rm = TRUE),
    interaction_coffman_general = mean((((coffman_general_Z_ve_cs_ss - coffman_general_Z_ve_ce_ss) - (coffman_general_Z_ve_cs_se - coffman_general_Z_ve_ce_se)) + ((coffman_general_Z_vs_cs_ss - coffman_general_Z_vs_ce_ss) - (coffman_general_Z_vs_cs_se - coffman_general_Z_vs_ce_se))) / 2, na.rm = TRUE),
    interaction_coffman_like = mean((((coffman_like_Z_ve_cs_ss - coffman_like_Z_ve_ce_ss) - (coffman_like_Z_ve_cs_se - coffman_like_Z_ve_ce_se)) + ((coffman_like_Z_vs_cs_ss - coffman_like_Z_vs_ce_ss) - (coffman_like_Z_vs_cs_se - coffman_like_Z_vs_ce_se))) / 2, na.rm = TRUE),
    interaction_coffman_cares = mean((((coffman_cares_Z_ve_cs_ss - coffman_cares_Z_ve_ce_ss) - (coffman_cares_Z_ve_cs_se - coffman_cares_Z_ve_ce_se)) + ((coffman_cares_Z_vs_cs_ss - coffman_cares_Z_vs_ce_ss) - (coffman_cares_Z_vs_cs_se - coffman_cares_Z_vs_ce_se))) / 2, na.rm = TRUE),
    interaction_coffman_confidence = mean((((coffman_confidence_Z_ve_cs_ss - coffman_confidence_Z_ve_ce_ss) - (coffman_confidence_Z_ve_cs_se - coffman_confidence_Z_ve_ce_se)) + ((coffman_confidence_Z_vs_cs_ss - coffman_confidence_Z_vs_ce_ss) - (coffman_confidence_Z_vs_cs_se - coffman_confidence_Z_vs_ce_se))) / 2, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("ve_ce_se", "vs_ce_se", "ve_cs_se", "vs_cs_se", "ve_ce_ss", "vs_ce_ss", "ve_cs_ss", "vs_cs_ss"))) +
  declare_measurement(
    vela_general = reveal_outcomes(vela_general ~ Z),
    vela_like = reveal_outcomes(vela_like ~ Z),
    vela_cares = reveal_outcomes(vela_cares ~ Z),
    vela_confidence = reveal_outcomes(vela_confidence ~ Z),
    coffman_general = reveal_outcomes(coffman_general ~ Z),
    coffman_like = reveal_outcomes(coffman_like ~ Z),
    coffman_cares = reveal_outcomes(coffman_cares ~ Z),
    coffman_confidence = reveal_outcomes(coffman_confidence ~ Z),
    linked_fate = reveal_outcomes(linked_fate ~ Z)
  ) +
  declare_measurement(
    zv = as.numeric(startsWith(as.character(Z), "vs")),
    zc = as.numeric(grepl("_cs_", as.character(Z))),
    zs = as.numeric(endsWith(as.character(Z), "ss")),
    zv_c = zv - mean(zv),
    zc_c = zc - mean(zc),
    zs_c = zs - mean(zs),
    age_c = age - mean(age),
    female_c = female - mean(female),
    hhi_c = hhi - mean(hhi),
    pid_c = pid - mean(pid),
    region_2_c = region_2 - mean(region_2),
    region_3_c = region_3 - mean(region_3),
    region_4_c = region_4 - mean(region_4)
  ) +
  declare_estimator(vela_general ~ zv + zs, term = "zv", inquiry = "ad_vela_general", label = "ad_vela_general Additive") +
  declare_estimator(vela_like ~ zv + zs, term = "zv", inquiry = "ad_vela_like", label = "ad_vela_like Additive") +
  declare_estimator(vela_cares ~ zv + zs, term = "zv", inquiry = "ad_vela_cares", label = "ad_vela_cares Additive") +
  declare_estimator(vela_confidence ~ zv + zs, term = "zv", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Additive") +
  declare_estimator(coffman_general ~ zc + zs, term = "zc", inquiry = "ad_coffman_general", label = "ad_coffman_general Additive") +
  declare_estimator(coffman_like ~ zc + zs, term = "zc", inquiry = "ad_coffman_like", label = "ad_coffman_like Additive") +
  declare_estimator(coffman_cares ~ zc + zs, term = "zc", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Additive") +
  declare_estimator(coffman_confidence ~ zc + zs, term = "zc", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Additive") +
  declare_estimator(linked_fate ~ zs, term = "zs", inquiry = "survey_linked_fate", label = "survey_linked_fate Additive") +
  declare_estimator(vela_general ~ zv_c * zs_c, term = "zv_c", inquiry = "ad_vela_general", label = "ad_vela_general Saturated") +
  declare_estimator(vela_like ~ zv_c * zs_c, term = "zv_c", inquiry = "ad_vela_like", label = "ad_vela_like Saturated") +
  declare_estimator(vela_cares ~ zv_c * zs_c, term = "zv_c", inquiry = "ad_vela_cares", label = "ad_vela_cares Saturated") +
  declare_estimator(vela_confidence ~ zv_c * zs_c, term = "zv_c", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Saturated") +
  declare_estimator(coffman_general ~ zc_c * zs_c, term = "zc_c", inquiry = "ad_coffman_general", label = "ad_coffman_general Saturated") +
  declare_estimator(coffman_like ~ zc_c * zs_c, term = "zc_c", inquiry = "ad_coffman_like", label = "ad_coffman_like Saturated") +
  declare_estimator(coffman_cares ~ zc_c * zs_c, term = "zc_c", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Saturated") +
  declare_estimator(coffman_confidence ~ zc_c * zs_c, term = "zc_c", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Saturated") +
  declare_estimator(vela_general ~ zv_c * zs_c, term = "zv_c:zs_c", inquiry = "interaction_vela_general", label = "interaction_vela_general Saturated") +
  declare_estimator(vela_like ~ zv_c * zs_c, term = "zv_c:zs_c", inquiry = "interaction_vela_like", label = "interaction_vela_like Saturated") +
  declare_estimator(vela_cares ~ zv_c * zs_c, term = "zv_c:zs_c", inquiry = "interaction_vela_cares", label = "interaction_vela_cares Saturated") +
  declare_estimator(vela_confidence ~ zv_c * zs_c, term = "zv_c:zs_c", inquiry = "interaction_vela_confidence", label = "interaction_vela_confidence Saturated") +
  declare_estimator(coffman_general ~ zc_c * zs_c, term = "zc_c:zs_c", inquiry = "interaction_coffman_general", label = "interaction_coffman_general Saturated") +
  declare_estimator(coffman_like ~ zc_c * zs_c, term = "zc_c:zs_c", inquiry = "interaction_coffman_like", label = "interaction_coffman_like Saturated") +
  declare_estimator(coffman_cares ~ zc_c * zs_c, term = "zc_c:zs_c", inquiry = "interaction_coffman_cares", label = "interaction_coffman_cares Saturated") +
  declare_estimator(coffman_confidence ~ zc_c * zs_c, term = "zc_c:zs_c", inquiry = "interaction_coffman_confidence", label = "interaction_coffman_confidence Saturated") +
  declare_estimator(vela_general ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_general", label = "ad_vela_general Lin") +
  declare_estimator(vela_like ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_like", label = "ad_vela_like Lin") +
  declare_estimator(vela_cares ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_cares", label = "ad_vela_cares Lin") +
  declare_estimator(vela_confidence ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Lin") +
  declare_estimator(coffman_general ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_general", label = "ad_coffman_general Lin") +
  declare_estimator(coffman_like ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_like", label = "ad_coffman_like Lin") +
  declare_estimator(coffman_cares ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Lin") +
  declare_estimator(coffman_confidence ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Lin") +
  declare_estimator(linked_fate ~ zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zs_c", inquiry = "survey_linked_fate", label = "survey_linked_fate Lin") +
  declare_estimator(vela_general ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c:zs_c", inquiry = "interaction_vela_general", label = "interaction_vela_general Lin") +
  declare_estimator(vela_like ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c:zs_c", inquiry = "interaction_vela_like", label = "interaction_vela_like Lin") +
  declare_estimator(vela_cares ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c:zs_c", inquiry = "interaction_vela_cares", label = "interaction_vela_cares Lin") +
  declare_estimator(vela_confidence ~ zv_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c:zs_c", inquiry = "interaction_vela_confidence", label = "interaction_vela_confidence Lin") +
  declare_estimator(coffman_general ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c:zs_c", inquiry = "interaction_coffman_general", label = "interaction_coffman_general Lin") +
  declare_estimator(coffman_like ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c:zs_c", inquiry = "interaction_coffman_like", label = "interaction_coffman_like Lin") +
  declare_estimator(coffman_cares ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c:zs_c", inquiry = "interaction_coffman_cares", label = "interaction_coffman_cares Lin") +
  declare_estimator(coffman_confidence ~ zc_c * zs_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c:zs_c", inquiry = "interaction_coffman_confidence", label = "interaction_coffman_confidence Lin")

# The ad-only design: the survey is in English for everyone, and only the two ads' languages are assigned ----
ad_only_design <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ad_vela_general = mean((vela_general_Z_vs_ce_se - vela_general_Z_ve_ce_se + vela_general_Z_vs_cs_se - vela_general_Z_ve_cs_se) / 2, na.rm = TRUE),
    ad_vela_like = mean((vela_like_Z_vs_ce_se - vela_like_Z_ve_ce_se + vela_like_Z_vs_cs_se - vela_like_Z_ve_cs_se) / 2, na.rm = TRUE),
    ad_vela_cares = mean((vela_cares_Z_vs_ce_se - vela_cares_Z_ve_ce_se + vela_cares_Z_vs_cs_se - vela_cares_Z_ve_cs_se) / 2, na.rm = TRUE),
    ad_vela_confidence = mean((vela_confidence_Z_vs_ce_se - vela_confidence_Z_ve_ce_se + vela_confidence_Z_vs_cs_se - vela_confidence_Z_ve_cs_se) / 2, na.rm = TRUE),
    ad_coffman_general = mean((coffman_general_Z_ve_cs_se - coffman_general_Z_ve_ce_se + coffman_general_Z_vs_cs_se - coffman_general_Z_vs_ce_se) / 2, na.rm = TRUE),
    ad_coffman_like = mean((coffman_like_Z_ve_cs_se - coffman_like_Z_ve_ce_se + coffman_like_Z_vs_cs_se - coffman_like_Z_vs_ce_se) / 2, na.rm = TRUE),
    ad_coffman_cares = mean((coffman_cares_Z_ve_cs_se - coffman_cares_Z_ve_ce_se + coffman_cares_Z_vs_cs_se - coffman_cares_Z_vs_ce_se) / 2, na.rm = TRUE),
    ad_coffman_confidence = mean((coffman_confidence_Z_ve_cs_se - coffman_confidence_Z_ve_ce_se + coffman_confidence_Z_vs_cs_se - coffman_confidence_Z_vs_ce_se) / 2, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("ve_ce_se", "vs_ce_se", "ve_cs_se", "vs_cs_se"))) +
  declare_measurement(
    vela_general = reveal_outcomes(vela_general ~ Z),
    vela_like = reveal_outcomes(vela_like ~ Z),
    vela_cares = reveal_outcomes(vela_cares ~ Z),
    vela_confidence = reveal_outcomes(vela_confidence ~ Z),
    coffman_general = reveal_outcomes(coffman_general ~ Z),
    coffman_like = reveal_outcomes(coffman_like ~ Z),
    coffman_cares = reveal_outcomes(coffman_cares ~ Z),
    coffman_confidence = reveal_outcomes(coffman_confidence ~ Z)
  ) +
  declare_measurement(
    zv = as.numeric(startsWith(as.character(Z), "vs")),
    zc = as.numeric(grepl("_cs_", as.character(Z)))
  ) +
  declare_estimator(vela_general ~ zv, term = "zv", inquiry = "ad_vela_general", label = "ad_vela_general Additive") +
  declare_estimator(vela_like ~ zv, term = "zv", inquiry = "ad_vela_like", label = "ad_vela_like Additive") +
  declare_estimator(vela_cares ~ zv, term = "zv", inquiry = "ad_vela_cares", label = "ad_vela_cares Additive") +
  declare_estimator(vela_confidence ~ zv, term = "zv", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Additive") +
  declare_estimator(coffman_general ~ zc, term = "zc", inquiry = "ad_coffman_general", label = "ad_coffman_general Additive") +
  declare_estimator(coffman_like ~ zc, term = "zc", inquiry = "ad_coffman_like", label = "ad_coffman_like Additive") +
  declare_estimator(coffman_cares ~ zc, term = "zc", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Additive") +
  declare_estimator(coffman_confidence ~ zc, term = "zc", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Additive") +
  declare_estimator(vela_general ~ zv, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zv", inquiry = "ad_vela_general", label = "ad_vela_general Lin") +
  declare_estimator(vela_like ~ zv, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zv", inquiry = "ad_vela_like", label = "ad_vela_like Lin") +
  declare_estimator(vela_cares ~ zv, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zv", inquiry = "ad_vela_cares", label = "ad_vela_cares Lin") +
  declare_estimator(vela_confidence ~ zv, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zv", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Lin") +
  declare_estimator(coffman_general ~ zc, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zc", inquiry = "ad_coffman_general", label = "ad_coffman_general Lin") +
  declare_estimator(coffman_like ~ zc, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zc", inquiry = "ad_coffman_like", label = "ad_coffman_like Lin") +
  declare_estimator(coffman_cares ~ zc, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zc", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Lin") +
  declare_estimator(coffman_confidence ~ zc, .method = lm_lin, covariates = ~ age + female + hhi + pid + region_2 + region_3 + region_4, term = "zc", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("FLORES_SIMS", "500"))
sizes <- c(840, 1681, 3400, 6700)
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
diagnose_variation <- function(design, factorial) {
  diagnose_design(redesign(design, model = variation_models, n = sizes), sims = sims, bootstrap_sims = FALSE)$diagnosands_df |>
    as_tibble() |>
    mutate(factorial = factorial)
}
variations <-
  bind_rows(diagnose_variation(factorial_design, TRUE), diagnose_variation(ad_only_design, FALSE)) |>
  mutate(method = str_extract(estimator, "[A-Za-z]+$")) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, factorial, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims = n_sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
