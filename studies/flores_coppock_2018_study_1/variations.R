# Flores and Coppock (2018), Experiment 1: variations for a future design ----
# Run from the repository root. Holds five models fixed: Spanish-ad effects of 0, 0.1, and 0.2
# control-cell standard deviations (and, for linked fate, the same effect of the Spanish survey),
# which trace out power, and the copula OLS model at rho = 0 and 1, which fills in the unrevealed
# cells with effects that vary across respondents. Every estimator relies only on random
# assignment, so the copula models serve to check the standard errors and coverage, not an
# estimator's assumption. Two axes vary. The number of respondents (930 to 7,400) always
# resamples respondents from the completed schedule with replacement, the original N included,
# because the 1,862 are a finite population; the as-run assignment (independent draws over
# the four cells) is defined for any N, so the baseline is the design as run. Whether the
# survey-language factor earns its place compares the 2 x 2 with an ad-only design, in which
# every respondent takes the survey in English and only the ad's language is assigned. The two
# designs share the four ad inquiries; the ad-only design cannot answer the survey-language
# or interaction inquiries, so those are reported for the 2 x 2 alone. The ad inquiry differs in
# one respect: the 2 x 2 averages the ad's effect over the two survey languages, while the
# ad-only design measures it in the English survey; the two are equal under every ex ante
# model and differ by half the interaction under the copula models (mean_estimand shows both).
# Writes output/variations.csv.

source("studies/flores_coppock_2018_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/flores_coppock_2018_study_1/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0",
  "Copula OLS, rho = 0", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("_Z_")))

# The 2 x 2 as run, with the number of respondents as a parameter ----
model <- variation_models[1]
n <- 1862

factorial_design <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ad_general = mean((general_Z_es_ad_en_survey - general_Z_en_ad_en_survey + general_Z_es_ad_es_survey - general_Z_en_ad_es_survey) / 2, na.rm = TRUE),
    ad_like = mean((like_Z_es_ad_en_survey - like_Z_en_ad_en_survey + like_Z_es_ad_es_survey - like_Z_en_ad_es_survey) / 2, na.rm = TRUE),
    ad_cares = mean((cares_Z_es_ad_en_survey - cares_Z_en_ad_en_survey + cares_Z_es_ad_es_survey - cares_Z_en_ad_es_survey) / 2, na.rm = TRUE),
    ad_confidence = mean((confidence_Z_es_ad_en_survey - confidence_Z_en_ad_en_survey + confidence_Z_es_ad_es_survey - confidence_Z_en_ad_es_survey) / 2, na.rm = TRUE),
    survey_linked_fate = mean((linked_fate_Z_en_ad_es_survey - linked_fate_Z_en_ad_en_survey + linked_fate_Z_es_ad_es_survey - linked_fate_Z_es_ad_en_survey) / 2, na.rm = TRUE),
    interaction_general = mean(((general_Z_es_ad_es_survey - general_Z_en_ad_es_survey) - (general_Z_es_ad_en_survey - general_Z_en_ad_en_survey)), na.rm = TRUE),
    interaction_like = mean(((like_Z_es_ad_es_survey - like_Z_en_ad_es_survey) - (like_Z_es_ad_en_survey - like_Z_en_ad_en_survey)), na.rm = TRUE),
    interaction_cares = mean(((cares_Z_es_ad_es_survey - cares_Z_en_ad_es_survey) - (cares_Z_es_ad_en_survey - cares_Z_en_ad_en_survey)), na.rm = TRUE),
    interaction_confidence = mean(((confidence_Z_es_ad_es_survey - confidence_Z_en_ad_es_survey) - (confidence_Z_es_ad_en_survey - confidence_Z_en_ad_en_survey)), na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("en_ad_en_survey", "es_ad_en_survey", "en_ad_es_survey", "es_ad_es_survey"))) +
  declare_measurement(
    general = reveal_outcomes(general ~ Z),
    like = reveal_outcomes(like ~ Z),
    cares = reveal_outcomes(cares ~ Z),
    confidence = reveal_outcomes(confidence ~ Z),
    linked_fate = reveal_outcomes(linked_fate ~ Z)
  ) +
  declare_measurement(
    za = as.numeric(startsWith(as.character(Z), "es_ad")),
    zs = as.numeric(endsWith(as.character(Z), "es_survey")),
    za_c = za - mean(za),
    zs_c = zs - mean(zs),
    age_c = age - mean(age),
    female_c = female - mean(female),
    educ_c = educ - mean(educ),
    white_c = white - mean(white),
    black_c = black - mean(black),
    mexican_c = mexican - mean(mexican),
    cuban_c = cuban - mean(cuban)
  ) +
  declare_estimator(general ~ za + zs, term = "za", inquiry = "ad_general", label = "ad_general Additive") +
  declare_estimator(like ~ za + zs, term = "za", inquiry = "ad_like", label = "ad_like Additive") +
  declare_estimator(cares ~ za + zs, term = "za", inquiry = "ad_cares", label = "ad_cares Additive") +
  declare_estimator(confidence ~ za + zs, term = "za", inquiry = "ad_confidence", label = "ad_confidence Additive") +
  declare_estimator(linked_fate ~ zs, term = "zs", inquiry = "survey_linked_fate", label = "survey_linked_fate Additive") +
  declare_estimator(general ~ za_c * zs_c, term = "za_c", inquiry = "ad_general", label = "ad_general Saturated") +
  declare_estimator(like ~ za_c * zs_c, term = "za_c", inquiry = "ad_like", label = "ad_like Saturated") +
  declare_estimator(cares ~ za_c * zs_c, term = "za_c", inquiry = "ad_cares", label = "ad_cares Saturated") +
  declare_estimator(confidence ~ za_c * zs_c, term = "za_c", inquiry = "ad_confidence", label = "ad_confidence Saturated") +
  declare_estimator(linked_fate ~ za_c * zs_c, term = "zs_c", inquiry = "survey_linked_fate", label = "survey_linked_fate Saturated") +
  declare_estimator(general ~ za_c * zs_c, term = "za_c:zs_c", inquiry = "interaction_general", label = "interaction_general Saturated") +
  declare_estimator(like ~ za_c * zs_c, term = "za_c:zs_c", inquiry = "interaction_like", label = "interaction_like Saturated") +
  declare_estimator(cares ~ za_c * zs_c, term = "za_c:zs_c", inquiry = "interaction_cares", label = "interaction_cares Saturated") +
  declare_estimator(confidence ~ za_c * zs_c, term = "za_c:zs_c", inquiry = "interaction_confidence", label = "interaction_confidence Saturated") +
  declare_estimator(general ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c", inquiry = "ad_general", label = "ad_general Lin") +
  declare_estimator(like ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c", inquiry = "ad_like", label = "ad_like Lin") +
  declare_estimator(cares ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c", inquiry = "ad_cares", label = "ad_cares Lin") +
  declare_estimator(confidence ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c", inquiry = "ad_confidence", label = "ad_confidence Lin") +
  declare_estimator(linked_fate ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "zs_c", inquiry = "survey_linked_fate", label = "survey_linked_fate Lin") +
  declare_estimator(general ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c:zs_c", inquiry = "interaction_general", label = "interaction_general Lin") +
  declare_estimator(like ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c:zs_c", inquiry = "interaction_like", label = "interaction_like Lin") +
  declare_estimator(cares ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c:zs_c", inquiry = "interaction_cares", label = "interaction_cares Lin") +
  declare_estimator(confidence ~ za_c * zs_c * (age_c + female_c + educ_c + white_c + black_c + mexican_c + cuban_c), term = "za_c:zs_c", inquiry = "interaction_confidence", label = "interaction_confidence Lin")

# The ad-only design: the survey is in English for everyone, and only the ad's language is assigned ----
ad_only_design <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ad_general = mean(general_Z_es_ad_en_survey - general_Z_en_ad_en_survey, na.rm = TRUE),
    ad_like = mean(like_Z_es_ad_en_survey - like_Z_en_ad_en_survey, na.rm = TRUE),
    ad_cares = mean(cares_Z_es_ad_en_survey - cares_Z_en_ad_en_survey, na.rm = TRUE),
    ad_confidence = mean(confidence_Z_es_ad_en_survey - confidence_Z_en_ad_en_survey, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("en_ad_en_survey", "es_ad_en_survey"))) +
  declare_measurement(
    general = reveal_outcomes(general ~ Z),
    like = reveal_outcomes(like ~ Z),
    cares = reveal_outcomes(cares ~ Z),
    confidence = reveal_outcomes(confidence ~ Z)
  ) +
  declare_estimator(general ~ Z, term = "Zes_ad_en_survey", inquiry = "ad_general", label = "ad_general Additive") +
  declare_estimator(like ~ Z, term = "Zes_ad_en_survey", inquiry = "ad_like", label = "ad_like Additive") +
  declare_estimator(cares ~ Z, term = "Zes_ad_en_survey", inquiry = "ad_cares", label = "ad_cares Additive") +
  declare_estimator(confidence ~ Z, term = "Zes_ad_en_survey", inquiry = "ad_confidence", label = "ad_confidence Additive") +
  declare_estimator(general ~ Z, .method = lm_lin, covariates = ~ age + female + educ + white + black + mexican + cuban, term = "Zes_ad_en_survey", inquiry = "ad_general", label = "ad_general Lin") +
  declare_estimator(like ~ Z, .method = lm_lin, covariates = ~ age + female + educ + white + black + mexican + cuban, term = "Zes_ad_en_survey", inquiry = "ad_like", label = "ad_like Lin") +
  declare_estimator(cares ~ Z, .method = lm_lin, covariates = ~ age + female + educ + white + black + mexican + cuban, term = "Zes_ad_en_survey", inquiry = "ad_cares", label = "ad_cares Lin") +
  declare_estimator(confidence ~ Z, .method = lm_lin, covariates = ~ age + female + educ + white + black + mexican + cuban, term = "Zes_ad_en_survey", inquiry = "ad_confidence", label = "ad_confidence Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("FLORES_SIMS", "500"))
sizes <- c(930, 1862, 3700, 7400)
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
  select(model, family, rho, effect, slope, n, factorial, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
