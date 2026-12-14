# Flores and Coppock (2018), Experiment 1: the Jeb Bush ad, ad language by survey language ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each of the 1,862 bilingual respondents has a potential
# outcome in each of four cells (the ad in English or Spanish, the survey in English or
# Spanish) on five outcomes. Three kinds of inquiry, each the average over respondents:
#   ad_<outcome>             the effect of the Spanish ad, the mean of its two simple effects (in the
#                            English survey and in the Spanish survey), on the four candidate outcomes
#   survey_linked_fate       the effect of the Spanish survey on linked fate, likewise
#   interaction_<outcome>    the difference between the Spanish ad's effect in the Spanish survey and
#                            its effect in the English survey
# Respondents are assigned to the four cells by independent draws (cell sizes 462, 488, 452, 460).

model <- "Sharp null"
design <-
  declare_model(data = schedules[[model]]) +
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
