# Flores and Coppock (2018), Experiment 2: the Vela and Coffman ads, ad languages by survey language ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each of the 1,681 bilingual respondents has a potential
# outcome in each of eight cells (the Vela ad in English or Spanish, the Coffman ad in English or
# Spanish, the survey in English or Spanish; cell names are v, c, and s followed by e for English
# or s for Spanish) on nine outcomes: four about Vela, four about Coffman, and linked fate. Three
# kinds of inquiry, each the average over respondents, with the other two factors' levels
# weighted equally:
#   ad_<candidate>_<outcome>          the effect of the candidate's Spanish ad on that candidate's
#                                     four outcomes, averaged over the other ad's language and the
#                                     survey's language
#   survey_linked_fate                the effect of the Spanish survey on linked fate, averaged over
#                                     both ads' languages
#   interaction_<candidate>_<outcome> the difference between the candidate's Spanish-ad effect in the
#                                     Spanish survey and in the English survey, averaged over the
#                                     other ad's language
# Respondents are assigned to the eight cells by independent draws (cell sizes 214, 241, 223, 201,
# 233, 188, 187, and 194).

model <- "Sharp null"
design <-
  declare_model(data = schedules[[model]]) +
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
