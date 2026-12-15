# Flores and Coppock (2018), Experiment 3: the Vela and Coffman ads, ad languages, monolinguals ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each of the 1,344 monolingual respondents has a potential
# outcome in each of four cells (the Vela ad in English or Spanish, the Coffman ad in English or
# Spanish; cell names are v and c followed by e for English or s for Spanish) on eight outcomes,
# four about Vela and four about Coffman. One kind of inquiry, the average over respondents:
#   ad_<candidate>_<outcome>   the effect of the candidate's Spanish ad on that candidate's four
#                              outcomes, averaged over the other ad's language with equal weight
# Respondents are assigned to the four cells by independent draws (cell sizes 365, 346, 310, and 323).

model <- "Sharp null"
design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ad_vela_general = mean((vela_general_Z_vs_ce - vela_general_Z_ve_ce + vela_general_Z_vs_cs - vela_general_Z_ve_cs) / 2, na.rm = TRUE),
    ad_vela_like = mean((vela_like_Z_vs_ce - vela_like_Z_ve_ce + vela_like_Z_vs_cs - vela_like_Z_ve_cs) / 2, na.rm = TRUE),
    ad_vela_cares = mean((vela_cares_Z_vs_ce - vela_cares_Z_ve_ce + vela_cares_Z_vs_cs - vela_cares_Z_ve_cs) / 2, na.rm = TRUE),
    ad_vela_confidence = mean((vela_confidence_Z_vs_ce - vela_confidence_Z_ve_ce + vela_confidence_Z_vs_cs - vela_confidence_Z_ve_cs) / 2, na.rm = TRUE),
    ad_coffman_general = mean((coffman_general_Z_ve_cs - coffman_general_Z_ve_ce + coffman_general_Z_vs_cs - coffman_general_Z_vs_ce) / 2, na.rm = TRUE),
    ad_coffman_like = mean((coffman_like_Z_ve_cs - coffman_like_Z_ve_ce + coffman_like_Z_vs_cs - coffman_like_Z_vs_ce) / 2, na.rm = TRUE),
    ad_coffman_cares = mean((coffman_cares_Z_ve_cs - coffman_cares_Z_ve_ce + coffman_cares_Z_vs_cs - coffman_cares_Z_vs_ce) / 2, na.rm = TRUE),
    ad_coffman_confidence = mean((coffman_confidence_Z_ve_cs - coffman_confidence_Z_ve_ce + coffman_confidence_Z_vs_cs - coffman_confidence_Z_vs_ce) / 2, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("ve_ce", "vs_ce", "ve_cs", "vs_cs"))) +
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
    zc = as.numeric(endsWith(as.character(Z), "cs")),
    zv_c = zv - mean(zv),
    zc_c = zc - mean(zc),
    age_c = age - mean(age),
    female_c = female - mean(female),
    hhi_c = hhi - mean(hhi),
    pid_c = pid - mean(pid),
    region_2_c = region_2 - mean(region_2),
    region_3_c = region_3 - mean(region_3),
    region_4_c = region_4 - mean(region_4)
  ) +
  declare_estimator(vela_general ~ zv, term = "zv", inquiry = "ad_vela_general", label = "ad_vela_general Additive") +
  declare_estimator(vela_like ~ zv, term = "zv", inquiry = "ad_vela_like", label = "ad_vela_like Additive") +
  declare_estimator(vela_cares ~ zv, term = "zv", inquiry = "ad_vela_cares", label = "ad_vela_cares Additive") +
  declare_estimator(vela_confidence ~ zv, term = "zv", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Additive") +
  declare_estimator(coffman_general ~ zc, term = "zc", inquiry = "ad_coffman_general", label = "ad_coffman_general Additive") +
  declare_estimator(coffman_like ~ zc, term = "zc", inquiry = "ad_coffman_like", label = "ad_coffman_like Additive") +
  declare_estimator(coffman_cares ~ zc, term = "zc", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Additive") +
  declare_estimator(coffman_confidence ~ zc, term = "zc", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Additive") +
  declare_estimator(vela_general ~ zv_c * zc_c, term = "zv_c", inquiry = "ad_vela_general", label = "ad_vela_general Saturated") +
  declare_estimator(vela_like ~ zv_c * zc_c, term = "zv_c", inquiry = "ad_vela_like", label = "ad_vela_like Saturated") +
  declare_estimator(vela_cares ~ zv_c * zc_c, term = "zv_c", inquiry = "ad_vela_cares", label = "ad_vela_cares Saturated") +
  declare_estimator(vela_confidence ~ zv_c * zc_c, term = "zv_c", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Saturated") +
  declare_estimator(coffman_general ~ zv_c * zc_c, term = "zc_c", inquiry = "ad_coffman_general", label = "ad_coffman_general Saturated") +
  declare_estimator(coffman_like ~ zv_c * zc_c, term = "zc_c", inquiry = "ad_coffman_like", label = "ad_coffman_like Saturated") +
  declare_estimator(coffman_cares ~ zv_c * zc_c, term = "zc_c", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Saturated") +
  declare_estimator(coffman_confidence ~ zv_c * zc_c, term = "zc_c", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Saturated") +
  declare_estimator(vela_general ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_general", label = "ad_vela_general Lin") +
  declare_estimator(vela_like ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_like", label = "ad_vela_like Lin") +
  declare_estimator(vela_cares ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_cares", label = "ad_vela_cares Lin") +
  declare_estimator(vela_confidence ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zv_c", inquiry = "ad_vela_confidence", label = "ad_vela_confidence Lin") +
  declare_estimator(coffman_general ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_general", label = "ad_coffman_general Lin") +
  declare_estimator(coffman_like ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_like", label = "ad_coffman_like Lin") +
  declare_estimator(coffman_cares ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_cares", label = "ad_coffman_cares Lin") +
  declare_estimator(coffman_confidence ~ zv_c * zc_c * (age_c + female_c + hhi_c + pid_c + region_2_c + region_3_c + region_4_c), term = "zc_c", inquiry = "ad_coffman_confidence", label = "ad_coffman_confidence Lin")
