# Flores and Coppock (2018), Experiment 2: recheck of the 3,400 crossing at 4,000 simulations ----
# Run from the repository root. The page says the first simulated size at which power exceeds 0.8 for the ad effect of
# 0.1 control-cell SDs is 3,400 respondents for 8 of the inquiries, and that Coffman general-election support
# (0.794 at 500 simulations) is the exception. This reruns the 2 x 2 x 2 at n = 3,400 under the ex ante model with
# effect 0.1 using the study's own declaration (variations.R, copied through the factorial design) at FLORES_SIMS
# simulations (default 4,000), and writes output/crossing_recheck.csv beside the 500-simulation power.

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

# Diagnosis ----
sims <- as.numeric(Sys.getenv("FLORES_SIMS", "4000"))
cell <- redesign(factorial_design, model = "Ex ante, effect = 0.1, slope = 0", n = 3400)
new <-
  as_tibble(diagnose_design(cell, sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  mutate(method = str_extract(estimator, "[A-Za-z]+$")) |>
  filter(method == "Additive", str_starts(inquiry, "ad_")) |>
  transmute(model, n = 3400, factorial = TRUE, inquiry, method, power_new = power, sims_new = sims, se_new = sqrt(power * (1 - power) / sims))
old <-
  read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  filter(model == "Ex ante, effect = 0.1, slope = 0", n == 3400, factorial, method == "Additive") |>
  select(inquiry, power_old = power, sims_old = sims)
result <- left_join(new, old, by = "inquiry")
print(result, width = Inf)
if (sims >= 1000) write_csv(result, file.path(output_dir, "crossing_recheck.csv"))
