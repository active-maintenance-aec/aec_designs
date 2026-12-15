# Flores and Coppock (2018), Experiment 3: variations for a future design ----
# Run from the repository root. Holds five models fixed: Spanish-ad effects of 0, -0.2, and -0.4
# control-cell standard deviations on each candidate's four outcomes, which trace out power, and the
# copula OLS model at rho = 0 and 1, which fills in the unrevealed cells with effects that vary across
# respondents. Every estimator relies only on random assignment, so the copula models serve to check
# the standard errors and coverage, not an estimator's assumption. The number of respondents (670 to
# 5,400) varies, always resampling respondents from the completed schedule with replacement, the
# original N included, because the 1,344 are a finite population; the as-run assignment (independent
# draws over the four cells) is defined for any N, so the baseline is the design as run. Whether to
# show each respondent one ad rather than both is not tested: a respondent's rating of one candidate
# after a second ad is a quantity the schedule does not hold. Writes output/variations.csv.

source("studies/flores_coppock_2018_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/flores_coppock_2018_study_3/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
schedule_gate <- check_schedules(schedules, output_dir, "_Z_")
print(schedule_gate)
stopifnot(schedule_gate$max_difference == 0, schedule_gate$na_mismatch == 0)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = -0.2, slope = 0", "Ex ante, effect = -0.4, slope = 0",
  "Copula OLS, rho = 0", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("_Z_")))

# The 2 x 2 as run, with the number of respondents as a parameter ----
model <- variation_models[1]
n <- 1344

factorial_design <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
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

# Diagnosis ----
sims <- as.numeric(Sys.getenv("FLORES_SIMS", "500"))
sizes <- c(670, 1344, 2700, 5400)
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  diagnose_design(redesign(factorial_design, model = variation_models, n = sizes), sims = sims, bootstrap_sims = FALSE)$diagnosands_df |>
  as_tibble() |>
  mutate(method = str_extract(estimator, "[A-Za-z]+$")) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims = n_sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
