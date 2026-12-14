# Coppock, Ekins, and Kirby (2018), MTurk op-ed panel: variations for a future design ----
# Run from the repository root. A follow-up persistence study would field the MTurk protocol again, so
# the variations keep the 15 MTurk inquiries (five op-eds, each on its own issue at waves 1, 2, and 3) and
# drop the elite sample and the cross-sample differences. Holds four models fixed: ex ante effects
# of 0.1, 0.2, and 0.3 wave 1 standard deviations (which trace out power; the effect decays at the
# observed persistence, to about 0.53 of its size at wave 2 and 0.47 at wave 3), and Copula OLS at
# rho = 0, a heterogeneous-effects model that checks the standard errors. Every compared estimator
# relies only on random assignment (the adjusted one adds pre-treatment covariates), so no ex post
# model is chosen to break an assumption. Varies the number of subjects enrolled in wave 1 and the
# share assigned to the control article (the five op-eds split the rest equally). Each wave's
# respondents are the wave 1 subjects who were recontacted, so the number of subjects who answer
# wave 3 is the enrolled number times the observed wave 3 recontact rate, 0.69; the recontact
# pattern is carried with each resampled subject, so it does not vary. The realized subjects are a
# finite population, so every variation (the original N included) resamples rows from the completed
# schedule with replacement. The as-run assignment, independent draws over the six arms with equal
# probabilities, is defined for any N, so the baseline variation is the design as run. Each axis is
# varied from the baseline (N = 3,571, control share 1/6). Writes output/variations.csv.

source("studies/coppock_ekins_kirby_2018_study_mturk/data.R")

library(future)
plan(multisession, workers = 4)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_ekins_kirby_2018_study_mturk/schedules.R")
print(check_schedules(schedules, output_dir, "^scale_.*_Z_"))

# Models, trimmed to the MTurk rows and the columns the design reads ----
variation_models <- c("Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0", "Ex ante, effect = 0.3, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) s |> filter(sample == "mturk") |> select(all_of(covariates), matches("^scale_.*_Z_")))

# The design, with the number of subjects and the control share as parameters ----
model <- variation_models[1]
n <- 3571
share <- 1 / 6

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    mturk_amtrak_w1 = mean(scale_amtrak_w1_Z_amtrak - scale_amtrak_w1_Z_control, na.rm = TRUE),
    mturk_amtrak_w2 = mean(scale_amtrak_w2_Z_amtrak - scale_amtrak_w2_Z_control, na.rm = TRUE),
    mturk_amtrak_w3 = mean(scale_amtrak_w3_Z_amtrak - scale_amtrak_w3_Z_control, na.rm = TRUE),
    mturk_flat_w1 = mean(scale_flat_w1_Z_paul - scale_flat_w1_Z_control, na.rm = TRUE),
    mturk_flat_w2 = mean(scale_flat_w2_Z_paul - scale_flat_w2_Z_control, na.rm = TRUE),
    mturk_flat_w3 = mean(scale_flat_w3_Z_paul - scale_flat_w3_Z_control, na.rm = TRUE),
    mturk_vets_w1 = mean(scale_vets_w1_Z_veterans - scale_vets_w1_Z_control, na.rm = TRUE),
    mturk_vets_w2 = mean(scale_vets_w2_Z_veterans - scale_vets_w2_Z_control, na.rm = TRUE),
    mturk_vets_w3 = mean(scale_vets_w3_Z_veterans - scale_vets_w3_Z_control, na.rm = TRUE),
    mturk_wall_w1 = mean(scale_wall_w1_Z_wallstreet - scale_wall_w1_Z_control, na.rm = TRUE),
    mturk_wall_w2 = mean(scale_wall_w2_Z_wallstreet - scale_wall_w2_Z_control, na.rm = TRUE),
    mturk_wall_w3 = mean(scale_wall_w3_Z_wallstreet - scale_wall_w3_Z_control, na.rm = TRUE),
    mturk_climate_w1 = mean(scale_climate_w1_Z_climate - scale_climate_w1_Z_control, na.rm = TRUE),
    mturk_climate_w2 = mean(scale_climate_w2_Z_climate - scale_climate_w2_Z_control, na.rm = TRUE),
    mturk_climate_w3 = mean(scale_climate_w3_Z_climate - scale_climate_w3_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(share, rep((1 - share) / 5, 5)), conditions = c("control", "amtrak", "climate", "paul", "veterans", "wallstreet"))) +
  declare_measurement(
    D_amtrak = as.numeric(Z == "amtrak"),
    D_climate = as.numeric(Z == "climate"),
    D_paul = as.numeric(Z == "paul"),
    D_veterans = as.numeric(Z == "veterans"),
    D_wallstreet = as.numeric(Z == "wallstreet")
  ) +
  declare_measurement(
    scale_amtrak_w1 = reveal_outcomes(scale_amtrak_w1 ~ Z),
    scale_amtrak_w2 = reveal_outcomes(scale_amtrak_w2 ~ Z),
    scale_amtrak_w3 = reveal_outcomes(scale_amtrak_w3 ~ Z),
    scale_flat_w1 = reveal_outcomes(scale_flat_w1 ~ Z),
    scale_flat_w2 = reveal_outcomes(scale_flat_w2 ~ Z),
    scale_flat_w3 = reveal_outcomes(scale_flat_w3 ~ Z),
    scale_vets_w1 = reveal_outcomes(scale_vets_w1 ~ Z),
    scale_vets_w2 = reveal_outcomes(scale_vets_w2 ~ Z),
    scale_vets_w3 = reveal_outcomes(scale_vets_w3 ~ Z),
    scale_wall_w1 = reveal_outcomes(scale_wall_w1 ~ Z),
    scale_wall_w2 = reveal_outcomes(scale_wall_w2 ~ Z),
    scale_wall_w3 = reveal_outcomes(scale_wall_w3 ~ Z),
    scale_climate_w1 = reveal_outcomes(scale_climate_w1 ~ Z),
    scale_climate_w2 = reveal_outcomes(scale_climate_w2 ~ Z),
    scale_climate_w3 = reveal_outcomes(scale_climate_w3 ~ Z)
  ) +
  declare_estimator(scale_amtrak_w1 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zamtrak", inquiry = "mturk_amtrak_w1", label = "Published, mturk_amtrak_w1") +
  declare_estimator(scale_amtrak_w2 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zamtrak", inquiry = "mturk_amtrak_w2", label = "Published, mturk_amtrak_w2") +
  declare_estimator(scale_amtrak_w3 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zamtrak", inquiry = "mturk_amtrak_w3", label = "Published, mturk_amtrak_w3") +
  declare_estimator(scale_flat_w1 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zpaul", inquiry = "mturk_flat_w1", label = "Published, mturk_flat_w1") +
  declare_estimator(scale_flat_w2 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zpaul", inquiry = "mturk_flat_w2", label = "Published, mturk_flat_w2") +
  declare_estimator(scale_flat_w3 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zpaul", inquiry = "mturk_flat_w3", label = "Published, mturk_flat_w3") +
  declare_estimator(scale_vets_w1 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zveterans", inquiry = "mturk_vets_w1", label = "Published, mturk_vets_w1") +
  declare_estimator(scale_vets_w2 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zveterans", inquiry = "mturk_vets_w2", label = "Published, mturk_vets_w2") +
  declare_estimator(scale_vets_w3 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zveterans", inquiry = "mturk_vets_w3", label = "Published, mturk_vets_w3") +
  declare_estimator(scale_wall_w1 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zwallstreet", inquiry = "mturk_wall_w1", label = "Published, mturk_wall_w1") +
  declare_estimator(scale_wall_w2 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zwallstreet", inquiry = "mturk_wall_w2", label = "Published, mturk_wall_w2") +
  declare_estimator(scale_wall_w3 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zwallstreet", inquiry = "mturk_wall_w3", label = "Published, mturk_wall_w3") +
  declare_estimator(scale_climate_w1 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zclimate", inquiry = "mturk_climate_w1", label = "Published, mturk_climate_w1") +
  declare_estimator(scale_climate_w2 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zclimate", inquiry = "mturk_climate_w2", label = "Published, mturk_climate_w2") +
  declare_estimator(scale_climate_w3 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zclimate", inquiry = "mturk_climate_w3", label = "Published, mturk_climate_w3") +
  declare_estimator(scale_amtrak_w1 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "mturk_amtrak_w1", label = "Lin, mturk_amtrak_w1") +
  declare_estimator(scale_amtrak_w2 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "mturk_amtrak_w2", label = "Lin, mturk_amtrak_w2") +
  declare_estimator(scale_amtrak_w3 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "mturk_amtrak_w3", label = "Lin, mturk_amtrak_w3") +
  declare_estimator(scale_flat_w1 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "mturk_flat_w1", label = "Lin, mturk_flat_w1") +
  declare_estimator(scale_flat_w2 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "mturk_flat_w2", label = "Lin, mturk_flat_w2") +
  declare_estimator(scale_flat_w3 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "mturk_flat_w3", label = "Lin, mturk_flat_w3") +
  declare_estimator(scale_vets_w1 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "mturk_vets_w1", label = "Lin, mturk_vets_w1") +
  declare_estimator(scale_vets_w2 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "mturk_vets_w2", label = "Lin, mturk_vets_w2") +
  declare_estimator(scale_vets_w3 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "mturk_vets_w3", label = "Lin, mturk_vets_w3") +
  declare_estimator(scale_wall_w1 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "mturk_wall_w1", label = "Lin, mturk_wall_w1") +
  declare_estimator(scale_wall_w2 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "mturk_wall_w2", label = "Lin, mturk_wall_w2") +
  declare_estimator(scale_wall_w3 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "mturk_wall_w3", label = "Lin, mturk_wall_w3") +
  declare_estimator(scale_climate_w1 ~ D_climate, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "climate"),
    term = "D_climate", inquiry = "mturk_climate_w1", label = "Lin, mturk_climate_w1") +
  declare_estimator(scale_climate_w2 ~ D_climate, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "climate"),
    term = "D_climate", inquiry = "mturk_climate_w2", label = "Lin, mturk_climate_w2") +
  declare_estimator(scale_climate_w3 ~ D_climate, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "climate"),
    term = "D_climate", inquiry = "mturk_climate_w3", label = "Lin, mturk_climate_w3")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CEK_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(3571, 7000, 14000))
by_share <- redesign(variation, model = variation_models, share = c(0.25, 0.35))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_remove(estimator, ",.*"),
    n = replace_na(n, 3571),
    share = replace_na(share, 1 / 6)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = 60, width = Inf)
