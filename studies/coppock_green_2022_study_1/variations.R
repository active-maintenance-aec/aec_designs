# Coppock and Green (2022), Study 1, Lucid op-ed replication: variations for a future design ----
# Run from the repository root. A follow-up would run the op-ed protocol on one new Lucid sample, so
# the schedules keep the 2,976 respondents and the inquiries are the 64 effects of the design as run
# (16 on-target and 48 across-domain). Holds five models fixed: ex ante effects of 0.1, 0.2, and 0.3
# control standard deviations on each op-ed's own four items (which trace out power; the family moves
# no other outcome, so power on the across-domain inquiries under it is their size), the constant
# effect at the observed difference on every outcome, and Copula OLS at rho = 0, a
# heterogeneous-effects model that checks the standard errors. Both compared estimators (the
# published lm_robust difference in means and Lin's adjustment) rely only on random assignment, so
# no ex post model is chosen to break an assumption. Varies the number of respondents (500 to
# 24,000) and the allocation over the arms: the realized shares (the baseline), equal sixths, and
# the same two without the climate arm, whose respondents the paper drops from every estimate. Each
# axis is varied from the baseline (N = 2,976, realized shares). The realized respondents are a
# finite population, so every variation (the realized N included) resamples rows from the completed
# schedule with replacement. The as-run assignment, independent draws, is defined for any N, so the
# baseline is the design as run. Untested: blocking on party (Lin's adjustment, which uses the same
# covariates, is the check on whether they predict the outcomes), fewer items per issue, and the
# survey's other crossed experiments. Writes output/variations.csv.

source("studies/coppock_green_2022_study_1/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_green_2022_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0", "Ex ante, effect = 0.3, slope = 0",
  "Constant, observed DIM", "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("_Z_")))

# The allocations: probabilities over control, Amtrak, climate, flat tax, veterans, Wall Street ----
allocations <- list(
  "realized shares" = c(581, 502, 452, 496, 465, 480) / 2976,
  "equal sixths" = rep(1 / 6, 6),
  "realized shares, no climate" = c(581, 502, 0, 496, 465, 480) / 2524,
  "equal fifths, no climate" = c(0.2, 0.2, 0, 0.2, 0.2, 0.2)
)

# The design, with the number of respondents and the allocation as parameters ----
model <- variation_models[2]
n <- 2976
allocation <- "realized shares"

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    wall_on_wall_1 = mean(wall_1_Z_wallstreet - wall_1_Z_control, na.rm = TRUE),
    wall_on_wall_2 = mean(wall_2_Z_wallstreet - wall_2_Z_control, na.rm = TRUE),
    wall_on_wall_3 = mean(wall_3_Z_wallstreet - wall_3_Z_control, na.rm = TRUE),
    wall_on_wall_4 = mean(wall_4_Z_wallstreet - wall_4_Z_control, na.rm = TRUE),
    wall_on_amtrak_1 = mean(amtrak_1_Z_wallstreet - amtrak_1_Z_control, na.rm = TRUE),
    wall_on_amtrak_2 = mean(amtrak_2_Z_wallstreet - amtrak_2_Z_control, na.rm = TRUE),
    wall_on_amtrak_3 = mean(amtrak_3_Z_wallstreet - amtrak_3_Z_control, na.rm = TRUE),
    wall_on_amtrak_4 = mean(amtrak_4_Z_wallstreet - amtrak_4_Z_control, na.rm = TRUE),
    wall_on_vets_1 = mean(vets_1_Z_wallstreet - vets_1_Z_control, na.rm = TRUE),
    wall_on_vets_2 = mean(vets_2_Z_wallstreet - vets_2_Z_control, na.rm = TRUE),
    wall_on_vets_3 = mean(vets_3_Z_wallstreet - vets_3_Z_control, na.rm = TRUE),
    wall_on_vets_4 = mean(vets_4_Z_wallstreet - vets_4_Z_control, na.rm = TRUE),
    wall_on_flat_1 = mean(flat_1_Z_wallstreet - flat_1_Z_control, na.rm = TRUE),
    wall_on_flat_2 = mean(flat_2_Z_wallstreet - flat_2_Z_control, na.rm = TRUE),
    wall_on_flat_3 = mean(flat_3_Z_wallstreet - flat_3_Z_control, na.rm = TRUE),
    wall_on_flat_4 = mean(flat_4_Z_wallstreet - flat_4_Z_control, na.rm = TRUE),
    amtrak_on_wall_1 = mean(wall_1_Z_amtrak - wall_1_Z_control, na.rm = TRUE),
    amtrak_on_wall_2 = mean(wall_2_Z_amtrak - wall_2_Z_control, na.rm = TRUE),
    amtrak_on_wall_3 = mean(wall_3_Z_amtrak - wall_3_Z_control, na.rm = TRUE),
    amtrak_on_wall_4 = mean(wall_4_Z_amtrak - wall_4_Z_control, na.rm = TRUE),
    amtrak_on_amtrak_1 = mean(amtrak_1_Z_amtrak - amtrak_1_Z_control, na.rm = TRUE),
    amtrak_on_amtrak_2 = mean(amtrak_2_Z_amtrak - amtrak_2_Z_control, na.rm = TRUE),
    amtrak_on_amtrak_3 = mean(amtrak_3_Z_amtrak - amtrak_3_Z_control, na.rm = TRUE),
    amtrak_on_amtrak_4 = mean(amtrak_4_Z_amtrak - amtrak_4_Z_control, na.rm = TRUE),
    amtrak_on_vets_1 = mean(vets_1_Z_amtrak - vets_1_Z_control, na.rm = TRUE),
    amtrak_on_vets_2 = mean(vets_2_Z_amtrak - vets_2_Z_control, na.rm = TRUE),
    amtrak_on_vets_3 = mean(vets_3_Z_amtrak - vets_3_Z_control, na.rm = TRUE),
    amtrak_on_vets_4 = mean(vets_4_Z_amtrak - vets_4_Z_control, na.rm = TRUE),
    amtrak_on_flat_1 = mean(flat_1_Z_amtrak - flat_1_Z_control, na.rm = TRUE),
    amtrak_on_flat_2 = mean(flat_2_Z_amtrak - flat_2_Z_control, na.rm = TRUE),
    amtrak_on_flat_3 = mean(flat_3_Z_amtrak - flat_3_Z_control, na.rm = TRUE),
    amtrak_on_flat_4 = mean(flat_4_Z_amtrak - flat_4_Z_control, na.rm = TRUE),
    vets_on_wall_1 = mean(wall_1_Z_veterans - wall_1_Z_control, na.rm = TRUE),
    vets_on_wall_2 = mean(wall_2_Z_veterans - wall_2_Z_control, na.rm = TRUE),
    vets_on_wall_3 = mean(wall_3_Z_veterans - wall_3_Z_control, na.rm = TRUE),
    vets_on_wall_4 = mean(wall_4_Z_veterans - wall_4_Z_control, na.rm = TRUE),
    vets_on_amtrak_1 = mean(amtrak_1_Z_veterans - amtrak_1_Z_control, na.rm = TRUE),
    vets_on_amtrak_2 = mean(amtrak_2_Z_veterans - amtrak_2_Z_control, na.rm = TRUE),
    vets_on_amtrak_3 = mean(amtrak_3_Z_veterans - amtrak_3_Z_control, na.rm = TRUE),
    vets_on_amtrak_4 = mean(amtrak_4_Z_veterans - amtrak_4_Z_control, na.rm = TRUE),
    vets_on_vets_1 = mean(vets_1_Z_veterans - vets_1_Z_control, na.rm = TRUE),
    vets_on_vets_2 = mean(vets_2_Z_veterans - vets_2_Z_control, na.rm = TRUE),
    vets_on_vets_3 = mean(vets_3_Z_veterans - vets_3_Z_control, na.rm = TRUE),
    vets_on_vets_4 = mean(vets_4_Z_veterans - vets_4_Z_control, na.rm = TRUE),
    vets_on_flat_1 = mean(flat_1_Z_veterans - flat_1_Z_control, na.rm = TRUE),
    vets_on_flat_2 = mean(flat_2_Z_veterans - flat_2_Z_control, na.rm = TRUE),
    vets_on_flat_3 = mean(flat_3_Z_veterans - flat_3_Z_control, na.rm = TRUE),
    vets_on_flat_4 = mean(flat_4_Z_veterans - flat_4_Z_control, na.rm = TRUE),
    flat_on_wall_1 = mean(wall_1_Z_paul - wall_1_Z_control, na.rm = TRUE),
    flat_on_wall_2 = mean(wall_2_Z_paul - wall_2_Z_control, na.rm = TRUE),
    flat_on_wall_3 = mean(wall_3_Z_paul - wall_3_Z_control, na.rm = TRUE),
    flat_on_wall_4 = mean(wall_4_Z_paul - wall_4_Z_control, na.rm = TRUE),
    flat_on_amtrak_1 = mean(amtrak_1_Z_paul - amtrak_1_Z_control, na.rm = TRUE),
    flat_on_amtrak_2 = mean(amtrak_2_Z_paul - amtrak_2_Z_control, na.rm = TRUE),
    flat_on_amtrak_3 = mean(amtrak_3_Z_paul - amtrak_3_Z_control, na.rm = TRUE),
    flat_on_amtrak_4 = mean(amtrak_4_Z_paul - amtrak_4_Z_control, na.rm = TRUE),
    flat_on_vets_1 = mean(vets_1_Z_paul - vets_1_Z_control, na.rm = TRUE),
    flat_on_vets_2 = mean(vets_2_Z_paul - vets_2_Z_control, na.rm = TRUE),
    flat_on_vets_3 = mean(vets_3_Z_paul - vets_3_Z_control, na.rm = TRUE),
    flat_on_vets_4 = mean(vets_4_Z_paul - vets_4_Z_control, na.rm = TRUE),
    flat_on_flat_1 = mean(flat_1_Z_paul - flat_1_Z_control, na.rm = TRUE),
    flat_on_flat_2 = mean(flat_2_Z_paul - flat_2_Z_control, na.rm = TRUE),
    flat_on_flat_3 = mean(flat_3_Z_paul - flat_3_Z_control, na.rm = TRUE),
    flat_on_flat_4 = mean(flat_4_Z_paul - flat_4_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = allocations[[allocation]],
    conditions = c("control", "amtrak", "climate", "paul", "veterans", "wallstreet"))) +
  declare_measurement(
    Z5 = factor(if_else(Z == "climate", NA_character_, as.character(Z)), levels = c("control", "amtrak", "paul", "veterans", "wallstreet")),
    D_amtrak = as.numeric(Z == "amtrak"),
    D_paul = as.numeric(Z == "paul"),
    D_veterans = as.numeric(Z == "veterans"),
    D_wallstreet = as.numeric(Z == "wallstreet")
  ) +
  declare_measurement(
    wall_1 = reveal_outcomes(wall_1 ~ Z),
    wall_2 = reveal_outcomes(wall_2 ~ Z),
    wall_3 = reveal_outcomes(wall_3 ~ Z),
    wall_4 = reveal_outcomes(wall_4 ~ Z),
    amtrak_1 = reveal_outcomes(amtrak_1 ~ Z),
    amtrak_2 = reveal_outcomes(amtrak_2 ~ Z),
    amtrak_3 = reveal_outcomes(amtrak_3 ~ Z),
    amtrak_4 = reveal_outcomes(amtrak_4 ~ Z),
    vets_1 = reveal_outcomes(vets_1 ~ Z),
    vets_2 = reveal_outcomes(vets_2 ~ Z),
    vets_3 = reveal_outcomes(vets_3 ~ Z),
    vets_4 = reveal_outcomes(vets_4 ~ Z),
    flat_1 = reveal_outcomes(flat_1 ~ Z),
    flat_2 = reveal_outcomes(flat_2 ~ Z),
    flat_3 = reveal_outcomes(flat_3 ~ Z),
    flat_4 = reveal_outcomes(flat_4 ~ Z)
  ) +
  declare_estimator(wall_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_wall_1", label = "wall_on_wall_1 DIM") +
  declare_estimator(wall_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_wall_2", label = "wall_on_wall_2 DIM") +
  declare_estimator(wall_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_wall_3", label = "wall_on_wall_3 DIM") +
  declare_estimator(wall_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_wall_4", label = "wall_on_wall_4 DIM") +
  declare_estimator(amtrak_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_amtrak_1", label = "wall_on_amtrak_1 DIM") +
  declare_estimator(amtrak_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_amtrak_2", label = "wall_on_amtrak_2 DIM") +
  declare_estimator(amtrak_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_amtrak_3", label = "wall_on_amtrak_3 DIM") +
  declare_estimator(amtrak_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_amtrak_4", label = "wall_on_amtrak_4 DIM") +
  declare_estimator(vets_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_vets_1", label = "wall_on_vets_1 DIM") +
  declare_estimator(vets_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_vets_2", label = "wall_on_vets_2 DIM") +
  declare_estimator(vets_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_vets_3", label = "wall_on_vets_3 DIM") +
  declare_estimator(vets_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_vets_4", label = "wall_on_vets_4 DIM") +
  declare_estimator(flat_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_flat_1", label = "wall_on_flat_1 DIM") +
  declare_estimator(flat_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_flat_2", label = "wall_on_flat_2 DIM") +
  declare_estimator(flat_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_flat_3", label = "wall_on_flat_3 DIM") +
  declare_estimator(flat_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet", inquiry = "wall_on_flat_4", label = "wall_on_flat_4 DIM") +
  declare_estimator(wall_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_wall_1", label = "amtrak_on_wall_1 DIM") +
  declare_estimator(wall_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_wall_2", label = "amtrak_on_wall_2 DIM") +
  declare_estimator(wall_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_wall_3", label = "amtrak_on_wall_3 DIM") +
  declare_estimator(wall_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_wall_4", label = "amtrak_on_wall_4 DIM") +
  declare_estimator(amtrak_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_amtrak_1", label = "amtrak_on_amtrak_1 DIM") +
  declare_estimator(amtrak_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_amtrak_2", label = "amtrak_on_amtrak_2 DIM") +
  declare_estimator(amtrak_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_amtrak_3", label = "amtrak_on_amtrak_3 DIM") +
  declare_estimator(amtrak_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_amtrak_4", label = "amtrak_on_amtrak_4 DIM") +
  declare_estimator(vets_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_vets_1", label = "amtrak_on_vets_1 DIM") +
  declare_estimator(vets_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_vets_2", label = "amtrak_on_vets_2 DIM") +
  declare_estimator(vets_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_vets_3", label = "amtrak_on_vets_3 DIM") +
  declare_estimator(vets_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_vets_4", label = "amtrak_on_vets_4 DIM") +
  declare_estimator(flat_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_flat_1", label = "amtrak_on_flat_1 DIM") +
  declare_estimator(flat_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_flat_2", label = "amtrak_on_flat_2 DIM") +
  declare_estimator(flat_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_flat_3", label = "amtrak_on_flat_3 DIM") +
  declare_estimator(flat_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak", inquiry = "amtrak_on_flat_4", label = "amtrak_on_flat_4 DIM") +
  declare_estimator(wall_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_wall_1", label = "vets_on_wall_1 DIM") +
  declare_estimator(wall_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_wall_2", label = "vets_on_wall_2 DIM") +
  declare_estimator(wall_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_wall_3", label = "vets_on_wall_3 DIM") +
  declare_estimator(wall_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_wall_4", label = "vets_on_wall_4 DIM") +
  declare_estimator(amtrak_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_amtrak_1", label = "vets_on_amtrak_1 DIM") +
  declare_estimator(amtrak_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_amtrak_2", label = "vets_on_amtrak_2 DIM") +
  declare_estimator(amtrak_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_amtrak_3", label = "vets_on_amtrak_3 DIM") +
  declare_estimator(amtrak_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_amtrak_4", label = "vets_on_amtrak_4 DIM") +
  declare_estimator(vets_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_vets_1", label = "vets_on_vets_1 DIM") +
  declare_estimator(vets_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_vets_2", label = "vets_on_vets_2 DIM") +
  declare_estimator(vets_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_vets_3", label = "vets_on_vets_3 DIM") +
  declare_estimator(vets_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_vets_4", label = "vets_on_vets_4 DIM") +
  declare_estimator(flat_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_flat_1", label = "vets_on_flat_1 DIM") +
  declare_estimator(flat_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_flat_2", label = "vets_on_flat_2 DIM") +
  declare_estimator(flat_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_flat_3", label = "vets_on_flat_3 DIM") +
  declare_estimator(flat_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans", inquiry = "vets_on_flat_4", label = "vets_on_flat_4 DIM") +
  declare_estimator(wall_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_wall_1", label = "flat_on_wall_1 DIM") +
  declare_estimator(wall_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_wall_2", label = "flat_on_wall_2 DIM") +
  declare_estimator(wall_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_wall_3", label = "flat_on_wall_3 DIM") +
  declare_estimator(wall_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_wall_4", label = "flat_on_wall_4 DIM") +
  declare_estimator(amtrak_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_amtrak_1", label = "flat_on_amtrak_1 DIM") +
  declare_estimator(amtrak_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_amtrak_2", label = "flat_on_amtrak_2 DIM") +
  declare_estimator(amtrak_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_amtrak_3", label = "flat_on_amtrak_3 DIM") +
  declare_estimator(amtrak_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_amtrak_4", label = "flat_on_amtrak_4 DIM") +
  declare_estimator(vets_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_vets_1", label = "flat_on_vets_1 DIM") +
  declare_estimator(vets_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_vets_2", label = "flat_on_vets_2 DIM") +
  declare_estimator(vets_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_vets_3", label = "flat_on_vets_3 DIM") +
  declare_estimator(vets_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_vets_4", label = "flat_on_vets_4 DIM") +
  declare_estimator(flat_1 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_flat_1", label = "flat_on_flat_1 DIM") +
  declare_estimator(flat_2 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_flat_2", label = "flat_on_flat_2 DIM") +
  declare_estimator(flat_3 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_flat_3", label = "flat_on_flat_3 DIM") +
  declare_estimator(flat_4 ~ Z5, .method = lm_robust, se_type = "HC2",
    term = "Z5paul", inquiry = "flat_on_flat_4", label = "flat_on_flat_4 DIM") +
  declare_estimator(wall_1 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "wall_on_wall_1", label = "wall_on_wall_1 Lin") +
  declare_estimator(wall_2 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "wall_on_wall_2", label = "wall_on_wall_2 Lin") +
  declare_estimator(wall_3 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "wall_on_wall_3", label = "wall_on_wall_3 Lin") +
  declare_estimator(wall_4 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "wall_on_wall_4", label = "wall_on_wall_4 Lin") +
  declare_estimator(amtrak_1 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "amtrak_on_amtrak_1", label = "amtrak_on_amtrak_1 Lin") +
  declare_estimator(amtrak_2 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "amtrak_on_amtrak_2", label = "amtrak_on_amtrak_2 Lin") +
  declare_estimator(amtrak_3 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "amtrak_on_amtrak_3", label = "amtrak_on_amtrak_3 Lin") +
  declare_estimator(amtrak_4 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "amtrak_on_amtrak_4", label = "amtrak_on_amtrak_4 Lin") +
  declare_estimator(vets_1 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "vets_on_vets_1", label = "vets_on_vets_1 Lin") +
  declare_estimator(vets_2 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "vets_on_vets_2", label = "vets_on_vets_2 Lin") +
  declare_estimator(vets_3 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "vets_on_vets_3", label = "vets_on_vets_3 Lin") +
  declare_estimator(vets_4 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "vets_on_vets_4", label = "vets_on_vets_4 Lin") +
  declare_estimator(flat_1 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "flat_on_flat_1", label = "flat_on_flat_1 Lin") +
  declare_estimator(flat_2 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "flat_on_flat_2", label = "flat_on_flat_2 Lin") +
  declare_estimator(flat_3 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "flat_on_flat_3", label = "flat_on_flat_3 Lin") +
  declare_estimator(flat_4 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "flat_on_flat_4", label = "flat_on_flat_4 Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
# Each model is diagnosed on its own so a design carries one schedule, not all five (redesign() copies every schedule into every design).
all_schedules <- schedules
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  map(variation_models, \(m) {
    schedules <<- all_schedules[m]
    by_n <- redesign(variation, model = m, n = c(500, 1000, 2000, 2976, 6000, 12000, 24000))
    by_allocation <- redesign(variation, model = m, allocation = names(allocations)[-1])
    list(by_n, by_allocation) |>
      map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
      list_rbind()
  }) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 2976),
    allocation = replace_na(allocation, "realized shares"),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, allocation, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = 60, width = Inf)
