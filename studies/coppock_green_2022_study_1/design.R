# Coppock and Green (2022), Study 1, Lucid op-ed replication: the design as run ----
# `schedules` holds one completed schedule of potential outcomes per model (schedules.R); `model`
# picks one, and redesign() swaps it. 2,976 Lucid respondents each read one article (`Z`): a
# control article or an op-ed on Amtrak, climate, the flat tax, veterans, or Wall Street, assigned
# by independent draws at the realized shares (581, 502, 452, 496, 465, and 480 respondents; equal
# sixths are rejected, chi-square 21.0 on 5 df, upper tail 0.0008). Each respondent then answered four items on each of four
# issues (Wall Street, Amtrak, veterans, flat tax), 16 outcomes in all, coded so larger values agree
# with the op-ed's author. The inquiries are each op-ed's average effect on each of the 16
# outcomes, 64 in all: 16 are the on-target effects (each op-ed on its own four items, the paper's
# within-domain cells) and 48 are the effects on another issue's items (the across-domain cells,
# the paper's test of dynamic constraint), among the respondents who answered the item. The paper sets the climate op-ed aside, so the published estimator is an HC2
# regression of the outcome on the arm among the other five arms (the climate arm's respondents
# drop out); the alternative adjusts for party, sex, education, age, race, and liberal or
# conservative ideology with Lin's estimator on the two arms an on-target inquiry compares.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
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
  declare_assignment(Z = simple_ra(N, prob_each = c(581, 502, 452, 496, 465, 480) / 2976,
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
