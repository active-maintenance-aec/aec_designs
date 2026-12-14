# Coppock, Ekins, and Kirby (2018), MTurk op-ed panel: the design as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. The MTurk experiment has six arms (a control article and
# op-eds on Amtrak, climate, the flat tax, veterans, and Wall Street); the elite experiment, the
# same protocol on a sample of policy professionals, has five (no climate op-ed), and its schedule
# rows are stacked under the MTurk rows (`sample`). Each subject reads one article in wave 1 and is
# asked about five issues (four for the elite sample) right afterward and again 10 days later
# (wave 2) and, for MTurk, 30 days later (wave 3), on a composite scale per issue. The inquiries are
# each op-ed's effect on its own issue's scale, one inquiry per sample, issue, and wave, among the
# subjects who answered that wave (attrition is held fixed across arms), plus, for each issue and
# wave the elite sample was asked, the elite effect minus the MTurk effect. The published estimators
# are HC2 regressions of the scale on the arm: the MTurk fit uses all six arms (Table 4), the elite
# fit its five (Table 7), and the cross-sample difference is the arm-by-sample interaction of a fit
# on the five arms both samples share (Table 8). The alternative adjusts for demographics and party
# (age, sex, education, white or not, and liberal or conservative ideology) with Lin's estimator on the two arms an inquiry compares. Subjects are assigned by independent
# draws over the arms (equal probabilities within each sample; the arm sizes are what independent
# draws produce).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    mturk_amtrak_w1 = weighted.mean(scale_amtrak_w1_Z_amtrak - scale_amtrak_w1_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_amtrak_w2 = weighted.mean(scale_amtrak_w2_Z_amtrak - scale_amtrak_w2_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_amtrak_w3 = weighted.mean(scale_amtrak_w3_Z_amtrak - scale_amtrak_w3_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_flat_w1 = weighted.mean(scale_flat_w1_Z_paul - scale_flat_w1_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_flat_w2 = weighted.mean(scale_flat_w2_Z_paul - scale_flat_w2_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_flat_w3 = weighted.mean(scale_flat_w3_Z_paul - scale_flat_w3_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_vets_w1 = weighted.mean(scale_vets_w1_Z_veterans - scale_vets_w1_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_vets_w2 = weighted.mean(scale_vets_w2_Z_veterans - scale_vets_w2_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_vets_w3 = weighted.mean(scale_vets_w3_Z_veterans - scale_vets_w3_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_wall_w1 = weighted.mean(scale_wall_w1_Z_wallstreet - scale_wall_w1_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_wall_w2 = weighted.mean(scale_wall_w2_Z_wallstreet - scale_wall_w2_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_wall_w3 = weighted.mean(scale_wall_w3_Z_wallstreet - scale_wall_w3_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_climate_w1 = weighted.mean(scale_climate_w1_Z_climate - scale_climate_w1_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_climate_w2 = weighted.mean(scale_climate_w2_Z_climate - scale_climate_w2_Z_control, sample == "mturk", na.rm = TRUE),
    mturk_climate_w3 = weighted.mean(scale_climate_w3_Z_climate - scale_climate_w3_Z_control, sample == "mturk", na.rm = TRUE),
    elite_amtrak_w1 = weighted.mean(scale_amtrak_w1_Z_amtrak - scale_amtrak_w1_Z_control, sample == "elite", na.rm = TRUE),
    elite_amtrak_w2 = weighted.mean(scale_amtrak_w2_Z_amtrak - scale_amtrak_w2_Z_control, sample == "elite", na.rm = TRUE),
    elite_flat_w1 = weighted.mean(scale_flat_w1_Z_paul - scale_flat_w1_Z_control, sample == "elite", na.rm = TRUE),
    elite_flat_w2 = weighted.mean(scale_flat_w2_Z_paul - scale_flat_w2_Z_control, sample == "elite", na.rm = TRUE),
    elite_vets_w1 = weighted.mean(scale_vets_w1_Z_veterans - scale_vets_w1_Z_control, sample == "elite", na.rm = TRUE),
    elite_vets_w2 = weighted.mean(scale_vets_w2_Z_veterans - scale_vets_w2_Z_control, sample == "elite", na.rm = TRUE),
    elite_wall_w1 = weighted.mean(scale_wall_w1_Z_wallstreet - scale_wall_w1_Z_control, sample == "elite", na.rm = TRUE),
    elite_wall_w2 = weighted.mean(scale_wall_w2_Z_wallstreet - scale_wall_w2_Z_control, sample == "elite", na.rm = TRUE),
    diff_amtrak_w1 = weighted.mean(scale_amtrak_w1_Z_amtrak - scale_amtrak_w1_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_amtrak_w1_Z_amtrak - scale_amtrak_w1_Z_control, sample == "mturk", na.rm = TRUE),
    diff_amtrak_w2 = weighted.mean(scale_amtrak_w2_Z_amtrak - scale_amtrak_w2_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_amtrak_w2_Z_amtrak - scale_amtrak_w2_Z_control, sample == "mturk", na.rm = TRUE),
    diff_flat_w1 = weighted.mean(scale_flat_w1_Z_paul - scale_flat_w1_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_flat_w1_Z_paul - scale_flat_w1_Z_control, sample == "mturk", na.rm = TRUE),
    diff_flat_w2 = weighted.mean(scale_flat_w2_Z_paul - scale_flat_w2_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_flat_w2_Z_paul - scale_flat_w2_Z_control, sample == "mturk", na.rm = TRUE),
    diff_vets_w1 = weighted.mean(scale_vets_w1_Z_veterans - scale_vets_w1_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_vets_w1_Z_veterans - scale_vets_w1_Z_control, sample == "mturk", na.rm = TRUE),
    diff_vets_w2 = weighted.mean(scale_vets_w2_Z_veterans - scale_vets_w2_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_vets_w2_Z_veterans - scale_vets_w2_Z_control, sample == "mturk", na.rm = TRUE),
    diff_wall_w1 = weighted.mean(scale_wall_w1_Z_wallstreet - scale_wall_w1_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_wall_w1_Z_wallstreet - scale_wall_w1_Z_control, sample == "mturk", na.rm = TRUE),
    diff_wall_w2 = weighted.mean(scale_wall_w2_Z_wallstreet - scale_wall_w2_Z_control, sample == "elite", na.rm = TRUE) - weighted.mean(scale_wall_w2_Z_wallstreet - scale_wall_w2_Z_control, sample == "mturk", na.rm = TRUE)
  ) +
  declare_assignment(Z = factor(
    if_else(sample == "mturk",
      as.character(simple_ra(N, conditions = c("control", "amtrak", "climate", "paul", "veterans", "wallstreet"))),
      as.character(simple_ra(N, conditions = c("control", "amtrak", "paul", "veterans", "wallstreet")))),
    levels = c("control", "amtrak", "climate", "paul", "veterans", "wallstreet"))) +
  declare_measurement(
    Z5 = factor(as.character(Z), levels = c("control", "amtrak", "paul", "veterans", "wallstreet")),
    sample_elite = as.numeric(sample == "elite"),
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
  declare_estimator(scale_amtrak_w1 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zamtrak", inquiry = "mturk_amtrak_w1", label = "Published, mturk_amtrak_w1") +
  declare_estimator(scale_amtrak_w2 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zamtrak", inquiry = "mturk_amtrak_w2", label = "Published, mturk_amtrak_w2") +
  declare_estimator(scale_amtrak_w3 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zamtrak", inquiry = "mturk_amtrak_w3", label = "Published, mturk_amtrak_w3") +
  declare_estimator(scale_flat_w1 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zpaul", inquiry = "mturk_flat_w1", label = "Published, mturk_flat_w1") +
  declare_estimator(scale_flat_w2 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zpaul", inquiry = "mturk_flat_w2", label = "Published, mturk_flat_w2") +
  declare_estimator(scale_flat_w3 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zpaul", inquiry = "mturk_flat_w3", label = "Published, mturk_flat_w3") +
  declare_estimator(scale_vets_w1 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zveterans", inquiry = "mturk_vets_w1", label = "Published, mturk_vets_w1") +
  declare_estimator(scale_vets_w2 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zveterans", inquiry = "mturk_vets_w2", label = "Published, mturk_vets_w2") +
  declare_estimator(scale_vets_w3 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zveterans", inquiry = "mturk_vets_w3", label = "Published, mturk_vets_w3") +
  declare_estimator(scale_wall_w1 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zwallstreet", inquiry = "mturk_wall_w1", label = "Published, mturk_wall_w1") +
  declare_estimator(scale_wall_w2 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zwallstreet", inquiry = "mturk_wall_w2", label = "Published, mturk_wall_w2") +
  declare_estimator(scale_wall_w3 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zwallstreet", inquiry = "mturk_wall_w3", label = "Published, mturk_wall_w3") +
  declare_estimator(scale_climate_w1 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zclimate", inquiry = "mturk_climate_w1", label = "Published, mturk_climate_w1") +
  declare_estimator(scale_climate_w2 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zclimate", inquiry = "mturk_climate_w2", label = "Published, mturk_climate_w2") +
  declare_estimator(scale_climate_w3 ~ Z, .method = lm_robust, se_type = "HC2", subset = sample == "mturk",
    term = "Zclimate", inquiry = "mturk_climate_w3", label = "Published, mturk_climate_w3") +
  declare_estimator(scale_amtrak_w1 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5amtrak", inquiry = "elite_amtrak_w1", label = "Published, elite_amtrak_w1") +
  declare_estimator(scale_amtrak_w2 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5amtrak", inquiry = "elite_amtrak_w2", label = "Published, elite_amtrak_w2") +
  declare_estimator(scale_flat_w1 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5paul", inquiry = "elite_flat_w1", label = "Published, elite_flat_w1") +
  declare_estimator(scale_flat_w2 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5paul", inquiry = "elite_flat_w2", label = "Published, elite_flat_w2") +
  declare_estimator(scale_vets_w1 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5veterans", inquiry = "elite_vets_w1", label = "Published, elite_vets_w1") +
  declare_estimator(scale_vets_w2 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5veterans", inquiry = "elite_vets_w2", label = "Published, elite_vets_w2") +
  declare_estimator(scale_wall_w1 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5wallstreet", inquiry = "elite_wall_w1", label = "Published, elite_wall_w1") +
  declare_estimator(scale_wall_w2 ~ Z5, .method = lm_robust, se_type = "HC2", subset = sample == "elite",
    term = "Z5wallstreet", inquiry = "elite_wall_w2", label = "Published, elite_wall_w2") +
  declare_estimator(scale_amtrak_w1 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak:sample_elite", inquiry = "diff_amtrak_w1", label = "Published, diff_amtrak_w1") +
  declare_estimator(scale_amtrak_w2 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5amtrak:sample_elite", inquiry = "diff_amtrak_w2", label = "Published, diff_amtrak_w2") +
  declare_estimator(scale_flat_w1 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5paul:sample_elite", inquiry = "diff_flat_w1", label = "Published, diff_flat_w1") +
  declare_estimator(scale_flat_w2 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5paul:sample_elite", inquiry = "diff_flat_w2", label = "Published, diff_flat_w2") +
  declare_estimator(scale_vets_w1 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans:sample_elite", inquiry = "diff_vets_w1", label = "Published, diff_vets_w1") +
  declare_estimator(scale_vets_w2 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5veterans:sample_elite", inquiry = "diff_vets_w2", label = "Published, diff_vets_w2") +
  declare_estimator(scale_wall_w1 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet:sample_elite", inquiry = "diff_wall_w1", label = "Published, diff_wall_w1") +
  declare_estimator(scale_wall_w2 ~ Z5 * sample_elite, .method = lm_robust, se_type = "HC2",
    term = "Z5wallstreet:sample_elite", inquiry = "diff_wall_w2", label = "Published, diff_wall_w2") +
  declare_estimator(scale_amtrak_w1 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "mturk_amtrak_w1", label = "Lin, mturk_amtrak_w1") +
  declare_estimator(scale_amtrak_w2 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "mturk_amtrak_w2", label = "Lin, mturk_amtrak_w2") +
  declare_estimator(scale_amtrak_w3 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "mturk_amtrak_w3", label = "Lin, mturk_amtrak_w3") +
  declare_estimator(scale_flat_w1 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "mturk_flat_w1", label = "Lin, mturk_flat_w1") +
  declare_estimator(scale_flat_w2 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "mturk_flat_w2", label = "Lin, mturk_flat_w2") +
  declare_estimator(scale_flat_w3 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "mturk_flat_w3", label = "Lin, mturk_flat_w3") +
  declare_estimator(scale_vets_w1 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "mturk_vets_w1", label = "Lin, mturk_vets_w1") +
  declare_estimator(scale_vets_w2 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "mturk_vets_w2", label = "Lin, mturk_vets_w2") +
  declare_estimator(scale_vets_w3 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "mturk_vets_w3", label = "Lin, mturk_vets_w3") +
  declare_estimator(scale_wall_w1 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "mturk_wall_w1", label = "Lin, mturk_wall_w1") +
  declare_estimator(scale_wall_w2 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "mturk_wall_w2", label = "Lin, mturk_wall_w2") +
  declare_estimator(scale_wall_w3 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "mturk_wall_w3", label = "Lin, mturk_wall_w3") +
  declare_estimator(scale_climate_w1 ~ D_climate, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "climate"),
    term = "D_climate", inquiry = "mturk_climate_w1", label = "Lin, mturk_climate_w1") +
  declare_estimator(scale_climate_w2 ~ D_climate, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "climate"),
    term = "D_climate", inquiry = "mturk_climate_w2", label = "Lin, mturk_climate_w2") +
  declare_estimator(scale_climate_w3 ~ D_climate, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "mturk" & Z %in% c("control", "climate"),
    term = "D_climate", inquiry = "mturk_climate_w3", label = "Lin, mturk_climate_w3") +
  declare_estimator(scale_amtrak_w1 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "elite_amtrak_w1", label = "Lin, elite_amtrak_w1") +
  declare_estimator(scale_amtrak_w2 ~ D_amtrak, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "amtrak"),
    term = "D_amtrak", inquiry = "elite_amtrak_w2", label = "Lin, elite_amtrak_w2") +
  declare_estimator(scale_flat_w1 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "elite_flat_w1", label = "Lin, elite_flat_w1") +
  declare_estimator(scale_flat_w2 ~ D_paul, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "paul"),
    term = "D_paul", inquiry = "elite_flat_w2", label = "Lin, elite_flat_w2") +
  declare_estimator(scale_vets_w1 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "elite_vets_w1", label = "Lin, elite_vets_w1") +
  declare_estimator(scale_vets_w2 ~ D_veterans, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "veterans"),
    term = "D_veterans", inquiry = "elite_vets_w2", label = "Lin, elite_vets_w2") +
  declare_estimator(scale_wall_w1 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "elite_wall_w1", label = "Lin, elite_wall_w1") +
  declare_estimator(scale_wall_w2 ~ D_wallstreet, .method = lm_lin, covariates = ~ pid_7 + female + educ + age + nonwhite + ideo_liberal + ideo_conservative, subset = sample == "elite" & Z %in% c("control", "wallstreet"),
    term = "D_wallstreet", inquiry = "elite_wall_w2", label = "Lin, elite_wall_w2")
