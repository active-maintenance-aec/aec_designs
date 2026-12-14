# Yokum, Ravishankar and Coppock (2019), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Model set ----
# Ex ante effects are proportional. Most officers have zero complaints, so an additive
# reduction cannot apply to them; shift_arms() solves the shift so the average holds, which
# loads the whole reduction onto officers with positive counts. The multiplicative rows scale
# each officer's control rate by 1 + effect, so a zero stays zero and the estimand is exactly
# `effect` times the control mean. The slope row makes the reduction 10 points larger per SD
# of the prognostic score (heavier officers fall more). One additive row is kept for
# contrast: `effect` times the IPW control mean, with the shift solved within the bounds.
controls <- filter(dat, Z == "control")
control_means <- map_dbl(set_names(outcomes), \(y) weighted.mean(controls[[y]], 1 / controls$prob_0))

ex_ante_grid <- bind_rows(
  tibble(effect = -0.2, slope = 0, type = "additive"),
  tibble(effect = c(0, -0.1, -0.2, -0.3, -0.5), slope = 0, type = "multiplicative"),
  tibble(effect = -0.2, slope = -0.1, type = "multiplicative")
)

schedules <- model_set(dat,
  outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(treatment = outcomes), scale = control_means,
  bounds = c(0, Inf), weights = "weights", type = "two_part", draw_within_bounds = TRUE)
models <- model_table(ex_ante_grid)
