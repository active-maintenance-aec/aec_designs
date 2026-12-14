# Coppock, Green, and Porter (2026), Survey Study 4: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models condition on ----
# Every model conditions on the five pre-treatment covariates in data.R. The outcome is a seven-point
# answer, so every model draws a category: the copula and forest draws from an ordered logit (or a
# probability forest) fitted arm by arm, the constant and ex ante shifts by rounding onto 1 to 7 at
# random with the rounding balanced so the average effect lands on the hypothesis. Everyone answered,
# so no respondent is held fixed as a nonresponder. Effects are in scale points, negative toward the
# Democrats. The ex ante effect is the effect of six videos, and three videos get half of it (a
# dose-response that is linear in the number of videos), so the contrast between the doses is not
# zero under it. The observed effects of three and six videos are -0.19 and -0.17 points (SEs near
# 0.08), so a grid out to -0.75 brackets what a follow-up could hope to detect.
ex_ante_grid <- tibble(effect = c(0, -0.1, -0.25, -0.5, -0.75), slope = 0)

treated <- setdiff(levels(dat$Z), "control")
cell_sets <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = map(set_names(treated), \(z) "Y"), scale = c(Y = 1),
  arm_multiplier = c(dose_3 = 1 / 2, dose_6 = 1),
  bounds = c(1, 7), type = "discrete", draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")
schedules <- map(cell_sets, \(s) select(s, unit, all_of(covariates), matches("^Y_Z_")))
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
