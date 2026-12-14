# Coppock, Green, and Porter (2026), Hypotheticals Study 2: the model set ----
# Run from the repository root (sourced by diagnose.R and variations.R).
# Every model conditions on pre-treatment party identification and the batch indicators. The outcome is a
# seven-point answer, so every model draws a category: the copula and forest draws from an ordered logit
# (or a probability forest) fitted arm by arm, the constant and ex ante shifts by rounding onto 1 to 7 at
# random so the average effect lands on the hypothesis. The 27 respondents with no post-treatment answer
# are held fixed across arms (NA in every schedule column). Effects are in scale points, negative toward the
# Democrats. The ex ante effect is that of the pro-Democratic scenarios; the pro-Republican scenarios get the
# same size with the opposite sign (`arm_multiplier` of -1). The grid brackets the published effects on
# party identification, which are near 0.04 points in both directions.

source("studies/coppock_green_porter_2026_study_h2/data.R")
source("R/model_set.R")

set.seed(343)

ex_ante_grid <- tibble(effect = c(0, -0.05, -0.1, -0.2, -0.4), slope = 0)

treated <- setdiff(levels(dat$Z), "status_quo")
cell_sets <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "status_quo", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = map(set_names(treated), \(z) "Y"), scale = c(Y = 1),
  arm_multiplier = c(pro_dem = 1, pro_rep = -1),
  bounds = c(1, 7), type = "discrete", draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")
schedules <- map(cell_sets, \(s) select(s, unit, all_of(covariates), matches("^Y_Z_")))
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
