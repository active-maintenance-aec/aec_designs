# Coppock and McClellan (2019), the Berinsky rumor experiment: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models condition on ----
# The deposit has no pre-treatment covariate, so every model conditions on `position`, the
# respondent's place in the file. The outcome is a three-category answer (-1, 0, 1), so every
# model draws a category: the copula and forest draws from an ordered logit (or a probability
# forest), the constant and ex ante shifts by rounding onto -1, 0, and 1 at random with the
# rounding balanced so the average effect lands on the hypothesis. The one respondent with no
# scored answer is held fixed across arms (NA in every schedule column). The ex ante effect moves
# all four non-control arms by the same amount, in the direction a correction is meant to move
# belief (down); the grid runs from zero to a fifth of a point on the three-point scale, past
# the largest observed effect (the Republican correction, -0.077).
ex_ante_grid <- tibble(effect = c(0, -0.05, -0.1, -0.15, -0.2), slope = 0)

type <- "discrete"
cell_sets <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "control", covariates = "position",
  ex_ante_grid = ex_ante_grid,
  targets = list(rumor = "Y", rumor_nonpartisan = "Y", rumor_republican = "Y", rumor_democrat = "Y"),
  scale = c(Y = 1), bounds = c(-1, 1), type = type, draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")
schedules <- map(cell_sets, \(s) select(s, unit, position, matches("^Y_Z_")))
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
