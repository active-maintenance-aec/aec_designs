# Coppock and McClellan (2019), the Asian disease experiment: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed. The outcome is binary (1 = Program B), so every model draws 0 or 1: the copula and
# forest draws from a probit or a probability forest, the constant and ex ante shifts by rounding
# onto 0 and 1 at random with the rounding balanced so the average effect lands on the hypothesis.
# Every model conditions on the five demographics joined from the Kam and Simas file (data.R). The
# ex ante grid is in probability points: 0.239 is the observed difference in means, and the grid
# runs from zero to 0.20.

set.seed(343)

covariates <- c("female_imp", "age01_imp", "education01_7_imp", "income01_imp", "ideology01_imp")
ex_ante_grid <- tibble(effect = c(0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2), slope = 0)

cell_sets <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(mortality = "Y"), scale = c(Y = 1),
  bounds = c(0, 1), type = "discrete", draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")
schedules <- map(cell_sets, \(s) select(s, unit, all_of(covariates), matches("^Y_Z_")))
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
