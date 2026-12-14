# Coppock and McClellan (2019), the welfare wording experiment: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models condition on ----
# The deposit has no pre-treatment covariate, so every model conditions on `position`, the
# respondent's place in the file. The outcome is a three-category answer (1, 2, 3), so every
# model draws a category: the copula and forest draws from an ordered logit (or a probability
# forest), the constant and ex ante shifts by rounding onto 1, 2, and 3 at random with the rounding
# balanced so the average effect lands on the hypothesis. The 210 respondents with no scored
# answer are held fixed across wordings (NA in every schedule column). The ex ante effect moves
# both wordings by the same amount; the grid brackets the benchmarks: 0.693 is the 1984 GSS
# effect (a difference of zero against it), 0.808 the 2014 GSS effect, and 0.613 the observed
# Lucid assistance effect.
ex_ante_grid <- tibble(effect = c(0, 0.3, 0.5, 0.613, 0.693, 0.808), slope = 0)

type <- "discrete"
cell_sets <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "welfare", covariates = "position",
  ex_ante_grid = ex_ante_grid, targets = list(assistance = "Y", caring = "Y"), scale = c(Y = 1),
  bounds = c(1, 3), type = type, draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")
schedules <- map(cell_sets, \(s) select(s, unit, position, matches("^Y_Z_")))
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
