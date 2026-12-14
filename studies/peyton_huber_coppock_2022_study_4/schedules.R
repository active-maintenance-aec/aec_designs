# Peyton, Huber, and Coppock (2022), Study 4: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Model set ----
# The outcome is -1, 0, or 1, and the wording effect is large (0.43 in Glass's delta units, 0.32
# on the raw scale), so the ex post models matter more than the ex ante ones. The outcome is
# discrete, so every model keeps both potential outcomes in {-1, 0, 1}: the copula fits each
# arm's answer as an ordered logit on the covariates (weeks and demographics), the forest as a
# probability forest, and a latent normal score ties a respondent's two answers (rho = 1 keeps
# their order, rho = 0 makes them independent). Ex ante effects are additive on the raw [-1, 1]
# scale: the welfare-wording outcome plus the effect, rounded at random onto -1, 0, and 1 so the
# average effect holds in expectation. The control column is the observed welfare-wording
# outcome for those who saw it, and no assistance-to-the-poor answer enters. Item
# nonresponse (1,075 of 12,230) is held fixed: the responders are the population.
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.05, 0.1, 0.2, 0.3), slope = 0),
  tibble(effect = 0.2, slope = 0.1)
)

schedules <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "welfare", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(poor = "Y"), scale = c(Y = 1), bounds = c(-1, 1),
  type = "discrete")
support <- attr(schedules, "support")
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
