# Peyton, Huber, and Coppock (2022), Study 3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Model set ----
# The outcome is 0 or 1 (the risky program), so every model keeps both potential outcomes in
# {0, 1}: the copula fits each frame's answer as a logit on the covariates (weeks and
# demographics), the forest as a probability forest, and a latent normal score ties a respondent's
# two answers (rho = 1 keeps their order, rho = 0 makes them independent). The loss frame raises
# the risky answer by 0.14 on the raw scale (0.30 in Glass's delta units), so the ex post models
# put the effect well away from zero and the ex ante grid brackets smaller effects. Ex ante
# effects are additive on the raw 0 to 1 scale: the gain-frame answer plus the effect, rounded at
# random onto 0 and 1 so the average effect holds in expectation. The control column is the
# observed gain-frame answer for those who saw it, and no loss-frame answer enters. Item
# nonresponse (592 of 3,413 respondents, 35 percent in week 3) is held fixed: the responders are
# the population.
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.025, 0.05, 0.1, 0.15), slope = 0),
  tibble(effect = 0.1, slope = 0.1)
)

schedules <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "gain", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(loss = "Y"), scale = c(Y = 1), bounds = c(0, 1),
  type = "discrete")
support <- attr(schedules, "support")
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
