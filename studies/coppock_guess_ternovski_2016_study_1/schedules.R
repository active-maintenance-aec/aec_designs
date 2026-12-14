# Coppock, Guess, and Ternovski (2016), Study 1, first stage: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Model set ----
# The control arm (the public tweet alone) has no signers and no tweeters, so every control
# outcome is observed at zero and the ex ante family starts from a column of zeros: the
# hypothesized effect is the whole treated rate. Ex ante effects are therefore additive and in
# absolute rates (one percentage point is 0.01), applied to both outcomes in both direct message
# arms. The observed effects are 3.9 and 3.3 points on signing and 2.7 and 1.6 on tweeting.
# Both outcomes are binary, so every imputed outcome is 0 or 1 (type = "discrete"); the ex ante
# shifts round onto {0, 1} with the expected value preserved.
ex_ante_grid <- tibble(effect = c(0, 0.01, 0.02, 0.03, 0.04), slope = 0)

schedules <- model_set(dat,
  outcomes = outcomes, assignment = "Z", control = "pub", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(fol = outcomes, org = outcomes),
  scale = c(signed = 1, tweeted = 1), bounds = c(0, 1), type = "discrete", draw_within_bounds = TRUE)
models <- model_table(ex_ante_grid)
support <- attr(schedules, "support")
