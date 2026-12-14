# Coppock, Guess, and Ternovski (2016), Study 2, second stage: the model set ----
# Sourced by diagnose.R and variations.R after ../data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Model set ----
# Three outcomes are potential outcomes of the randomized exposure Z: whether the subject was
# actually shown a tweet (actual_exposure, the compliance variable), and signing and tweeting
# (the outcomes). Compliance is post-treatment, so it is filled in as a potential outcome of
# assignment, D(Z), exactly as the outcomes are. All three are binary (type = "discrete").
#
# The standard model set varies the outcomes' potential outcomes only. Compliance comes from one
# fixed schedule in every model, the rho = 1 copula for actual_exposure, so that the first stage
# is the data's (about 0.35) rather than zero under the sharp null, which would leave the complier
# effect 0 / 0. rho = 1 ties a subject's two residuals, so a subject more likely than predicted to
# be shown the tweet without randomized exposure is more likely than predicted to be shown it with
# exposure, and the first stage has no defiers except where the fitted probabilities cross.
# The ex ante effects are additive effects of randomized exposure on the outcomes (the intent to
# treat effect, one percentage point is 0.01); the complier effect is that effect over the first
# stage.
ex_ante_grid <- tibble(effect = c(0, 0.01, 0.02, 0.04), slope = 0)

outcome_sets <- model_set(dat_network,
  outcomes = outcomes, assignment = "Z", control = "unexposed", covariates = network_covariates,
  ex_ante_grid = ex_ante_grid, targets = list(exposed = outcomes), scale = c(signed = 1, tweeted = 1),
  bounds = c(0, 1), weights = "ipw", type = "discrete", draw_within_bounds = TRUE)

compliance_set <- model_set(dat_network,
  outcomes = "actual_exposure", assignment = "Z", control = "unexposed", covariates = network_covariates,
  ex_ante_grid = tibble(effect = 0, slope = 0), targets = list(exposed = "actual_exposure"),
  scale = c(actual_exposure = 1), bounds = c(0, 1), weights = "ipw", type = "discrete", draw_within_bounds = TRUE)

compliance <- compliance_set[["Copula OLS, rho = 1"]] |> select(matches("^actual_exposure_Z_"))

schedules <- map(outcome_sets, \(s) bind_cols(s, compliance))
models <- model_table(ex_ante_grid)
support <- c(attr(outcome_sets, "support"), attr(compliance_set, "support"))
