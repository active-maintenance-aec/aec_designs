# Green et al. (2016), Experiment 3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed. Every model fills in each precinct's vote share under all three conditions
# (Control, Treated, Adjacent) from its observed one. Every precinct is analysed.

set.seed(343)

bounds <- c(0, 1)
analysed <- dat

# Ex ante effects are in SDs of the observed control precincts' vote share (25 precincts, SD 0.060),
# the same for direct and spillover effects: both treated and adjacent precincts move by the
# stated amount, so the grid says nothing about a spillover smaller or larger than the direct effect.
control_sd <- c(share = sd(analysed$share[analysed$arm == "Control"]))
ex_ante_grid <- tibble(effect = c(0, 0.25, 0.5, 0.75, 1), slope = 0)

# The observed effects that anchor the constant-effect and copula models are the inverse
# probability weighted differences (weights = "weights"), the paper's Model 1 coefficients, not
# the unweighted differences, which the unequal probabilities of the conditions bias.
raw <- model_set(analysed,
  outcomes = outcomes, assignment = "arm", control = "Control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(Treated = outcomes, Adjacent = outcomes), scale = control_sd,
  bounds = bounds, type = "continuous", weights = "weights", draw_within_bounds = TRUE)
support <- attr(raw, "support")

schedules <- raw
models <- model_table(ex_ante_grid)
