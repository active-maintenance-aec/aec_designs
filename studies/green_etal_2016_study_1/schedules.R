# Green et al. (2016), Experiment 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed. Every model fills in each treatable district's vote share under all three
# conditions (Control, Treated, Adjacent) from its observed one. The five untreatable districts
# are outside the analysis and outside every inquiry: they keep their observed share under every
# condition (they are never treated, but they are neighbours of treated districts and so their own
# condition changes with the assignment).

set.seed(343)

bounds <- c(0, 1)
analysed <- filter(dat, treatable == 1)
fixed <- filter(dat, treatable == 0)

# Ex ante effects are in SDs of the observed control districts' vote share (16 districts, SD 0.067),
# the same for direct and spillover effects: both treated and adjacent districts move by the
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

# Bind the fixed districts back in, in the deposit's order, with one constant column per condition.
schedules <- map(raw, \(s) {
  fixed_rows <- fixed |> mutate(share_arm_Control = share, share_arm_Treated = share, share_arm_Adjacent = share)
  bind_rows(s, fixed_rows) |> arrange(fid)
})
attr(schedules, "support") <- support
models <- model_table(ex_ante_grid)
