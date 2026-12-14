# Coppock and Green (2022), the welfare wording experiment: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models fill in ----
# Each respondent has two potential outcomes per outcome, one under the "aid to the poor" wording
# (control) and one under the "welfare" wording. Every outcome is discrete (welfare_good has three
# categories, gov_reduce_ineq seven, medicaid_good is 0 or 1), so every model keeps each potential
# outcome on the outcome's observed categories: the copula fits an ordered logit (a logit for
# medicaid_good) on the covariates within each arm, the forest a probability forest, and the constant
# and ex ante shifts round at random onto the categories, balanced so each average effect lands on the
# hypothesis. The two samples are separate model_set() calls (each with its own covariate fits and
# residuals) stacked into one schedule. Item nonresponse (22 to 27 replication respondents per outcome
# and at most three original respondents) is held fixed across arms: NA in every schedule column of
# that outcome.
#
# The wording changes the question asked in the treated arm for the target outcome only: welfare_good
# is the item whose wording differs, and the other two items are asked identically in both arms. The
# ex ante effect moves the target only, negative because the welfare wording lowers it (more "too
# much" answers), in control standard deviations of welfare_good with one SD for both samples (the
# two control arms pooled) so that the same hypothesis holds in both and every cross-sample difference
# is zero under the ex ante family. The arms' SDs on the target are 0.74 and 0.77 (original) and 0.67
# and 0.76 (replication); on a three-category item a mean that moves toward the middle spreads the
# distribution, so the control arm's spread stands in for both (the bound explains the gap, not a
# different instrument).
control_sd <- map_dbl(set_names(outcomes), \(y) sd(dat[[y]][dat$Z == "control"], na.rm = TRUE))
bounds <- list(welfare_good = c(1, 3), gov_reduce_ineq = c(1, 7), medicaid_good = c(0, 1))
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.1, 0.2, 0.3, 0.5, 0.8), slope = 0),
  tibble(effect = 0.2, slope = 0.1)
)

sample_sets <- map(set_names(levels(dat$sample)), \(s) {
  model_set(filter(dat, sample == s),
    outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = list(welfare = "welfare_good"),
    scale = c(welfare_good = -control_sd[["welfare_good"]], gov_reduce_ineq = control_sd[["gov_reduce_ineq"]], medicaid_good = control_sd[["medicaid_good"]]),
    bounds = bounds, type = "discrete")
})
models <- model_table(ex_ante_grid)
model_names <- models$design
stopifnot(all(map_lgl(sample_sets, \(s) identical(names(s), model_names))))

# One schedule per model: every respondent, the potential outcomes, and each outcome's unit-level effect ----
schedules <- map(model_names, \(name) {
  map(sample_sets, \(s) s[[name]]) |>
    list_rbind() |>
    arrange(unit) |>
    mutate(
      tau_welfare_good = welfare_good_Z_welfare - welfare_good_Z_control,
      tau_gov_reduce_ineq = gov_reduce_ineq_Z_welfare - gov_reduce_ineq_Z_control,
      tau_medicaid_good = medicaid_good_Z_welfare - medicaid_good_Z_control
    ) |>
    select(unit, sample, all_of(outcomes), all_of(covariates), matches("_Z_"), starts_with("tau_"))
}) |> set_names(model_names)
support <- attr(sample_sets[[1]], "support")
