# Coppock and Green (2022), Study 2: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models fill in ----
# Each respondent has two potential outcomes per outcome, one under the control wording of the
# employment question and one under the religious exemption wording. Every outcome is discrete
# (officials is 0 or 1, the rest run from 1 to 7), so every model keeps each potential outcome on
# the outcome's observed categories: the copula fits an ordered logit (a logit for officials) on
# the covariates within each arm, the forest a probability forest, and the constant and ex ante
# shifts round at random onto the categories, balanced so each average effect lands on the
# hypothesis. The two samples are separate model_set() calls (so each has its own covariate fits
# and residuals) stacked into one schedule. Item nonresponse (22 to 26 replication respondents
# and at most two original respondents per outcome) is held fixed across arms: NA in every
# schedule column of that outcome.
#
# The ex ante effect moves the target outcome (employers) only, as the paper's argument has it:
# the prime changes the target question and none of the four church-state items. Effects are in
# control standard deviations of employers, with one SD for both samples (the two control arms'
# pooled SD) so that the same hypothesis holds in both samples and every cross-sample difference
# is zero under the ex ante family. The four other outcomes' ex ante effects are zero, so their
# power under the family is the test's size, and their detectable effects come from the SD of the
# estimates (the page's redesign). The wording changes the instrument for the target question in
# the treated arm only; the two arms' SDs of employers are 2.14 and 2.23 (original) and 2.14 and
# 2.20 (replication), so the control arm's spread stands in for both.
control_sd <- map_dbl(set_names(outcomes), \(y) sd(dat[[y]][dat$Z == "control"], na.rm = TRUE))
bounds <- list(employers = c(1, 7), officials = c(0, 1), ssm_amend = c(1, 7), prayer = c(1, 7), prayer_amend = c(1, 7))
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.05, 0.1, 0.15, 0.2, 0.3), slope = 0),
  tibble(effect = 0.2, slope = 0.1)
)

sample_sets <- map(set_names(levels(dat$sample)), \(s) {
  model_set(filter(dat, sample == s),
    outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = list(exemption = "employers"), scale = control_sd,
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
      tau_employers = employers_Z_exemption - employers_Z_control,
      tau_officials = officials_Z_exemption - officials_Z_control,
      tau_ssm_amend = ssm_amend_Z_exemption - ssm_amend_Z_control,
      tau_prayer = prayer_Z_exemption - prayer_Z_control,
      tau_prayer_amend = prayer_amend_Z_exemption - prayer_amend_Z_control
    ) |>
    select(unit, sample, all_of(outcomes), all_of(covariates), matches("_Z_"), starts_with("tau_"))
}) |> set_names(model_names)
support <- attr(sample_sets[[1]], "support")
