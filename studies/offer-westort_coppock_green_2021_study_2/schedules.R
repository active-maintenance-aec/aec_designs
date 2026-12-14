# Offer-Westort, Coppock, and Green (2021), Study 2: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# One model set per party, bound by rows ----
# The two parties were assigned by separate bandits, and the encouragements work differently in
# each (Democrats' means run 0.43 to 0.55, Republicans' 0.33 to 0.44), so each party gets its own
# model_set() call (one assignment factor, three outcomes) and the schedules are stacked. The
# Democrats are drawn first; the order is part of the reproducibility contract. The three
# outcomes are binary and are imputed one at a time, each given the seven pre-treatment
# covariates, so within a unit the three imputed outcomes are independent given the covariates (the
# observed outcomes are not: see fidelity_check.csv for the spread of their sum). The weights
# are the deposit's inverse assignment probabilities, so the constant model reproduces the
# published weighted arm means. The ex ante family starts from the control arm: all five
# encouragements raise every outcome by `effect` (the paper's weighted averages are 0.04 to 0.07
# for the lottery), or the lottery alone does (it is the encouragement the data favor in both
# parties, so the bandit has a clear leader to find). Slopes are zero. Nonresponse is held at its
# coded value (0) in every model.
ex_ante_grid <- tibble(effect = c(0, 0.05, 0.1, 0.05, 0.1), slope = 0, arm = c(NA, NA, NA, "lottery", "lottery"))

party_sets <- map(set_names(c("democrat", "republican")), \(party) {
  model_set(filter(dat, pid == party), outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = set_names(rep(list(outcomes), length(treated_arms)), treated_arms),
    scale = c(Y_deficit = 1, Y_unemp = 1, Y_nfi = 1), bounds = c(0, 1), weights = "weights", type = "discrete",
    draw_within_bounds = TRUE)
})
support <- c(attr(party_sets$democrat, "support"), attr(party_sets$republican, "support"))
stopifnot(identical(names(party_sets$democrat), names(party_sets$republican)))

# Stacked schedules, with each unit's mean of the three potential outcomes ----
# `Y_bar_Z_<arm>` is the potential outcome of the paper's pooled regression (the three outcomes
# stacked, one row per outcome), so the inquiries average it.
model_names <- names(party_sets$democrat)
schedules <- map(set_names(model_names), \(m) {
  bind_rows(party_sets$democrat[[m]], party_sets$republican[[m]]) |>
    mutate(
      Y_bar_Z_control = (Y_deficit_Z_control + Y_unemp_Z_control + Y_nfi_Z_control) / 3,
      Y_bar_Z_lottery = (Y_deficit_Z_lottery + Y_unemp_Z_lottery + Y_nfi_Z_lottery) / 3,
      Y_bar_Z_accuracy = (Y_deficit_Z_accuracy + Y_unemp_Z_accuracy + Y_nfi_Z_accuracy) / 3,
      Y_bar_Z_google = (Y_deficit_Z_google + Y_unemp_Z_google + Y_nfi_Z_google) / 3,
      Y_bar_Z_direction = (Y_deficit_Z_direction + Y_unemp_Z_direction + Y_nfi_Z_direction) / 3,
      Y_bar_Z_extratime = (Y_deficit_Z_extratime + Y_unemp_Z_extratime + Y_nfi_Z_extratime) / 3
    ) |>
    select(unit, id, pid, batch, weights, all_of(covariates), matches("^Y_(deficit|unemp|nfi|bar)_Z_"))
})
models <-
  model_table(ex_ante_grid) |>
  select(design, family, rho, effect, slope, any_of("arm"))
stopifnot(setequal(model_names, models$design))
