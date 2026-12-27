# Offer-Westort, Coppock, and Green (2021), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Two topics, one model set each ----
# The minimum wage question (10 wordings) and the right-to-work question (8 wordings) are two
# independent bandits run on the same respondents, so each topic gets its own model_set() call
# (one assignment factor and one outcome each) and the schedules are joined side by side. The mw
# set is drawn first; the order is part of the reproducibility contract.
# The outcome is binary and every wording measures the same support question, so the standard set
# applies (type = "discrete", values 0 and 1). The covariate is the batch (arrival order), the
# only pre-treatment column in the deposit, so the copula and forest fits let a wording's
# support drift with the arrival batch. The weights are the deposit's inverse assignment
# probabilities, so the observed arm means that the constant model reproduces are the published
# IPW means (the paper's own simulations treat them as the truth). The ex ante family starts from
# the first wording (the reference arm) and raises one wording's support by `effect`, the
# wording of each topic with the highest unweighted mean (p3_N and p4_BM; by the weighted means
# p3_Y and p4_CA lead), leaving the others at the reference arm's level. The
# hypothesized effect is on the IPW-weighted mean; the inquiries average over respondents, so
# the estimand differs from `effect` by a few tenths of a point, and diagnosands carry the exact
# estimand. Ex ante slopes are zero: the batch is no prognostic score. Nonresponse: none.
ex_ante_grid <- tibble(effect = c(0, 0.02, 0.05, 0.1), slope = 0)
covariates <- "batch"

cell_sets <- list(
  mw = model_set(dat, outcomes = "Y_mw", assignment = "Z_mw", control = "p1_Y", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = list(p3_N = "Y_mw"), scale = c(Y_mw = 1), bounds = c(0, 1),
    weights = "weights_mw", type = "discrete", draw_within_bounds = TRUE),
  rtw = model_set(dat, outcomes = "Y_rtw", assignment = "Z_rtw", control = "p1_CA", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = list(p4_BM = "Y_rtw"), scale = c(Y_rtw = 1), bounds = c(0, 1),
    weights = "weights_rtw", type = "discrete", draw_within_bounds = TRUE)
)
support <- c(attr(cell_sets$mw, "support"), attr(cell_sets$rtw, "support"))
stopifnot(identical(names(cell_sets$mw), names(cell_sets$rtw)))

# The true best wording of each topic under each model: the arm with the highest mean potential
# outcome. The design's best-arm inquiry is its mean, and the best-arm estimator reads this column.
best_arm <- function(schedule, outcome, assignment, arms) {
  means <- colMeans(schedule[str_c(outcome, "_", assignment, "_", arms)])
  arms[which.max(means)]
}

model_names <- names(cell_sets$mw)
schedules <- map(set_names(model_names), \(m) {
  mw <- cell_sets$mw[[m]]
  rtw <- cell_sets$rtw[[m]]
  dat |>
    select(unit, id, batch) |>
    left_join(select(mw, unit, matches("^Y_mw_Z_mw_")), by = "unit") |>
    left_join(select(rtw, unit, matches("^Y_rtw_Z_rtw_")), by = "unit") |>
    mutate(
      best_mw = best_arm(mw, "Y_mw", "Z_mw", arms_mw),
      best_rtw = best_arm(rtw, "Y_rtw", "Z_rtw", arms_rtw)
    )
})
models <-
  model_table(ex_ante_grid) |>
  select(design, family, rho, effect, slope)
stopifnot(setequal(model_names, models$design))
