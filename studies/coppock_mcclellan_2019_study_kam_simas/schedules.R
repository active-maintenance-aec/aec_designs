# Coppock and McClellan (2019), the Kam and Simas experiment: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed. The outcome is binary (1 = the probabilistic program), so every model draws 0 or 1:
# the copula and forest draws from a probit or a probability forest, the constant and ex ante
# shifts by rounding onto 0 and 1 at random with the rounding balanced so the average effect lands
# on the hypothesis. Every model conditions on risk acceptance and five demographics.
#
# Two kinds of ex ante model. The standard grid (effect, slope = 0) gives every respondent the same
# expected effect, so the interaction of the effect with risk acceptance is zero in expectation and
# the grid traces out power for the average effect. The study-specific models give an average
# effect of 0.35 (the observed difference in means is 0.346) whose size moves linearly with risk
# acceptance: b is the change in the effect per unit of risk acceptance (the scale of the paper's
# interaction coefficient, which runs over the whole 0 to 1 range), so a respondent at the top of
# the scale has an effect b above one at the bottom. Each starts from the copula at rho = 0
# (control outcomes only, no treated outcome enters), as the standard ex ante family does, then
# shifts the treated column by shift_arms() within bins of risk acceptance. The binary outcome
# bounds the effect (a respondent already at 1 cannot rise), so the realized interaction is read
# off each schedule by the inquiry, not taken from b.

set.seed(343)

demographics <- c("female_imp", "age01_imp", "education01_7_imp", "income01_imp", "ideology01_imp")
covariates <- c("ramean", demographics)
ex_ante_grid <- tibble(effect = c(0, 0.05, 0.1, 0.15, 0.2, 0.35), slope = 0)

# A schedule with an average effect of 0.35 and an effect that changes by b per unit of risk acceptance ----
# The effect is set within eight bins of risk acceptance (equal sized by rank), each bin's average
# effect being 0.35 plus b times the bin's distance from the mean risk acceptance, and each bin's
# draws balanced within the bin. Drawing the effect unit by unit with a slope on risk acceptance
# would leave the realized interaction to the rounding noise of 1,629 binary effects (a first
# build that way realized -0.25, -0.16, -0.26, and -0.43 for b = -0.1, -0.2, -0.4, and -0.6, out
# of order); setting it by bin holds the interaction to the hypothesized value up to the bin's
# own rounding.
interaction_model <- function(b) {
  force(b)
  function() {
    fit <- fit_arms(dat, outcome = "Y", assignment = "Z", covariates = reformulate(covariates), type = "discrete", control = "control")
    pos <- draw_arms(dat, fit, rho = 0, bounds = c(0, 1))
    bins <- dplyr::ntile(dat$ramean, 8)
    for (k in 1:8) {
      rows <- which(bins == k)
      effect_k <- 0.35 + b * (mean(dat$ramean[rows]) - mean(dat$ramean))
      shifted <- shift_arms(pos[rows, ], outcome = "Y", assignment = "Z", control = "control", effects = c(mortality = effect_k),
        values = list(control = 0:1, mortality = 0:1), bounds = c(0, 1))
      pos$Y_Z_mortality[rows] <- shifted$Y_Z_mortality
    }
    pos
  }
}
interaction_b <- c(-0.1, -0.2, -0.4, -0.6)
extra <- map(interaction_b, interaction_model) |> set_names(str_c("Ex ante, effect = 0.35, interaction = ", interaction_b))

cell_sets <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(mortality = "Y"), scale = c(Y = 1),
  bounds = c(0, 1), type = "discrete", draw_within_bounds = TRUE, extra = extra)
support <- attr(cell_sets, "support")
schedules <- map(cell_sets, \(s) select(s, unit, all_of(covariates), matches("^Y_Z_")))
models <- model_table(ex_ante_grid, names(extra)) |>
  mutate(interaction = c(rep(NA_real_, 6), interaction_b, rep(0, nrow(ex_ante_grid))))
stopifnot(identical(names(schedules), models$design))
