# Flores and Coppock (2018), Experiment 3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# The four cells are one assignment variable ----
# model_set() takes one assignment variable with a control level, so the 2 x 2 is the four-level
# factor Z, with the English Vela ad and the English Coffman ad as control. Each of the three
# other cells is a "treated condition" with its own potential outcome on each of the eight
# outcomes. A factor's effect is a contrast of cells (design.R), not a column of the schedule.
#
# The ex ante grid maps effects onto cells through `targets`: a Spanish ad moves its own
# candidate's four outcomes. The cell with both Spanish ads gets each candidate's effect once,
# and neither ad moves the other candidate's outcomes, so every ex ante model has a zero
# interaction by construction. Ex ante effects are in control-cell standard deviations of each
# outcome, and run negative: to a monolingual respondent the Spanish ad is an ad in a language
# the respondent does not understand, and the paper's estimates are all negative.
#
# Every outcome is discrete (0/1, 1 to 7, or 0 to 3), so every model keeps the potential
# outcomes on the observed categories: the copula fits each cell as a logit or an ordered logit,
# the forest as a probability forest, the constant and ex ante models round at random onto the
# categories, keeping each average effect in expectation.
control_sd <- map_dbl(set_names(outcomes), \(y) sd(dat[[y]][dat$Z == "ve_ce"], na.rm = TRUE))
bounds <- list(
  vela_general = c(0, 1), vela_like = c(1, 7), vela_cares = c(0, 1), vela_confidence = c(0, 3),
  coffman_general = c(0, 1), coffman_like = c(1, 7), coffman_cares = c(0, 1), coffman_confidence = c(0, 3))

ex_ante_grid <- bind_rows(
  tibble(effect = c(0, -0.1, -0.2, -0.3, -0.4, -0.5), slope = 0),
  tibble(effect = -0.2, slope = c(0.05, 0.1))
)

vela_outcomes <- c("vela_general", "vela_like", "vela_cares", "vela_confidence")
coffman_outcomes <- c("coffman_general", "coffman_like", "coffman_cares", "coffman_confidence")
targets <- list(
  vs_ce = vela_outcomes,
  ve_cs = coffman_outcomes,
  vs_cs = c(vela_outcomes, coffman_outcomes)
)

schedules <- model_set(dat,
  outcomes = outcomes, assignment = "Z", control = "ve_ce", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = targets, scale = control_sd, bounds = bounds, type = "discrete")
support <- attr(schedules, "support")

models <- model_table(ex_ante_grid)

# redesign() copies every schedule into every design, so keep only what the design reads.
schedules <- map(schedules, \(schedule) select(schedule, all_of(covariates), matches("_Z_")))
