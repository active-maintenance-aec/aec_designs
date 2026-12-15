# Flores and Coppock (2018), Experiment 2: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# The eight cells are one assignment variable ----
# model_set() takes one assignment variable with a control level, so the 2 x 2 x 2 is the
# eight-level factor Z, with English in all three (the English Vela ad, the English Coffman ad,
# the English survey) as control. Each of the seven other cells is a "treated condition" with its
# own potential outcome on each of the nine outcomes. A factor's effect is a contrast of cells
# (design.R), not a column of the schedule.
#
# The ex ante grid maps effects onto cells through `targets`: a Spanish ad moves its own
# candidate's four outcomes, and the Spanish survey moves linked fate, the paper's one
# survey-language outcome (Table 9). So every cell with the Spanish Vela ad targets Vela's four
# outcomes, every cell with the Spanish Coffman ad targets Coffman's four, and every cell with
# the Spanish survey targets linked fate. A cell with several Spanish factors gets each effect
# once: the factors act on different outcomes, so every ex ante model has a zero interaction by
# construction and no effect of one candidate's ad on the other's rating. Interaction power
# under an ex ante model is therefore the test's size, and a nonzero interaction enters only
# through the ex post models. Ex ante effects are in control-cell standard deviations of each
# outcome.
#
# Every outcome is discrete (0/1, 1 to 7, or 0 to 3), so every model keeps the potential
# outcomes on the observed categories: the copula fits each cell as a logit or an ordered logit,
# the forest as a probability forest, the constant and ex ante models round at random onto the
# categories, keeping each average effect in expectation.
control_sd <- map_dbl(set_names(outcomes), \(y) sd(dat[[y]][dat$Z == "ve_ce_se"], na.rm = TRUE))
bounds <- list(
  vela_general = c(0, 1), vela_like = c(1, 7), vela_cares = c(0, 1), vela_confidence = c(0, 3),
  coffman_general = c(0, 1), coffman_like = c(1, 7), coffman_cares = c(0, 1), coffman_confidence = c(0, 3),
  linked_fate = c(0, 3))

ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.05, 0.1, 0.15, 0.2, 0.3), slope = 0),
  tibble(effect = 0.15, slope = c(0.05, 0.1))
)

vela_outcomes <- c("vela_general", "vela_like", "vela_cares", "vela_confidence")
coffman_outcomes <- c("coffman_general", "coffman_like", "coffman_cares", "coffman_confidence")
targets <- list(
  vs_ce_se = vela_outcomes,
  ve_cs_se = coffman_outcomes,
  vs_cs_se = c(vela_outcomes, coffman_outcomes),
  ve_ce_ss = "linked_fate",
  vs_ce_ss = c(vela_outcomes, "linked_fate"),
  ve_cs_ss = c(coffman_outcomes, "linked_fate"),
  vs_cs_ss = c(vela_outcomes, coffman_outcomes, "linked_fate")
)

schedules <- model_set(dat,
  outcomes = outcomes, assignment = "Z", control = "ve_ce_se", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = targets, scale = control_sd, bounds = bounds, type = "discrete")
support <- attr(schedules, "support")

models <- model_table(ex_ante_grid)

# redesign() copies every schedule into every design, so keep only what the design reads.
schedules <- map(schedules, \(schedule) select(schedule, all_of(covariates), matches("_Z_")))
