# Flores and Coppock (2018), Experiment 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# The four cells are one assignment variable ----
# model_set() takes one assignment variable with a control level, so the 2 x 2 is the four-level
# factor Z, with the English ad in the English survey as control. Each of the three other cells
# is a "treated condition" with its own potential outcome. A factor's effect is then a
# contrast of cells (design.R), not a column of the schedule.
#
# The ex ante grid maps effects onto cells through `targets`: an effect lands on a cell for the
# outcomes listed. The Spanish ad moves the four candidate outcomes, so both Spanish-ad cells
# target them; the Spanish survey moves linked fate (the paper's one survey-language outcome,
# Table 9), so both Spanish-survey cells target it. The Spanish-ad, Spanish-survey cell gets
# each effect once, not twice: the two factors act on different outcomes, so every ex ante
# model has a zero interaction by construction. Interaction power under an ex ante model is
# therefore the test's size, and a nonzero interaction enters only through the ex post models.
# Ex ante effects are in control-cell standard deviations of each outcome.
#
# Every outcome is discrete (0/1, 1 to 7, or 0 to 3), so every model keeps the potential
# outcomes on the observed categories: the copula fits each cell as a logit or an ordered logit,
# the forest as a probability forest, the constant and ex ante models round at random onto the
# categories, keeping each average effect in expectation.
control_sd <- map_dbl(set_names(outcomes), \(y) sd(dat[[y]][dat$Z == "en_ad_en_survey"], na.rm = TRUE))
bounds <- list(general = c(0, 1), like = c(1, 7), cares = c(0, 1), confidence = c(0, 3), linked_fate = c(0, 3))

ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.05, 0.1, 0.15, 0.2, 0.3), slope = 0),
  tibble(effect = 0.15, slope = c(0.05, 0.1))
)

targets <- list(
  es_ad_en_survey = c("general", "like", "cares", "confidence"),
  en_ad_es_survey = "linked_fate",
  es_ad_es_survey = c("general", "like", "cares", "confidence", "linked_fate")
)

schedules <- model_set(dat,
  outcomes = outcomes, assignment = "Z", control = "en_ad_en_survey", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = targets, scale = control_sd, bounds = bounds, type = "discrete")
support <- attr(schedules, "support")

models <- model_table(ex_ante_grid)

# redesign() copies every schedule into every design, so keep only what the design reads.
schedules <- map(schedules, \(schedule) select(schedule, all_of(covariates), matches("_Z_")))
