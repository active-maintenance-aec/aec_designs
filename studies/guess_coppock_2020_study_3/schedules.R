# Guess and Coppock (2020), Study 3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the potential outcomes of both post-treatment items, in all six arms, from
# the paper's covariates: the two pre-treatment outcomes (support correlates 0.93 with its
# post-treatment answer, deterrence 0.76), age band, sex, education, ideology, and race. Ideology
# and race enter as dummies, with the sparse race categories (native, other, and don't know, 22
# respondents) pooled. The arms are fit separately, about 110 respondents each, so the fits are
# ordered logits with a dozen covariates. Both outcomes are 7-point items, so they are discrete:
# a potential outcome is one of the seven categories, and a copula draw takes a uniform inside
# the unit's own category interval.
dummies <-
  dat |>
  mutate(race_other = fct_collapse(race, other = c("native", "other", "DK"))) |>
  select(ideology, race_other) |>
  model.matrix(~ ., data = _) |>
  as_tibble() |>
  select(-1) |>
  rename_with(\(x) str_replace_all(x, "[^A-Za-z0-9]", "_"))
dat_model <- bind_cols(dat, dummies)
model_covariates <- c("support_recode_T1", "deter_recode_T1", "age", "female", "educ", names(dummies))
# The ordered-logit fit starts from the covariates as given, and the strong pre-treatment items
# make its start values non-finite on the raw scales; the covariates enter the fits as standardized copies
# (`m_*`), and the schedules keep the raw columns.
dat_model <- mutate(dat_model, across(all_of(model_covariates), \(x) as.numeric(scale(x)), .names = "m_{.col}"))
model_covariates <- str_c("m_", model_covariates)
outcomes <- c("support_recode_T2", "deter_recode_T2")
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(dat_model[[v]], dat_model$Z, sd) > 0))]

# Support: every potential outcome is an integer from 1 to 7 ----
bounds <- list(support_recode_T2 = c(1, 7), deter_recode_T2 = c(1, 7))
type <- list(support_recode_T2 = "discrete", deter_recode_T2 = "discrete")

# Ex ante effects, in points on the 7-point scale per reading ----
# The published coefficients are per reading (a Pro Null respondent has one pro reading, a Pro
# Pro respondent two), in scale points, and run from 0.05 to 0.35, so the grid is 0.1, 0.2, and 0.3
# points per reading. An effect hypothesized on a 7-point outcome must leave room: opponents
# average 1.8 on support, so a standard-deviation unit (2.1 points) would carry two readings
# below the floor. Two families, each moving every non-control arm in both outcomes at once:
# "persuasion" (each reading moves a respondent that many points in its own direction, pro up
# and con down, so no group backlashes) and "backlash" (a counter-attitudinal reading, a pro
# reading for an opponent or a con reading for a proponent, moves respondents the other way, and
# an attitude-consistent reading moves them in its own direction). The Pro Con arm, one reading
# of each, has no net effect in either family. model_set() builds the zero-effect model; the
# per-reading effects need a different effect per arm and per group, which its grid does not
# carry, so they are shifted here from the same rho = 0 copula it starts from.
ex_ante_grid <- tibble(effect = 0, slope = 0)
cell_sets <- model_set(dat_model,
  outcomes = outcomes, assignment = "Z", control = "NN", covariates = model_covariates,
  ex_ante_grid = ex_ante_grid, targets = list(PC = outcomes, PN = outcomes, PP = outcomes, CN = outcomes, CC = outcomes), scale = c(support_recode_T2 = 1, deter_recode_T2 = 1),
  bounds = bounds, type = type, discrete = "multinomial", draw_within_bounds = TRUE, cells = "pro")
support <- attr(cell_sets, "support")

per_reading <- function(family, effect, group) {
  consistent <- c(PN = 1, PP = 2, CN = -1, CC = -2, PC = 0)
  if (family == "backlash") {
    counter <- if (group == "opponent") c(PN = -1, PP = -2, CN = 0, CC = 0, PC = 0) else c(PN = 0, PP = 0, CN = 1, CC = 2, PC = 0)
    consistent <- if_else(counter == 0, consistent, counter)
  }
  effect * consistent
}
ex_ante_from_copula <- function(family, effect) {
  start <- cell_sets[["Copula OLS, rho = 0"]]
  pieces <-
    map(c(opponent = 0, proponent = 1), \(is_pro) {
      rows <- start$pro == is_pro
      group <- names(which(c(opponent = 0, proponent = 1) == is_pro))
      reduce(outcomes, \(d, y) {
        shift_arms(d, outcome = y, assignment = "Z", control = "NN", effects = per_reading(family, effect, group),
          values = 1:7, bounds = c(1, 7))
      }, .init = start[rows, ])
    })
  bind_rows(pieces) |> arrange(unit)
}
persuasion_effects <- c(0.1, 0.2, 0.3)
ex_ante_custom <- c(
  map(persuasion_effects, \(e) ex_ante_from_copula("persuasion", e)),
  map(persuasion_effects, \(e) ex_ante_from_copula("backlash", e))
) |>
  set_names(c(
    str_c("Ex ante, persuasion, effect = ", persuasion_effects, ", slope = 0"),
    str_c("Ex ante, backlash, effect = ", persuasion_effects, ", slope = 0")
  ))
cell_sets <- c(cell_sets, ex_ante_custom)

schedules <- map(cell_sets, \(s) select(s, unit, anon_id, pro, all_of(covariates_published), matches("^(support|deter)_recode_T2_Z_")))
model_names <- names(schedules)
models <-
  bind_rows(
    model_table(ex_ante_grid),
    tibble(
      design = names(ex_ante_custom), family = "Ex ante", rho = 0, effect = rep(persuasion_effects, 2), slope = 0,
      arm = rep(c("persuasion", "backlash"), each = length(persuasion_effects))
    )
  ) |>
  mutate(size = abs(effect)) |>
  select(design, family, rho, effect, slope, arm, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
