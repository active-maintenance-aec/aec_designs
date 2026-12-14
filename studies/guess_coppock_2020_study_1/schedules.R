# Guess and Coppock (2020), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the potential outcomes of both post-treatment outcomes from the same
# pre-treatment covariates: the paper's demographic, party, and ideology covariates, and the
# pre-treatment wave of the outcomes themselves (the support item, which is `pro`, and the scale).
# The pre-treatment scale correlates 0.79 with the post-treatment scale and the pre-treatment
# support item 0.73 with the post-treatment one, so the fits are tight, and that tightness is what
# a pre-treatment adjustment can buy. The arms are fit separately, so the covariates' coefficients
# differ by arm. Nonresponse (23 respondents on the support item, 45 on the scale) is held fixed
# across arms: a respondent who skipped an item has NA in every column of that outcome.
# The two outcomes are filled in separately, so a model's support answers and scale answers are not
# tied to each other beyond their shared covariates.
dummies <-
  dat |>
    select(PPREG4, PPGENDER, PPMARIT, XPARTY7, IDEO) |>
    model.matrix(~ ., data = _) |>
    as_tibble() |>
    select(-1) |>
    rename_with(\(x) str_replace_all(x, "[^A-Za-z0-9]", "_"))
dat_model <- bind_cols(dat, dummies)
model_covariates <- c("ppagecat", "PPEDUCAT", "hispanic", "PPINCIMP", "working", names(dummies), "W1_Q1", "w1_scale_filled", "w1_scale_missing")
outcomes <- c("W2_scale", "W2_Q1")
answered <- filter(dat_model, !is.na(W2_scale), !is.na(W2_Q1))
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(answered[[v]], answered$Z, sd) > 0))]

# Support: the support item is 0 or 1; the scale lies within the range observed in either wave ----
# About 17 percent of respondents sit exactly at the scale's upper bound (every item at its most
# supportive answer), and a continuous draw censored at the bound rebuilt only about 7 percent of
# them, so the scale is two-part with a mass point at its upper bound: the probability of the
# bound, then a continuous draw below it.
bounds <- list(W2_scale = range(c(dat$W1_scale, dat$W2_scale), na.rm = TRUE), W2_Q1 = c(0, 1))
type <- list(W2_scale = "two_part", W2_Q1 = "discrete")
mass_point <- list(W2_scale = bounds$W2_scale[2], W2_Q1 = 0)

# Ex ante effects ----
# An effect of 1 is one control-arm standard deviation on the scale (1.02) and 0.2 on the support
# item (a fifth of its 0 to 1 range, about 0.4 of its standard deviation of 0.47), and lands on both
# outcomes at once. The support item gets the smaller unit because proponents are already at 0.93,
# so no model can lift them by more than 0.07. The arms push in opposite directions,
# and an outcome that piles at an end of its support cannot move that way (93 percent of
# proponents support gun control at baseline), so the family has two halves: a positive effect of
# positive information (the negative arm keeps its control outcomes) and a negative effect of
# negative information (the positive arm keeps its control outcomes). A zero effect is shared.
# The grid's `arm` column names the arm each row moves, so one model_set() call holds both halves.
effect_unit <- c(W2_scale = sd(dat$W2_scale[dat$Z == "control"], na.rm = TRUE), W2_Q1 = 0.2)

ex_ante_grid <- bind_rows(
  tibble(effect = 0, slope = 0, arm = NA_character_),
  tibble(effect = c(0.1, 0.2, 0.3, 0.2), slope = c(0, 0, 0, 0.1), arm = "pro_information"),
  tibble(effect = c(-0.1, -0.2, -0.3, -0.2), slope = c(0, 0, 0, -0.1), arm = "con_information")
)

cell_sets <- model_set(dat_model,
  outcomes = outcomes, assignment = "Z", control = "control", covariates = model_covariates, weights = "weight2",
  ex_ante_grid = ex_ante_grid, targets = list(pro_information = outcomes, con_information = outcomes), scale = effect_unit,
  bounds = bounds, type = type, draw_within_bounds = TRUE, cells = "pro", mass_point = mass_point)
support <- attr(cell_sets, "support")

schedules <- map(cell_sets, \(s) select(s, unit, anon_id, weight2, pro, all_of(covariates_published), W1_Q1, w1_scale_filled, w1_scale_missing, matches("^W2_(scale|Q1)_Z_")))
model_names <- names(schedules)
models <-
  model_table(ex_ante_grid) |>
  mutate(size = abs(effect)) |>
  select(design, family, rho, effect, slope, arm, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
