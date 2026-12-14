# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-2: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the vaccination potential outcome in all 16 cells (mandate or control, by
# four activities, by two versions) from the paper's pre-treatment covariates: seven-point party
# ID (numeric, as in the paper), race and ethnicity, age, gender, income, education, the four
# COVID risk and worry items, and the flu shot. The cells are fit separately (about 640
# respondents each), so every coefficient differs by cell. Nothing is missing: the covariates are
# the deposit's imputed versions.
dummies <-
  dat |>
    select(race, gender, income, education) |>
    model.matrix(~ ., data = _) |>
    as_tibble() |>
    select(-1) |>
    rename_with(\(x) str_replace_all(x, "[^A-Za-z0-9]", "_"))
dat_model <- bind_cols(dat, dummies)
model_covariates <- c("pid_7", "age", "worried", "risk_month", "risk_comparative", "risk_lifetime", "flu_shot", names(dummies))
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(dat_model[[v]], dat_model$cell, sd) > 0))]

# Support: vaccination intent is 0 or 1 ----
bounds <- c(0, 1)
type <- "discrete"

# Ex ante effects, common to the eight mandate cells ----
# An effect is a change in the probability of saying one would get vaccinated, in the units of the
# published estimates (0.06 is six points). One effect moves all eight mandate cells, so the
# four activities and the two versions have the same effect and every difference between them
# is zero. The grid is anchored on the published estimates: the eight cell effects of Table S3
# run from -0.007 to 0.074 and the four activity effects of Table S4 from 0.001 to 0.072, with a
# mean of 0.047. The grid runs from zero to 0.10 in steps of 0.02, so it brackets that mean at
# 0.04 and the two middle activities (restaurant and team, 0.054 to 0.060) at 0.06, and reaches
# past the largest published effect (0.074). All 15 conditions other than the reference control
# start from the reference control's outcomes in the ex ante models (model_set() moves only the
# targeted cells), so the eight control cells share one control outcome, and the mandate cell of
# an activity and version differs from its own control cell by exactly the hypothesized effect.
# The weights go to model_set(), so the rounding that lands each effect on 0 and 1 holds the
# survey-weighted average effect (the inquiries' estimand) at the hypothesized value.
ex_ante_grid <- tibble(effect = c(0, 0.02, 0.04, 0.06, 0.08, 0.1), slope = 0)
mandate_cells <- str_subset(levels(dat$cell), "^mandate_")

cell_sets <- model_set(dat_model,
  outcomes = "Y", assignment = "cell", control = reference_cell, covariates = model_covariates, weights = "weights",
  ex_ante_grid = ex_ante_grid, targets = set_names(rep(list("Y"), length(mandate_cells)), mandate_cells), scale = c(Y = 1),
  bounds = bounds, type = type, draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")

# The ex ante model in which the effect differs across activities ----
# The mandate's effect in each activity is the published pooled estimate (Table S4: concert 0.001,
# restaurant 0.060, team 0.054, trip 0.072), the same in both versions of the activity. The
# multipliers are those estimates over their mean (0.047), so their mean is exactly 1: the
# average of the four activity effects, which is the pooled effect of the equal-weight inquiries,
# stays at the stated 0.047. The implied activity effects are the multiplier times 0.047. This
# model is built by shift_arms(), the function model_set() calls for each ex ante row, on the
# effect-zero ex ante schedule, with one effect per mandate cell. A second model_set() call with
# arm_multiplier would draw its own control outcomes, so the activity-varying model would differ
# from the common-effect models in its control column as well as its effects; here every ex ante
# model shares one control column and differs only in its effects.
published_activity <- c(concert = 0.0012626, restaurant = 0.0604285, team = 0.0544912, trip = 0.0721322)
varying_effect <- 0.047
multiplier <- published_activity / mean(published_activity)
cell_effects <- set_names(varying_effect * multiplier[str_extract(mandate_cells, "(?<=^mandate_)[a-z]+")], mandate_cells)
varying_name <- "Ex ante, activities differ, effect = 0.047"
cell_sets[[varying_name]] <-
  shift_arms(cell_sets[["Ex ante, effect = 0, slope = 0"]], outcome = "Y", assignment = "cell", control = reference_cell,
    effects = cell_effects, values = 0:1, bounds = bounds, weights = "weights")

schedules <- map(cell_sets, \(s) select(s, unit, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot, matches("^Y_cell_")))
model_names <- names(schedules)
models <-
  model_table(ex_ante_grid) |>
  mutate(size = abs(effect)) |>
  select(design, family, rho, effect, slope, size) |>
  add_row(design = varying_name, family = "Ex ante, activities differ", rho = 0, effect = varying_effect, slope = 0, size = varying_effect)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
