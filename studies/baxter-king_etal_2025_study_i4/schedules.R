# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-4: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the potential outcome (is somewhat likely, very likely, or definitely will get the children the bivalent booster)
# in both conditions from the paper's pre-treatment covariates: seven-point party ID
# (numeric, as in the paper), race and ethnicity, age, gender, income, education, the four COVID
# risk and worry items, and the flu shot. The two arms are fit separately (about 800 respondents
# each). Nothing is missing: the covariates are the deposit's imputed versions.
dummies <-
  dat |>
    select(race, gender, income, education) |>
    model.matrix(~ ., data = _) |>
    as_tibble() |>
    select(-1) |>
    rename_with(\(x) str_replace_all(x, "[^A-Za-z0-9]", "_"))
dat_model <- bind_cols(dat, dummies)
model_covariates <- c("pid_7", "age", "worried", "risk_month", "risk_comparative", "risk_lifetime", "flu_shot", names(dummies))
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(dat_model[[v]], dat_model$Z, sd) > 0))]

# Support: the answer is 0 or 1 ----
bounds <- c(0, 1)
type <- "discrete"

# Ex ante effects ----
# An effect is a change in the probability of being likely to get the booster, in the same units as the published
# estimate (0.01 is one point). The published effect is 16.2 points against a standard error of 3.2, so the grid runs
# from zero to sixteen points, with one slope row (effect 0.08, slope 0.04).
ex_ante_grid <- tibble(effect = c(0, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.08), slope = c(0, 0, 0, 0, 0, 0, 0, 0.04))

cell_sets <- model_set(dat_model,
  outcomes = "Y", assignment = "Z", control = "control", covariates = model_covariates, weights = "weights",
  ex_ante_grid = ex_ante_grid, targets = list(treatment = "Y"), scale = c(Y = 1),
  bounds = bounds, type = type, draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")

schedules <- map(cell_sets, \(s) select(s, unit, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot, matches("^Y_Z_")))
model_names <- names(schedules)
models <- model_table(ex_ante_grid) |> mutate(size = abs(effect)) |> select(design, family, rho, effect, slope, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
