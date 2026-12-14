# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the mask-policy potential outcome in both conditions from the paper's
# pre-treatment covariates: seven-point party ID (numeric, as in the paper), race and ethnicity,
# age, gender, income, education, the four COVID risk and worry items, and the flu shot. The two
# arms are fit separately (about 16,500 respondents each). Nothing is missing: the covariates are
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
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(dat_model[[v]], dat_model$Z, sd) > 0))]

# Support: the answer is 0 or 1 ----
bounds <- c(0, 1)
type <- "discrete"

# Ex ante effects ----
# An effect is a change in the probability of choosing the more restrictive policy, in the same
# units as the published estimate (0.015 is a point and a half). The shift that holds the weighted average
# effect at its hypothesis is solved within party (`cells = "party"`), so the Democratic and the
# Republican conditional effects both equal the hypothesis and the difference in conditional
# effects is zero in every model without a slope; the slope row (effect 0.02, slope 0.02) is the
# one ex ante model with a nonzero difference.
ex_ante_grid <- tibble(effect = c(0, 0.01, 0.015, 0.02, 0.03, 0.04, 0.02), slope = c(0, 0, 0, 0, 0, 0, 0.02))

cell_sets <- model_set(dat_model,
  outcomes = "Y", assignment = "Z", control = "control", covariates = model_covariates, weights = "weights",
  ex_ante_grid = ex_ante_grid, targets = list(treatment = "Y"), scale = c(Y = 1),
  bounds = bounds, type = type, draw_within_bounds = TRUE, cells = "party")
support <- attr(cell_sets, "support")

schedules <- map(cell_sets, \(s) select(s, unit, weights, party, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot, matches("^Y_Z_")))
model_names <- names(schedules)
models <- model_table(ex_ante_grid) |> mutate(size = abs(effect)) |> select(design, family, rho, effect, slope, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
