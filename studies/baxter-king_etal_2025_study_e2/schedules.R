# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-2: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the vaccine-intention potential outcome in all nine arms from the paper's
# pre-treatment covariates: seven-point party ID (numeric, as in the paper), race and ethnicity, age,
# gender, income, education, the four COVID risk and worry items, and the flu shot. The arms are fit
# separately (about 800 respondents each), so every coefficient differs by arm. Nothing is missing:
# the covariates are the deposit's imputed versions.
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

# Support: intention is 0 or 1 ----
bounds <- c(0, 1)
type <- "discrete"

# Ex ante effects ----
# An effect is a change in the probability of intending to vaccinate, in the same units as the
# published estimates (0.06 is six points). One effect moves every endorsement arm. The ex ante grid is positive throughout,
# although every endorsement lowers intention in the data (the published effects run from -3.2 to -10.9
# points): power to detect an effect depends on its size, not its sign, and the ex post models carry
# the signs, as in E-1. The weights go to model_set(), so the rounding that lands each effect on 0 and 1 holds
# the survey-weighted average effect at the hypothesized value.
ex_ante_grid <- tibble(effect = c(0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.04), slope = c(0, 0, 0, 0, 0, 0, 0.04))

cell_sets <- model_set(dat_model,
  outcomes = "Y", assignment = "Z", control = "control", covariates = model_covariates, weights = "weights",
  ex_ante_grid = ex_ante_grid, targets = set_names(rep(list("Y"), length(endorsers)), endorsers), scale = c(Y = 1),
  bounds = bounds, type = type, draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")

schedules <- map(cell_sets, \(s) select(s, unit, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot, matches("^Y_Z_")))
model_names <- names(schedules)
models <- model_table(ex_ante_grid) |> mutate(size = abs(effect)) |> select(design, family, rho, effect, slope, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
