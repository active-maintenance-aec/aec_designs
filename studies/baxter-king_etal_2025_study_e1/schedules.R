# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the vaccine-intention potential outcome in all 16 cells (8 arms by 2
# framings) from the paper's pre-treatment covariates: seven-point party ID (numeric, as in the
# paper), race and ethnicity, age, gender, income, education, and the four COVID risk and worry
# items and the flu shot. The cells are fit separately (about 930 respondents each), so every
# coefficient, party ID's included, differs by arm and framing. That freedom is where the
# heterogeneity of the ex post models comes from: party ID flips the sign of the Trump endorsement
# (-29 points among strong Democrats, +16 among strong Republicans), and the forest and copula
# models carry that pattern into the other cells. Nothing is missing: the covariates are the
# deposit's imputed versions.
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

# Support: intention is 0 or 1 ----
bounds <- c(0, 1)
type <- "discrete"

# Ex ante effects ----
# An effect is a change in the probability of intending to vaccinate, in the same units as the
# published estimates (0.06 is six points). One effect moves every endorser's two framing cells
# (both framings share it, so the framing contrast is zero); the control cell under the other
# framing keeps its control outcome, so no model builds in a framing effect. The ex ante grid is
# positive throughout, although the Trump endorsement lowers intention in the data: power to
# detect an effect depends on its size, not its sign, and the ex post models carry the signs. The
# weights go to model_set(), so the rounding that lands each effect on 0 and 1 holds the
# survey-weighted average effect (the pooled inquiries' estimand) at the hypothesized value.
ex_ante_grid <- tibble(effect = c(0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.04), slope = c(0, 0, 0, 0, 0, 0, 0.04))
endorser_cells <- str_c(rep(endorsers, each = 2), "_", rep(names(framings), 7))

cell_sets <- model_set(dat_model,
  outcomes = "Y", assignment = "cell", control = "control_personal", covariates = model_covariates, weights = "weights",
  ex_ante_grid = ex_ante_grid, targets = set_names(rep(list("Y"), length(endorser_cells)), endorser_cells), scale = c(Y = 1),
  bounds = bounds, type = type, draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")

schedules <- map(cell_sets, \(s) select(s, unit, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot, matches("^Y_cell_")))
model_names <- names(schedules)
models <- model_table(ex_ante_grid) |> mutate(size = abs(effect)) |> select(design, family, rho, effect, slope, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
