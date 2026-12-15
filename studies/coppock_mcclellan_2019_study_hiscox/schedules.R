# Coppock and McClellan (2019), the Hiscox free-trade experiment: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models condition on ----
# One schedule covers the 1,811 respondents who answered, eight cells (expert 0 or 1 by four valence
# conditions), and one binary outcome (Y_Hiscox, 1 = favorable to free trade). Every model conditions on
# the five demographics joined from the Kam and Simas file (data.R). The outcome is binary, so every
# model draws 0 or 1: the copula and forest draws from a probit or a probability forest, the constant
# and ex ante shifts by rounding onto 0 and 1 at random with the rounding balanced so each cell's
# average effect lands on the hypothesis. The deposit's other samples are not units in the model.
covariates <- c("female_imp", "age01_imp", "education01_7_imp", "income01_imp", "ideology01_imp")
outcomes <- "Y_Hiscox"
treated_cells <- setdiff(cells, "control")
values <- map(set_names(cells), \(z) c(0, 1))

# Unit-level contrasts, in probability points ----
# The four effects the paper's additive regression reports, each averaging the other factor's levels with
# equal weight: expert (over the four valence conditions), and each valence condition against control
# (over the two expert levels).
add_contrasts <- function(s) {
  s |>
    mutate(
      tau_expert = (Y_Hiscox_Z_expert + Y_Hiscox_Z_expert_positive + Y_Hiscox_Z_expert_negative + Y_Hiscox_Z_expert_both -
        Y_Hiscox_Z_control - Y_Hiscox_Z_positive - Y_Hiscox_Z_negative - Y_Hiscox_Z_both) / 4,
      tau_positive = (Y_Hiscox_Z_positive - Y_Hiscox_Z_control + Y_Hiscox_Z_expert_positive - Y_Hiscox_Z_expert) / 2,
      tau_negative = (Y_Hiscox_Z_negative - Y_Hiscox_Z_control + Y_Hiscox_Z_expert_negative - Y_Hiscox_Z_expert) / 2,
      tau_both = (Y_Hiscox_Z_both - Y_Hiscox_Z_control + Y_Hiscox_Z_expert_both - Y_Hiscox_Z_expert) / 2
    )
}

# Ex post models, from the standard builder ----
# model_set() takes one signed effect per grid row, and the factorial's cells need an effect for each, so
# its ex ante grid holds only the zero row (discarded below) and the ex ante family is built after it,
# from the rho = 0 copula's control outcome (as model_set() does), with one effect per cell.
cell_sets <- model_set(dat,
  outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = tibble(effect = 0, slope = 0), targets = map(set_names(treated_cells), \(z) outcomes), scale = c(Y_Hiscox = 1),
  bounds = c(0, 1), type = "discrete", draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")
fixed_models <- c("Sharp null", "Constant, observed DIM", "Copula OLS, rho = 0", "Copula OLS, rho = 1", "Forest, rho = 0", "Forest, rho = 1")

# Ex ante family ----
# The effect of a cell is the sum of an expert effect (the four expert cells) and a valence effect
# (positive, negative, or both against control), in probability points. Three patterns, each at three
# sizes: "expert" (only the expert factor moves the outcome), "valence" (negative and both valence
# conditions lower it by the size, positive does nothing), and "both factors" (expert raises it by the
# size, and positive, negative, and both lower it by half the size, the size, and the size). The paper's
# own effects are small on the positive frame and large on the others, so the grid is 0.05, 0.1, and 0.15.
ex_ante_grid <-
  expand_grid(arm = c("expert", "valence", "both factors"), effect = c(0.05, 0.1, 0.15)) |>
  mutate(slope = 0)

cell_effects <- function(arm, size) {
  expert <- if_else(arm %in% c("expert", "both factors"), size, 0)
  valence <- switch(arm, expert = c(0, 0, 0), valence = c(0, -size, -size), "both factors" = c(-size / 2, -size, -size))
  c(valence, expert + c(0, valence)) |> set_names(treated_cells)
}

ex_ante_schedule <- function(effects) {
  on_answered(cell_sets[["Copula OLS, rho = 0"]], "Y_Hiscox", \(a) shift_arms(a, outcome = "Y_Hiscox", assignment = "Z", control = "control",
    effects = effects, values = values, bounds = c(0, 1)))
}

ex_ante_schedules <-
  map2(ex_ante_grid$arm, ex_ante_grid$effect, \(arm, size) ex_ante_schedule(cell_effects(arm, size))) |>
  set_names(str_glue("Ex ante, {ex_ante_grid$arm}, effect = {ex_ante_grid$effect}"))

# The original study's published effects as an ex ante model ----
# The additive regression's four coefficients in the original sample (Table 7 of the maintained
# reproduction; the effects the paper compares Lucid with), as cell effects. Under this model the
# Lucid effects equal the original's, so each difference from the original's is zero.
original_effects <- c(expert = 0.11069597037632561, positive = -0.058681937032171255, negative = -0.1299081202910553, both = -0.18060028099277992)
original_cells <- c(
  original_effects[c("positive", "negative", "both")],
  original_effects[["expert"]] + c(0, original_effects[c("positive", "negative", "both")])
) |> set_names(treated_cells)
original_schedule <- list("Ex ante, original effects" = ex_ante_schedule(original_cells))

# One schedule per model, trimmed to the columns the design reads ----
schedules <-
  c(cell_sets[fixed_models], ex_ante_schedules, original_schedule) |>
  map(\(s) add_contrasts(s) |> select(unit, all_of(covariates), expert, valence, Y_Hiscox, matches("^Y_Hiscox_Z_"), starts_with("tau_")))
models <-
  bind_rows(
    tibble(design = fixed_models, family = c("Sharp null", "Constant", "Copula OLS", "Copula OLS", "Forest", "Forest"), rho = c(NA, NA, 0, 1, 0, 1)),
    ex_ante_grid |> mutate(design = names(ex_ante_schedules), family = "Ex ante", rho = 0),
    tibble(design = "Ex ante, original effects", family = "Ex ante, original effects", rho = 0, arm = "original", effect = NA_real_, slope = 0)
  ) |>
  mutate(size = abs(effect)) |>
  select(design, family, rho, effect, slope, arm, size)
stopifnot(setequal(names(schedules), models$design))
schedules <- schedules[models$design]
