# Coppock (2019), Studies 10 and 11: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models condition on ----
# One schedule covers all three samples (6,705 respondents), eight cells (expert 0 or 1 by four
# valence conditions) and one binary outcome (Y_Hiscox, 1 = favorable to free trade). The deposit
# has no pre-treatment covariate, so each cell is fit on the sample (two dummies; MTurk is the
# reference) and the log of the survey weight (zero in MTurk, which is unweighted). The cells are
# fit separately, so the copula and forest models let every cell's mean, and so every effect,
# differ by sample: they are the models in which effects differ by sample. The constant-effect
# model at the observed difference in means and the ex ante "same" family are the models in which
# they do not; the sample-specific constant model and the ex ante "differs" family put sample
# differences in by hand. The 39 GfK respondents with no answer are held fixed across cells (NA in
# every schedule column).
dat_model <- dat
model_covariates <- c("sample_gfk", "sample_original", "log_weight")
outcomes <- "Y_Hiscox"
treated_cells <- setdiff(cells, "control")
answered <- filter(dat_model, !is.na(Y_Hiscox))
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(answered[[v]], answered$Z, sd) > 0))]
values <- map(set_names(cells), \(z) c(0, 1))

# Unit-level contrasts, in the paper's standardized units ----
# The four effects the paper reports per sample, each averaging the other factor's levels with
# equal weight: expert (over the four valence conditions), and each valence condition against
# control (over the two expert levels). Y_Hiscox_s = k * Y_Hiscox, so a contrast of the binary
# potential outcomes times k is the contrast on the paper's scale.
add_contrasts <- function(s) {
  s |>
    mutate(
      tau_expert = k * (Y_Hiscox_Z_expert + Y_Hiscox_Z_expert_positive + Y_Hiscox_Z_expert_negative + Y_Hiscox_Z_expert_both -
        Y_Hiscox_Z_control - Y_Hiscox_Z_positive - Y_Hiscox_Z_negative - Y_Hiscox_Z_both) / 4,
      tau_positive = k * (Y_Hiscox_Z_positive - Y_Hiscox_Z_control + Y_Hiscox_Z_expert_positive - Y_Hiscox_Z_expert) / 2,
      tau_negative = k * (Y_Hiscox_Z_negative - Y_Hiscox_Z_control + Y_Hiscox_Z_expert_negative - Y_Hiscox_Z_expert) / 2,
      tau_both = k * (Y_Hiscox_Z_both - Y_Hiscox_Z_control + Y_Hiscox_Z_expert_both - Y_Hiscox_Z_expert) / 2
    )
}

# Study-specific model: a constant effect in each sample at that sample's observed difference ----
# Every cell's effect is its weighted difference in means against control within the sample, so the
# effects differ by sample and nothing differs across units within a sample.
constant_by_sample <- function() {
  map(levels(dat_model$sample), \(s) {
    d <- filter(dat_model, sample == s)
    answered_s <- filter(d, !is.na(Y_Hiscox))
    cell_means <- map_dbl(set_names(cells), \(z) weighted.mean(answered_s$Y_Hiscox[answered_s$Z == z], answered_s$w[answered_s$Z == z]))
    on_answered(d, "Y_Hiscox", \(a) impute_constant(a, outcome = "Y_Hiscox", assignment = "Z", control = "control",
      effects = (cell_means - cell_means[["control"]])[treated_cells], values = values, bounds = c(0, 1)))
  }) |>
    list_rbind() |>
    arrange(unit)
}

# Ex ante and ex post models, from the standard builder ----
# model_set() takes one signed effect per grid row, and the factorial's cells need an effect for
# each, so its ex ante grid holds only the zero row (discarded below) and the ex ante family is
# built after it, from the rho = 0 copula's control outcome (as model_set() does), with one effect
# per cell and per sample.
cell_sets <- model_set(dat_model,
  outcomes = outcomes, assignment = "Z", control = "control", covariates = model_covariates, weights = "w",
  ex_ante_grid = tibble(effect = 0, slope = 0), targets = map(set_names(treated_cells), \(z) outcomes), scale = c(Y_Hiscox = 1),
  bounds = c(0, 1), type = "discrete", draw_within_bounds = TRUE, cells = "sample",
  extra = list("Constant, sample-specific DIM" = constant_by_sample))
support <- attr(cell_sets, "support")
fixed_models <- c("Sharp null", "Constant, observed DIM", "Copula OLS, rho = 0", "Copula OLS, rho = 1", "Forest, rho = 0", "Forest, rho = 1",
  "Constant, sample-specific DIM")

# Ex ante family ----
# The effect of a cell is the sum of an expert effect (the four expert cells) and a valence effect
# (positive, negative, or both against control), in the paper's standardized units. Three
# patterns of effects, each at three sizes: "expert" (only the expert factor moves the outcome),
# "valence" (negative and both valence conditions lower it by the size, positive does nothing),
# and "both factors" (expert raises it by the size, and positive, negative, and both lower it by
# half the size, the size, and the size). Each pattern is crossed with whether effects are the
# same in the three samples or differ: "differs" gives GfK and the original half of MTurk's effect.
# The estimand of every sample's ATE lands on the hypothesis (shift_arms() solves the shift within
# the sample), so the difference between samples is 0 under "same" and minus half the MTurk
# effect under "differs".
ex_ante_grid <-
  expand_grid(pattern = c("same", "differs"), arm = c("expert", "valence", "both factors"), effect = c(0.1, 0.2, 0.3)) |>
  mutate(slope = 0)

cell_effects <- function(arm, size) {
  expert <- if_else(arm %in% c("expert", "both factors"), size, 0)
  valence <- switch(arm, expert = c(0, 0, 0), valence = c(0, -size, -size), "both factors" = c(-size / 2, -size, -size))
  c(valence, expert + c(0, valence)) |> set_names(treated_cells)
}

ex_ante_schedule <- function(arm, size, pattern) {
  factor_by_sample <- c(mt = 1, gfk = if_else(pattern == "same", 1, 0.5), original = if_else(pattern == "same", 1, 0.5))
  map(levels(dat_model$sample), \(s) {
    d <- filter(cell_sets[["Copula OLS, rho = 0"]], sample == s)
    on_answered(d, "Y_Hiscox", \(a) shift_arms(a, outcome = "Y_Hiscox", assignment = "Z", control = "control",
      effects = cell_effects(arm, size) * factor_by_sample[[s]] / k, values = values, bounds = c(0, 1), weights = "w"))
  }) |>
    list_rbind() |>
    arrange(unit)
}

ex_ante_schedules <-
  pmap(ex_ante_grid, \(pattern, arm, effect, slope) ex_ante_schedule(arm, effect, pattern)) |>
  set_names(str_glue("Ex ante, {ex_ante_grid$arm}, {ex_ante_grid$pattern}, effect = {ex_ante_grid$effect}"))

# One schedule per model, trimmed to the columns the design reads ----
schedules <-
  c(cell_sets[fixed_models], ex_ante_schedules) |>
  map(\(s) add_contrasts(s) |> select(unit, sample, w, expert, valence, Y_Hiscox, matches("^Y_Hiscox_Z_"), starts_with("tau_")))
models <-
  bind_rows(
    tibble(design = fixed_models, family = c("Sharp null", "Constant", "Copula OLS", "Copula OLS", "Forest", "Forest", "Constant"),
      rho = c(NA, NA, 0, 1, 0, 1, NA)),
    ex_ante_grid |> mutate(design = names(ex_ante_schedules), family = "Ex ante", rho = 0)
  ) |>
  mutate(size = abs(effect), differs = pattern == "differs") |>
  select(design, family, rho, effect, slope, arm, pattern, differs, size)
stopifnot(setequal(names(schedules), models$design))
schedules <- schedules[models$design]
