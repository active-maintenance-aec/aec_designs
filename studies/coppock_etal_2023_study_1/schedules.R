# Coppock, Gross, Porter, Thorson, and Wood (2023), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# One model set over the 52,887 respondent-topic rows stacked, not 24 model sets: the arms are fit
# separately (so each arm has its own experiment intercepts, and every experiment has its own effect
# of misinformation and of the correction), with the respondent covariates shared across experiments.
# The covariates are the paper's thirteen (race as indicators) plus 23 experiment indicators, plus the
# respondent's party (7-point, centred) times the claim's congeniality (+1 for a claim congenial to
# Republicans, -1 for Democrats), because the paper's central finding is that effects differ by party
# on congenial claims. Party is missing for 159 rows and interest for 6: the models fill the sample
# mean and add a missingness flag, while the estimators keep the raw columns and drop those rows, as
# the paper's regressions do. Non-response on the outcome (12 to 50 percent by panel) is held fixed
# across arms: NA in every potential-outcome column.
dummies <-
  dat |>
    mutate(race = factor(lucid_race), experiment_f = factor(experiment)) |>
    model.matrix(~ race + experiment_f, data = _) |>
    as_tibble() |>
    select(-1) |>
    rename_with(\(x) str_replace_all(x, "[^A-Za-z0-9]", "_"))
dat_model <-
  dat |>
  mutate(
    pid_missing = as.numeric(is.na(lucid_pid_7n)),
    interest_missing = as.numeric(is.na(political_interest_pre)),
    pid_filled = if_else(is.na(lucid_pid_7n), mean(lucid_pid_7n, na.rm = TRUE), lucid_pid_7n),
    interest_filled = if_else(is.na(political_interest_pre), mean(political_interest_pre, na.rm = TRUE), political_interest_pre),
    pid_by_claim = (pid_filled - 4) * republican_claim
  ) |>
  bind_cols(dummies)
model_covariates <- c(
  "pid_filled", "pid_missing", "pid_by_claim", "lucid_age", "lucid_hhin", "political_knowledge_pre", "interest_filled", "interest_missing",
  "cognitive_reflection_pre", "need_for_cognition_pre", "extraversion_pre", "agreeableness_pre", "conscientiousness_pre",
  "emotional_stability_pre", "openness_to_experience_pre", names(dummies)
)
answered <- filter(dat_model, !is.na(Y))
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(answered[[v]], answered$Z, sd) > 0))]

# Support: belief certainty lies in [0, 100] with piles at both ends ----
# 17 percent of answers are exactly 0 and 5 percent exactly 100 (the middle is spread over the scale,
# and 37 percent of answers are not whole numbers), so the outcome is three-part: a mass at 0, a mass at
# 100, and a continuous part between them.
bounds <- c(0, 100)

# Ex ante effects ----
# An effect of 1 is one point on the 100-point scale. The arms push in opposite directions relative
# to control (misinformation raises belief certainty, misinformation plus the fact-check lowers it),
# and the paper's two contrasts are misinformation against control and the fact-check against
# misinformation, so each row moves one arm: misinformation up by 2, 4, or 6 points with the fact-check
# arm at control, or the fact-check arm down by 4, 8, or 12 points with misinformation at control. In
# the second family the correction effect (fact-check minus misinformation) is the fact-check arm's
# effect. The paper's pooled estimates are about 4 points (misinformation) and -10 points (correction).
# Every experiment gets the same effect.
ex_ante_grid <- bind_rows(
  tibble(effect = 0, slope = 0, arm = NA_character_),
  tibble(effect = c(2, 4, 6), slope = 0, arm = "misinformation"),
  tibble(effect = c(-4, -8, -12), slope = 0, arm = "factcheck")
)

cell_sets <- model_set(dat_model,
  outcomes = "Y", assignment = "Z", control = "control", covariates = model_covariates,
  ex_ante_grid = ex_ante_grid, targets = list(misinformation = "Y", factcheck = "Y"), scale = c(Y = 1),
  bounds = bounds, type = "two_part", draw_within_bounds = TRUE, mass_point = list(Y = c(0, 100)))
support <- attr(cell_sets, "support")

schedules <- map(cell_sets, \(s) select(s, unit, respondent, experiment, panel, republican_claim, p_control, p_misinformation, all_of(covariates_published), matches("^Y_Z_")))
model_names <- names(schedules)
models <-
  model_table(ex_ante_grid) |>
  mutate(size = abs(effect)) |>
  select(design, family, rho, effect, slope, arm, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
