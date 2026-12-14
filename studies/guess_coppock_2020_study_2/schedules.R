# Guess and Coppock (2020), Study 2: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Every model fills in the potential outcomes of both post-treatment outcomes, in all seven arms,
# from the paper's covariates: the two pre-treatment outcomes (the pre-treatment items correlate
# 0.77 with the post-treatment amount and 0.75 with the post-treatment favor item), age band, sex,
# education, ideology, and party. Ideology and party enter as dummies. The arms are fit separately,
# about 160 respondents each (the placebo 93), so the fits have a dozen covariates. The amount is
# continuous within 0 to 25 dollars with 45 respondents at the floor, so it is two-part with a mass
# point at 0; the favor item is an integer from 1 to 7, so a copula draw takes a uniform inside the
# unit's own category interval.
dummies <-
  dat |>
  select(ideology, partyid) |>
  model.matrix(~ ., data = _) |>
  as_tibble() |>
  select(-1) |>
  rename_with(\(x) str_replace_all(x, "[^A-Za-z0-9]", "_"))
dat_model <- bind_cols(dat, dummies)
model_covariates <- c("favor_T1_recode", "amount_T1", "age", "male", "education", names(dummies))
# The ordered-logit fit starts from the covariates as given, and the strong pre-treatment items can
# make its start values non-finite on the raw scales; the covariates enter the fits as standardized
# copies (`m_*`), and the schedules keep the raw columns.
dat_model <- mutate(dat_model, across(all_of(model_covariates), \(x) as.numeric(scale(x)), .names = "m_{.col}"))
model_covariates <- str_c("m_", model_covariates)
outcomes <- c("amount_T2", "favor_T2_recode")
model_covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(dat_model[[v]], dat_model$Z, sd) > 0))]

# Support: the amount lies in 0 to 25 with a pile at 0; the favor item is an integer from 1 to 7 ----
bounds <- list(amount_T2 = c(0, 25), favor_T2_recode = c(1, 7))
type <- list(amount_T2 = "two_part", favor_T2_recode = "discrete")
mass_point <- list(amount_T2 = 0, favor_T2_recode = 0)

# Ex ante effects ----
# The two arms that carry information move in opposite directions (both pro videos up, both con
# videos down), and the four pro-and-con arms and the placebo carry none, so each is held at the
# placebo's outcome. The grid's `arm` column names the arm each row moves, one call holding both
# halves: a positive effect of the pro-pro arm and a negative effect of the con-con arm. An effect of
# 1 is one placebo standard deviation of the outcome (2.77 dollars on the amount, 1.64 points on the
# favor item); the average effect holds within each of the three groups. A zero effect is shared.
effect_unit <- c(amount_T2 = sd(dat$amount_T2[dat$Z == "Placebo"]), favor_T2_recode = sd(dat$favor_T2_recode[dat$Z == "Placebo"]))
ex_ante_grid <- bind_rows(
  tibble(effect = 0, slope = 0, arm = NA_character_),
  tibble(effect = c(0.1, 0.2, 0.3), slope = 0, arm = "ProYoung_ProOld"),
  tibble(effect = c(-0.1, -0.2, -0.3), slope = 0, arm = "ConYoung_ConOld")
)

cell_sets <- model_set(dat_model,
  outcomes = outcomes, assignment = "Z", control = "Placebo", covariates = model_covariates,
  ex_ante_grid = ex_ante_grid, targets = list(ProYoung_ProOld = outcomes, ConYoung_ConOld = outcomes), scale = effect_unit,
  bounds = bounds, type = type, discrete = "multinomial", draw_within_bounds = TRUE, cells = "group", mass_point = mass_point)
support <- attr(cell_sets, "support")

# Ex ante effects that keep each arm's own spread ----
# The grid above starts every arm from the placebo's control column (a fit plus a residual of the
# placebo's size), so every arm inherits the placebo's spread. The arms differ in spread (the amount's
# standard deviation runs from 2.64 to 4.28 dollars across arms, 2.77 in the placebo), and the
# unadjusted contrasts of the real data are noisier than that family implies. A second family, built
# last so no earlier model moves, starts each information arm from its own rho = 0 copula draw and
# moves only its mean (`ex_ante_from = "own"`), so the treated outcomes enter it, a zero average
# effect is not a zero effect for every unit, and each arm keeps the spread the data show. Only the
# two arms that carry information are moved, so the comparison arms are the four pro-and-con arms
# and the placebo as in the first family.
own_grid <- bind_rows(
  tibble(effect = c(0.1, 0.2, 0.3), slope = 0, arm = "ProYoung_ProOld"),
  tibble(effect = c(-0.1, -0.2, -0.3), slope = 0, arm = "ConYoung_ConOld")
)
own_sets <- model_set(dat_model,
  outcomes = outcomes, assignment = "Z", control = "Placebo", covariates = model_covariates,
  ex_ante_grid = own_grid, targets = list(ProYoung_ProOld = outcomes, ConYoung_ConOld = outcomes), scale = effect_unit,
  bounds = bounds, type = type, discrete = "multinomial", draw_within_bounds = TRUE, cells = "group", mass_point = mass_point,
  ex_ante_from = "own")
own_sets <- own_sets[str_starts(names(own_sets), "Ex ante")]
names(own_sets) <- str_replace(names(own_sets), "^Ex ante", "Ex ante, own spread")
cell_sets <- c(cell_sets, own_sets)

schedules <- map(cell_sets, \(s) select(s, unit, anon_id, group, all_of(covariates_published), matches("^(amount_T2|favor_T2_recode)_Z_")))
model_names <- names(schedules)
models <-
  bind_rows(
    model_table(ex_ante_grid),
    model_table(own_grid) |> filter(family == "Ex ante") |> mutate(design = str_replace(design, "^Ex ante", "Ex ante, own spread"), family = "Ex ante, own spread")
  ) |>
  mutate(size = abs(effect)) |>
  select(design, family, rho, effect, slope, arm, size)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
