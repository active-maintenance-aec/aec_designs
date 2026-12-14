# Coppock, Ekins, and Kirby (2018), MTurk op-ed panel: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What the models condition on ----
# Each sample is fit on its own: the MTurk subjects with their six arms and 15 outcomes (five
# issues at three waves), the elite subjects with their five arms and eight outcomes (four issues at
# two waves). A model fills in every outcome under every arm of its sample from demographics and
# party, so the outcomes are tied across waves and issues only through those covariates, never
# through a subject's earlier answers: the wave 1 scale is itself post-treatment, so it is no
# covariate for the later waves. An outcome that a subject did not give (the 573 MTurk subjects who
# skipped wave 2, the 1,120 who skipped wave 3, and the 823 elite subjects who skipped wave 2) is NA
# in every column of that outcome, so each wave's inquiry is the effect among that wave's
# responders, held fixed across arms. The climate outcomes and the third wave do not exist for the
# elite sample, so those columns are NA for every elite row.
mturk <- filter(dat, sample == "mturk")
elite <- filter(dat, sample == "elite")
outcomes_mturk <- outcome_names
outcomes_elite <- str_c("scale_", rep(setdiff(issues, "climate"), each = 2), "_w", rep(1:2, times = 4))

# A covariate must vary within every arm among the subjects who gave each outcome ----
varies_in_every_arm <- function(d, outcomes) {
  keep <- map_lgl(covariates, \(v) all(map_lgl(outcomes, \(y) {
    answered <- d[!is.na(d[[y]]), ]
    all(tapply(answered[[v]], droplevels(answered$Z), sd) > 0)
  })))
  covariates[keep]
}
covariates_mturk <- varies_in_every_arm(mturk, outcomes_mturk)
covariates_elite <- varies_in_every_arm(elite, outcomes_elite)

# Support: every scale stays inside the range observed for its issue in either sample, at any wave ----
bounds_mturk <- map(set_names(outcomes_mturk), \(y) range(unlist(dat[str_c(str_remove(y, "_w[123]$"), "_w", 1:3)]), na.rm = TRUE))
bounds_elite <- bounds_mturk[outcomes_elite]

# Ex ante effects ----
# An effect of 1 is one wave 1 standard deviation of the control group (about 1, since the scales are
# standardized on it). Each op-ed moves only its own issue, at every wave the subject was asked. The
# effect decays with the observed persistence: the ratio of the summed on-target effects at wave k
# to those at wave 1 (the observed difference in means, each issue against its op-ed's arm). So an
# ex ante effect of 0.3 at wave 1 is about 0.16 at wave 2 and 0.14 at wave 3 for the MTurk
# sample. The grid's `effect` is the wave 1 effect.
on_target <- function(d, wave) {
  sum(map_dbl(issues, \(i) {
    y <- str_c("scale_", i, "_w", wave)
    if (!y %in% names(d) || all(is.na(d[[y]]))) return(0)
    mean(d[[y]][d$Z == arm_of[[i]]], na.rm = TRUE) - mean(d[[y]][d$Z == "control"], na.rm = TRUE)
  }))
}
persistence_mturk <- c(w1 = 1, w2 = on_target(mturk, 2) / on_target(mturk, 1), w3 = on_target(mturk, 3) / on_target(mturk, 1))
persistence_elite <- c(w1 = 1, w2 = on_target(elite, 2) / on_target(elite, 1))
effect_unit_mturk <- map_dbl(set_names(outcomes_mturk), \(y) sd(mturk[[str_replace(y, "_w[123]$", "_w1")]][mturk$Z == "control"]) * persistence_mturk[[str_extract(y, "w[123]$")]])
effect_unit_elite <- map_dbl(set_names(outcomes_elite), \(y) sd(elite[[str_replace(y, "_w[123]$", "_w1")]][elite$Z == "control"]) * persistence_elite[[str_extract(y, "w[123]$")]])

ex_ante_grid <- tibble(effect = c(0, 0.1, 0.2, 0.3, 0.5), slope = 0)

targets_for <- function(treated) map(set_names(treated), \(arm) str_c("scale_", names(arm_of)[arm_of == arm], "_w", 1:3))
targets_mturk <- map(targets_for(setdiff(arms, "control")), \(x) intersect(x, outcomes_mturk))
targets_elite <- map(targets_for(setdiff(arms, c("control", "climate"))), \(x) intersect(x, outcomes_elite))

sets_mturk <- model_set(mturk, outcomes = outcomes_mturk, assignment = "Z", control = "control", covariates = covariates_mturk,
  ex_ante_grid = ex_ante_grid, targets = targets_mturk, scale = effect_unit_mturk, bounds = bounds_mturk, draw_within_bounds = TRUE)
sets_elite <- model_set(mutate(elite, Z = droplevels(Z)), outcomes = outcomes_elite, assignment = "Z", control = "control", covariates = covariates_elite,
  ex_ante_grid = ex_ante_grid, targets = targets_elite, scale = effect_unit_elite, bounds = bounds_elite, draw_within_bounds = TRUE)
stopifnot(identical(names(sets_mturk), names(sets_elite)))
support <- attr(sets_mturk, "support")

# One schedule per model: the two samples stacked, an arm or outcome a sample lacks NA ----
po_columns <- \(s) matches("^scale_.*_Z_(control|amtrak|climate|paul|veterans|wallstreet)$")
schedules <- map2(sets_mturk, sets_elite, \(m, e) {
  bind_rows(select(m, unit, sample, panel, all_of(covariates), po_columns()), select(e, unit, sample, panel, all_of(covariates), po_columns()))
})
model_names <- names(schedules)
models <-
  model_table(ex_ante_grid) |>
  select(design, family, rho, effect, slope)
stopifnot(setequal(model_names, models$design))
schedules <- schedules[models$design]
