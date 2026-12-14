# Coppock, Hill, and Vavreck (2020), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the same seed.

set.seed(343)

# What the models condition on ----
# Each week is a separate experiment on a fresh sample, with its own arms (the advertisements differ every
# week), so the model set is built one week at a time: every model fills in the potential outcomes of that
# week's respondents from that week's arms, and the weekly schedules are stacked. Within a week the models
# condition on the paper's covariates (seven-point party identification, ideology, sex) and on battleground
# state; the arms are fit separately, so each advertisement carries its own covariate slopes. The two signed
# outcomes of a week (T1 and T2) are filled in separately; Nonresponse (2 to 5 percent in most weeks) is held
# fixed across arms: a respondent who skipped the favorability item of a candidate has NA in every column of
# that outcome. The "Two Ads" arm is a condition like the others, so its potential outcomes are filled in,
# but no estimator and no inquiry reads them.
model_covariates <- c("pid_7_pre", "ideo5_pre", "female_pre", "battleground")

# Two advertisements that target the same candidate share one favorability item ----
# T1 and T2 are then the same question, signed by each advertisement's valence, so a respondent's T2 under
# any arm must equal the T1 under that arm times the ratio of the signs. model_set() fills T1 and T2 in
# independently, so each week with a shared candidate is made consistent afterwards: an advertisement's own
# arm takes its own outcome's column (the arm whose effect the model moves), every other arm takes the first
# slot's column. March 14 has three advertisements for one candidate, so its third outcome is a copy.
make_consistent <- function(schedule, slots) {
  if (nrow(slots) < 2 || slots$candidate[1] != slots$candidate[2]) return(schedule)
  ratio <- slots$sign[2] / slots$sign[1]
  arms <- c("Control", "A1", "A2", "A3", "Two")
  arms <- arms[str_c("T1_arm_", arms) %in% names(schedule)]
  schedule[["T1_arm_A2"]] <- schedule[["T2_arm_A2"]] / ratio
  for (arm in setdiff(arms, "A2")) schedule[[str_c("T2_arm_", arm)]] <- ratio * schedule[[str_c("T1_arm_", arm)]]
  schedule
}

# Ex ante effects ----
# An effect is in scale points of the signed outcome, so a positive effect always means the advertisement
# moved its target candidate's favorability in the direction it was meant to. Every campaign advertisement
# gets the same effect, on its own target only. The paper's pooled estimate is 0.05, its largest weekly
# estimates are 0.4 to 0.5.
ex_ante_grid <- tibble(effect = c(0, 0.05, 0.1, 0.2), slope = 0)

weekly_sets <- map(sort(unique(dat$date)), \(week) {
  d <-
    dat |>
    filter(date == week) |>
    mutate(arm = droplevels(arm))
  slots <- filter(experiments, date == week)
  covariates <- model_covariates[map_lgl(model_covariates, \(v) all(tapply(d[[v]], d$arm, sd) > 0))]
  bounds <- map(c(T1 = slots$sign[1], T2 = slots$sign[2]), \(s) if (s == 1) c(1, 5) else c(-5, -1))
  targets <- list(A1 = "T1", A2 = "T2", A3 = "T1")[levels(d$arm)]
  sets <- model_set(d, outcomes = c("T1", "T2"), assignment = "arm", control = "Control", covariates = covariates, weights = "weights",
    ex_ante_grid = ex_ante_grid, targets = targets[!map_lgl(targets, is.null)], scale = c(T1 = 1, T2 = 1), bounds = bounds,
    type = "discrete", draw_within_bounds = TRUE)
  map(sets, \(s) {
    s <- make_consistent(s, slots)
    if (week == min(dat$date)) for (arm in c("Control", "A1", "A2", "A3")) s[[str_c("T3_arm_", arm)]] <- s[[str_c("T1_arm_", arm)]]
    s
  })
})

potential_outcome_columns <- str_c(rep(c("T1", "T2", "T3"), each = 5), "_arm_", rep(c("Control", "A1", "A2", "A3", "Two"), times = 3))
models <-
  model_table(ex_ante_grid) |>
  mutate(size = effect) |>
  select(design, family, rho, effect, size)
schedules <-
  map(set_names(models$design), \(m) {
    map(weekly_sets, \(sets) select(sets[[m]], unit, date, weights, all_of(model_covariates), T1, T2, T3, matches("^T[123]_arm_"))) |>
      list_rbind() |>
      (\(s) { s[setdiff(potential_outcome_columns, names(s))] <- NA_real_; s })() |>
      select(unit, date, weights, all_of(model_covariates), T1, T2, T3, all_of(potential_outcome_columns))
  })
stopifnot(all(map_lgl(schedules, \(s) identical(s$unit, dat$unit))))

# Heterogeneous effects: a known between-experiment SD near the paper's estimate ----
# The ex ante models give every advertisement the same effect, and the ex post models treat each week's noisy
# observed effect as true, so neither has a true between-experiment SD near the paper's DL estimate of 0.07.
# This model gives each of the 59 advertisements its own effect, drawn once and rescaled so the 59 have mean
# 0.05 and SD 0.07 exactly, then shifts each advertisement's arm by its effect from the week's zero-effect ex ante
# schedule (control outcomes from the rho = 0 copula), with the same rounding onto the scale as the ex ante models.
# The draws run under their own seed, so every schedule above, and every simulation after this file, is
# unchanged by this model's existence.
heterogeneous_mean <- 0.05
heterogeneous_sd <- 0.07
heterogeneous_name <- "Heterogeneous, mean = 0.05, SD = 0.07"
heterogeneous <- withr::with_seed(3434, {
  z <- rnorm(nrow(experiments))
  ad_effects <- experiments |> mutate(effect = heterogeneous_mean + heterogeneous_sd * (z - mean(z)) / sd(z))
  map2(sort(unique(dat$date)), weekly_sets, \(week, sets) {
    s <- sets[["Ex ante, effect = 0, slope = 0"]]
    slots <- filter(ad_effects, date == week)
    arms <- intersect(c("A1", "A2", "A3"), levels(droplevels(dat$arm[dat$date == week])))
    for (y in c("T1", "T2")) {
      target_arms <- slots$arm[slots$arm %in% arms & c(A1 = "T1", A2 = "T2", A3 = "T1")[slots$arm] == y]
      effects <- set_names(if_else(arms %in% target_arms, slots$effect[match(arms, slots$arm)], 0), arms)
      treated <- c(arms, if ("Two" %in% levels(droplevels(dat$arm[dat$date == week]))) "Two")
      effects <- c(effects, Two = 0)[treated]
      s <- on_answered(s, y, \(d) shift_arms(d, outcome = y, assignment = "arm", control = "Control", effects = effects,
        values = sort(unique(d[[y]])), weights = "weights"))
    }
    s <- make_consistent(s, slots)
    if (week == min(dat$date)) for (arm in c("Control", "A1", "A2", "A3")) s[[str_c("T3_arm_", arm)]] <- s[[str_c("T1_arm_", arm)]]
    select(s, unit, date, weights, all_of(model_covariates), T1, T2, T3, matches("^T[123]_arm_"))
  }) |>
    list_rbind() |>
    (\(s) { s[setdiff(potential_outcome_columns, names(s))] <- NA_real_; s })() |>
    select(unit, date, weights, all_of(model_covariates), T1, T2, T3, all_of(potential_outcome_columns))
})
stopifnot(identical(heterogeneous$unit, dat$unit))
schedules[[heterogeneous_name]] <- heterogeneous
models <- bind_rows(models, tibble(design = heterogeneous_name, family = "Heterogeneous", rho = 0, effect = heterogeneous_mean, size = heterogeneous_mean))
