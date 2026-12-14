# Coppock and Green (2022), Study 4: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models fill in ----
# The correction was assigned to every respondent, but only a screened respondent (one whose
# government-size and education-spending answers conflict) was asked the correction question, so
# an unscreened respondent's two potential outcomes are the observed one: the models are built on
# the screened respondents only and the unscreened rows carry no effect. The screened respondents
# split by the government-size answer, and the two groups' effects have opposite signs (a
# respondent who prefers smaller government and more education spending should spend less once
# corrected, one who prefers larger government and less spending should spend more). The outcomes
# also sit in different places (small-government respondents spend less), so each sample by
# government-size group is its own model_set() and the four are stacked, with each cell's own
# covariates (those that vary within both arms of its responders). The ex ante effect is the
# correction's effect on the average of five spending items, on [-1, 1], signed toward consistency:
# minus the grid value for the small-government group and plus for the large-government group.
# The 24 replication respondents with no assignment are not in the data. Two original respondents
# in the screened sample have no outcome (item nonresponse); they stay in the sample with NA in
# every schedule column, held fixed across arms.
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.05, 0.1, 0.15, 0.2, 0.3), slope = 0),
  tibble(effect = 0.1, slope = 0.05)
)

cells <- dat |> filter(screened == 1) |> distinct(sample, gov) |> arrange(sample, gov)
cell_sets <- pmap(cells, \(sample, gov) {
  cell <- filter(dat, screened == 1, .data$sample == .env$sample, gov == .env$gov)
  answered <- filter(cell, !is.na(spend))
  cell_covariates <- covariates[map_lgl(covariates, \(v) all(tapply(answered[[v]], answered$Z, sd) > 0))]
  sign <- if_else(gov == "small", -1, 1)
  model_set(cell,
    outcomes = "spend", assignment = "Z", control = "control", covariates = cell_covariates,
    ex_ante_grid = mutate(ex_ante_grid, effect = sign * effect, slope = sign * slope),
    targets = list(correction = "spend"), scale = c(spend = 1), bounds = c(-1, 1), draw_within_bounds = TRUE)
})

# The ex ante names carry the grid's sign, which differs by group, so the small-government names are used throughout.
models <- model_table(ex_ante_grid)
model_names <- models$design
stopifnot(all(map_lgl(cell_sets, \(s) length(s) == length(model_names))))
unscreened <- dat |> filter(screened == 0) |> mutate(spend_Z_control = spend, spend_Z_correction = spend)

# One schedule per model: every respondent, the potential outcomes, and the unit-level effect ----
schedules <- map(seq_along(model_names), \(i) {
  screened_rows <- map(cell_sets, \(s) s[[i]]) |> list_rbind()
  bind_rows(screened_rows, unscreened) |>
    arrange(unit) |>
    mutate(tau = spend_Z_correction - spend_Z_control) |>
    select(unit, sample, screened, gov, spend, all_of(covariates), spend_Z_control, spend_Z_correction, tau)
}) |> set_names(model_names)
support <- attr(cell_sets[[1]], "support")
