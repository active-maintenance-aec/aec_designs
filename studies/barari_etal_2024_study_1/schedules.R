# Barari, Coppock, Graham, and Padgett (2024), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Model set ----
# The format effect differs sharply by topic and by primary party (a 70-point gap for
# Democrats on the documents, near zero for Independents on the vote), and the two
# formats' outcomes have different shapes (discrete -1, 0, 1 against a mostly-zero
# difference), so one pooled fit would smear the groups together. Each topic by primary
# party cell is therefore its own model_set(), and the cells are stacked. A cell holds every
# respondent in the party; model_set() fits and draws on those who answered the topic and
# leaves NA for the rest. Topics stay separate cells because each keeps the covariates that
# vary within both arms of its responders, and because the draws, made cell by cell, are part
# of the saved schedules.
# Nonresponse is differential (the counterfactual format asks two questions and loses more
# respondents), but it is held fixed across arms: the responders are the population. Ex ante
# effects are the change format minus the counterfactual format on the [-1, 1] scale. The two
# formats measure the effect differently: the counterfactual format's answers sit near 0 (SD
# about 0.15) and the change format's spread across -1, 0, and 1 (SD about 0.77). Adding the
# effect to the counterfactual column would give change-format answers nine in ten at 0 (SD
# about 0.3) and power about twice what the design has. So the change column starts from its
# own rho = 0 copula draw and only its mean moves (`ex_ante_from = "own"`): the hypothesis
# fixes the gap between the formats, the data fix each format's spread.
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.025, 0.05, 0.1, 0.2), slope = 0),
  tibble(effect = 0.05, slope = 0.05)
)

# Support ----
# The change format's answer is -1, 0, or 1 and the counterfactual format's is a difference of
# two probabilities in [-1, 1], so the outcome is discrete in the change arm and continuous in
# the counterfactual arm. model_set() fits the change arm as an ordered logit (or a probability
# forest) and draws a category, and censors the counterfactual arm's draws at -1 and 1. The ex
# ante family rounds each change-format answer plus the common shift onto -1, 0, and 1, each
# respondent with the probabilities that keep their expected value, balanced
# within the cell (randomizr::balanced_ra()) so the cell's weighted effect lands on the hypothesis. The shift is solved within
# each inquiry cell (each model_set() call is one primary party and one topic; `cells` says so)
# with the raking weights, so the effect holds for each weighted inquiry, not only on average.
type <- c(counterfactual = "continuous", change = "discrete")
support <- list(
  docs_Z_counterfactual = list(bounds = c(-1, 1)), docs_Z_change = list(values = c(-1, 0, 1)),
  vote_Z_counterfactual = list(bounds = c(-1, 1)), vote_Z_change = list(values = c(-1, 0, 1))
)

cells <- expand_grid(outcome = c("docs", "vote"), group = levels(dat$primary_party))
cell_sets <- pmap(cells, \(outcome, group) {
  cell <- filter(dat, primary_party == group)
  answered <- filter(cell, !is.na(.data[[outcome]]))
  cell_covariates <- covariates[map_lgl(covariates, \(v) all(tapply(answered[[v]], answered$Z, sd) > 0))]
  model_set(cell,
    outcomes = outcome, assignment = "Z", control = "counterfactual", covariates = cell_covariates,
    ex_ante_grid = ex_ante_grid, targets = list(change = outcome), scale = set_names(1, outcome),
    bounds = c(-1, 1), weights = "weight", type = type, draw_within_bounds = TRUE,
    cells = "primary_party", ex_ante_from = "own")
})

model_names <- names(cell_sets[[1]])
schedules <- map(set_names(model_names), \(m) {
  stacked <- map(c("docs", "vote"), \(y) {
    map(which(cells$outcome == y), \(i) select(cell_sets[[i]][[m]], id, matches("_Z_(counterfactual|change)$"))) |> list_rbind()
  })
  dat |>
    select(id, weight, primary_party, all_of(covariates)) |>
    left_join(stacked[[1]], by = "id") |>
    left_join(stacked[[2]], by = "id")
})
models <- model_table(ex_ante_grid)
stopifnot(identical(model_names, models$design))
