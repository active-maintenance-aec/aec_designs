# Aronow et al. (2015), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Ex post models, one list at a time ----
# model_set() takes one assignment, so it runs once per list and the five lists' potential
# outcomes are merged model by model. No design effect means adding the item raises a
# count by zero or one (sensitive_item). Each list's fits use the demographics and that
# item's direct answer, so the probability of carrying the item can track the direct
# answer without being forced to equal it.
per_item <- imap(items, \(k, item) {
  outcome <- str_glue("list{k}N")
  model_set(dat,
    outcomes = outcome, assignment = str_glue("Z{k}"), control = "control",
    covariates = c(demographics, str_glue("direct{k}")), ex_ante_grid = tibble(effect = numeric(), slope = numeric()),
    targets = list(treatment = outcome), scale = set_names(1, outcome),
    bounds = c(0, control_items[k] + 1), sensitive_item = TRUE, draw_within_bounds = FALSE)
})

schedules <- map(set_names(names(per_item[[1]])), \(m) {
  bind_cols(dat, map(unname(per_item), \(s) select(s[[m]], matches("_Z\\d_(control|treatment)$"))))
})

# Ex ante models: the paper's own data-generating process ----
# Every respondent who says "yes" directly carries the item; a respondent who says "no"
# carries it with probability `withhold` (a withholder, in the paper's language). The
# control count is the rho = 0 copula's (an OLS fit on controls plus a control residual),
# rounded and clipped to the control list's range, so no treated outcome enters.
withhold_grid <- c(0, 0.05, 0.1, 0.2, 0.3)

control_counts <- imap(items, \(k, item) {
  completed <- impute_pos(dat, outcome = str_glue("list{k}N"), assignment = str_glue("Z{k}"),
    covariates = reformulate(c(demographics, str_glue("direct{k}"))), rho = 0)
  pmin(pmax(round(completed[[str_glue("list{k}N_Z{k}_control")]]), 0), control_items[k])
})

ex_ante <- map(withhold_grid, \(withhold) {
  reduce(names(items), \(d, item) {
    k <- items[[item]]
    direct <- dat[[str_glue("direct{k}")]]
    carries <- direct + (1 - direct) * rbinom(nrow(dat), 1, withhold)
    d[[str_glue("list{k}N_Z{k}_control")]] <- control_counts[[item]]
    d[[str_glue("list{k}N_Z{k}_treatment")]] <- control_counts[[item]] + carries
    d
  }, .init = dat)
}) |>
  set_names(str_glue("Ex ante, withholding = {withhold_grid}"))

schedules <- c(schedules, ex_ante)

models <- bind_rows(
  model_table(tibble(effect = numeric(), slope = numeric())),
  tibble(design = names(ex_ante), family = "Ex ante", rho = 0, withhold = withhold_grid)
)
