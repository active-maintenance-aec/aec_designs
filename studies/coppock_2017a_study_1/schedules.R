# Coppock (2017), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Model set ----
# The ex ante family is indexed by the shy share: the list prevalence minus the weighted
# direct-question share (0.325), so an effect of shy = 0 means no shy Trump supporters.
# The count is discrete: the ex ante family starts from an ordered-logit draw of the control
# count (0 to 3, the control list's categories) and rounds each treated target onto 0 to 4 with
# its average kept. A continuous draw put non-integer counts and counts of 4 on the three-item
# list, where the paper's NLS estimator is undefined. The sharp null and constant models keep
# each respondent's observed count, so 141 treated respondents who reported 4 carry a control
# count of 4; the NLS estimator returns NA there. The published difference is 0.03 in the other direction
# (direct above list). No design effect means adding the Trump item raises a respondent's
# count by zero or one, so the copula and forest models draw that item (sensitive_item).
direct_share <- weighted.mean(dat$direct_Y, dat$WEIGHTS)

ex_ante_grid <- bind_rows(
  tibble(shy = c(-0.03, 0, 0.025, 0.05, 0.1), slope = 0),
  tibble(shy = 0.05, slope = c(0.05, 0.1))
) |>
  mutate(effect = round(direct_share + shy, 3))

# The ex ante family, built here rather than by model_set() so the count can be discrete for it
# alone (model_set()'s forest model does not take a discrete outcome with sensitive_item). Each
# row starts from an ordered-logit draw of both arms at rho = 0 and replaces the treated column
# by shift_arms() with the weighted average effect: the shy share plus the direct share, with
# slope per SD of the prognostic score (the control-arm OLS fit), as model_set() does.
discrete_base <- draw_arms(dat, fit_arms(dat, "list_Y", "Z", covariates = reformulate(covariates), type = "discrete"), rho = 0)
prognostic <- predict(lm(reformulate(covariates, "list_Y"), data = filter(dat, Z == "control")), newdata = dat)
ex_ante <- pmap(ex_ante_grid, \(shy, slope, effect) {
  shift_arms(discrete_base, "list_Y", "Z", control = "control", effects = c(treatment = effect), moderator = prognostic,
    slope = c(treatment = slope), values = list(control = 0:3, treatment = 0:4), weights = "WEIGHTS")
}) |>
  set_names(str_glue("Ex ante, effect = {ex_ante_grid$effect}, slope = {ex_ante_grid$slope}"))

schedules <- model_set(dat,
  outcomes = "list_Y", assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = tibble(effect = numeric(), slope = numeric()), targets = list(treatment = "list_Y"), scale = c(list_Y = 1),
  bounds = c(0, 4), weights = "WEIGHTS", sensitive_item = TRUE, draw_within_bounds = TRUE, extra = map(ex_ante, \(s) \() s))
support <- attr(schedules, "support")

models <- model_table(ex_ante_grid)
