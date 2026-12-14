# Graham and Coppock (2021), Study 3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Why the standard set applies without Barari's changes ----
# Both arms answer the same question on the same scale, so a respondent's answer in the other arm
# is that answer plus a shift, and the ex ante family starts from the control outcome
# (`ex_ante_from = "control"`, the default). The arms' spreads agree (SD 0.77 and 0.79 in the
# data), which is the evidence that treated is not a different instrument.
# The outcome is discrete (-1, 0, 1), so type = "discrete": the copulas draw a category from an
# ordered logit or a probability forest, and the ex ante shifts are rounded onto the three
# values, balanced within each party (the `cells`) so each party's mean effect is the hypothesis.
# Party enters as two dummies; fitting the arms separately makes the fit saturated in party by
# arm. Nonresponse (7 change-plus-level rows) is held fixed across arms.
# Ex ante effects are on the mean reported change, in [-1, 1] units. The paper's headline is the
# effect on the share reporting any change, which a mean shift does not target, so a study-
# specific Substitution model is added: the level question first moves a fixed share of the
# respondents who would report a change to answering "no change".
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, -0.05, -0.1, -0.2), slope = 0),
  tibble(effect = -0.1, slope = 0.05)
)

type <- "discrete"
dat <- mutate(dat, unit = row_number())
cell_sets <-
  model_set(dat,
    outcomes = "YC", assignment = "Z", control = "change", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = list(change_level = "YC"), scale = c(YC = 1),
    bounds = c(-1, 1), type = type, draw_within_bounds = TRUE, cells = "pid_3")
support <- attr(cell_sets, "support")

# Substitution model ----
# The control column of the ex ante model with no effect is the observed outcome for control
# units and a copula draw for treated units; the substitution model rebuilds the treated units'
# control outcomes and the control units' treated outcomes so that asking the level question
# first moves a share q of the respondents who would report a change to "no change", and nothing
# else. Observed outcomes never move. A treated unit that reported a change would have reported
# it unmoved, so its control outcome is its observed one. A treated unit that reported no change
# was moved with probability q * p / (1 - (1 - q) * p), where p is its party's control-arm share
# reporting change (Bayes' rule), and a moved unit's control outcome is a random nonzero answer
# from its party's control arm. A control unit's treated outcome is its observed outcome with
# exactly round(q * nonzeros) of its party's nonzero answers moved to 0. q = 0.18 of the 57
# percent reporting change is about the 10 point drop in the share reporting change the paper
# estimates overall.
q <- 0.18
substitution <- cell_sets[["Ex ante, effect = 0, slope = 0"]]
is_treated <- dat$Z == "change_level"
for (party in levels(dat$pid_3)) {
  in_party <- dat$pid_3 == party & !is.na(dat$YC)
  control_answers <- dat$YC[in_party & !is_treated]
  p <- mean(control_answers != 0)
  p_moved <- q * p / (1 - (1 - q) * p)
  treated_zero <- which(in_party & is_treated & dat$YC == 0)
  was_moved <- treated_zero[runif(length(treated_zero)) < p_moved]
  substitution$YC_Z_change[which(in_party & is_treated)] <- dat$YC[in_party & is_treated]
  substitution$YC_Z_change[was_moved] <- sample(control_answers[control_answers != 0], length(was_moved), replace = TRUE)
  movers <- which(in_party & !is_treated & dat$YC != 0)
  substitution$YC_Z_change_level[which(in_party & !is_treated)] <- dat$YC[in_party & !is_treated]
  substitution$YC_Z_change_level[which(in_party & is_treated)] <- dat$YC[in_party & is_treated]
  substitution$YC_Z_change_level[sample(movers, round(q * length(movers)))] <- 0
}
cell_sets[["Substitution, q = 0.18"]] <- substitution

model_names <- names(cell_sets)
schedules <- map(set_names(model_names), \(m) {
  dat |>
    select(unit, id, pid_3, all_of(covariates)) |>
    left_join(select(cell_sets[[m]], unit, matches("^YC_Z_")), by = "unit")
})
models <-
  model_table(ex_ante_grid) |>
  bind_rows(tibble(design = "Substitution, q = 0.18", family = "Study-specific", rho = NA, effect = NA, slope = NA)) |>
  select(design, family, rho, effect, slope, any_of("type"))
stopifnot(setequal(model_names, models$design))
