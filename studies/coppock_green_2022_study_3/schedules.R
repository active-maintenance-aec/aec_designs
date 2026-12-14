# Coppock and Green (2022), Study 3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models fill in ----
# Each respondent has a potential outcome under each arm of their sample on each of two outcomes:
# the manipulation check (`manip`, 0 or 1, kept on those two values in every model) and the
# economic system justification index (`esj`, a standardized index with no stated bounds, so its
# draws are not bounded). The original has two arms and the replication three, so the two samples
# are separate model_set() calls (each with its own covariate fits and residuals), bound with every
# arm's column present (NA for the original's pure control). Item nonresponse is held fixed across
# arms: 146 replication respondents have no manipulation check and 161 no justification item. In the
# original, the 684 respondents who were randomly asked another question version have no justification
# outcome either, so `esj` is NA in every schedule column for them: the models fill in the 336 who
# were asked, and which third was asked is held at its realized value.
#
# The ex ante effect moves the information arm only, on both outcomes: positive on the manipulation
# check and negative on system justification, the directions the information is meant to push. The
# pure control arm has no ex ante effect, since it is a nuisance arm for the paper's argument (it
# separates the control passage from no passage). Effects are in control standard deviations, one
# SD per outcome for both samples (the two samples' control arms pooled), so the same hypothesis
# holds in both and every cross-sample difference is zero under the ex ante family.
control_sd <- map_dbl(set_names(outcomes), \(y) sd(dat[[y]][dat$Z == "control"], na.rm = TRUE))
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.1, 0.2, 0.3, 0.5), slope = 0),
  tibble(effect = 0.2, slope = 0.1)
)

sample_sets <- map(set_names(levels(dat$sample)), \(s) {
  model_set(
    filter(dat, sample == s) |> mutate(Z = droplevels(Z)),
    outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = list(treatment = c("manip", "esj")),
    scale = c(manip = control_sd[["manip"]], esj = -control_sd[["esj"]]),
    bounds = list(manip = c(0, 1), esj = c(-Inf, Inf)), type = list(manip = "discrete", esj = "continuous"))
})
models <- model_table(ex_ante_grid)
model_names <- models$design
stopifnot(all(map_lgl(sample_sets, \(s) identical(names(s), model_names))))

# One schedule per model: every respondent, the potential outcomes, and each outcome's unit-level effects ----
schedules <- map(model_names, \(name) {
  map(sample_sets, \(s) s[[name]]) |>
    list_rbind() |>
    arrange(unit) |>
    mutate(
      tau_manip = manip_Z_treatment - manip_Z_control,
      tau_esj = esj_Z_treatment - esj_Z_control,
      tau_pure_manip = manip_Z_pure_control - manip_Z_control,
      tau_pure_esj = esj_Z_pure_control - esj_Z_control
    ) |>
    select(unit, sample, all_of(outcomes), all_of(covariates), matches("_Z_"), starts_with("tau_"))
}) |> set_names(model_names)
support <- attr(sample_sets[[2]], "support")
