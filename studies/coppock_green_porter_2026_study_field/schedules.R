# Coppock, Green, and Porter (2026), field experiment: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed. Outcomes are NA for the 24,132 people who did not answer the follow-up (and for
# the few who skipped one item), so every model fixes the responders and fills in potential
# outcomes only for them.

set.seed(343)

# Household-effects copula ----
# Respondents in the same household share a residual: after the covariates, 27 to 32 percent of
# the residual variance is between households (240 respondents live with another respondent).
# The standard copulas draw every person's missing outcome independently of their household. This
# schedule imputes each missing potential outcome as the arm's OLS fit, plus a household effect
# shared by every arm (a draw from the household's posterior given its observed residuals and the
# variance components), plus independent noise. Observed outcomes never move. Party ID is rounded
# to its seven categories and every outcome is clipped to its bounds; the count of clipped or
# rounded values is printed by diagnose.R.
bounds <- list(party_id = c(1, 7), evaluation = c(0, 1), identification = c(0, 1))
arms <- levels(dat$Z)
x_cov <- model.matrix(reformulate(covariates), dat)

household_copula <- function() {
  base <- dat
  changed <- 0
  for (y in outcomes) {
    answered <- !is.na(dat[[y]])
    fit <- map(set_names(arms), \(a) {
      in_arm <- answered & dat$Z == a
      drop(x_cov %*% lm.fit(x_cov[in_arm, ], dat[[y]][in_arm])$coefficients)
    })
    own_fit <- if_else(dat$Z == "control", fit$control, fit$treatment)
    residual <- if_else(answered, dat[[y]] - own_fit, NA_real_)
    households <- sort(unique(dat$hhid_anon[answered]))
    h <- match(dat$hhid_anon, households)
    size <- as.vector(table(factor(h[answered], levels = seq_along(households))))
    hh_mean <- as.vector(tapply(residual[answered], h[answered], mean))
    sigma_e2 <- sum((residual[answered] - ave(residual[answered], h[answered]))^2) / (sum(answered) - length(households))
    msb <- sum(size * (hh_mean - mean(residual, na.rm = TRUE))^2) / (length(households) - 1)
    n0 <- (sum(answered) - sum(size^2) / sum(answered)) / (length(households) - 1)
    sigma_u2 <- max((msb - sigma_e2) / n0, 0)
    shrink <- sigma_u2 / (sigma_u2 + sigma_e2 / size)
    effect <- shrink * hh_mean + rnorm(length(households), 0, sqrt(sigma_u2 * (1 - shrink)))
    for (a in arms) {
      imputed <- fit[[a]] + effect[h] + rnorm(nrow(dat), 0, sqrt(sigma_e2))
      if (y == "party_id") imputed <- round(imputed)
      clipped <- pmin(pmax(imputed, bounds[[y]][1]), bounds[[y]][2])
      changed <- changed + sum(answered & dat$Z != a & clipped != imputed)
      base[[str_glue("{y}_Z_{a}")]] <- if_else(!answered, NA_real_, if_else(dat$Z == a, dat[[y]], clipped))
    }
  }
  attr(base, "changed") <- changed
  base
}
household_base <- household_copula()

# Model set ----
# Ex ante effects are in SDs of the outcome among control responders, applied to all three
# outcomes. The `Ex ante household` rows start from the household-effects copula's control
# outcomes; the standard ex ante rows draw each person's imputed control outcome independently
# of their household.
controls <- filter(dat, Z == "control")
control_sd <- map_dbl(set_names(outcomes), \(y) sd(controls[[y]], na.rm = TRUE))
effects <- c(0, 0.01, 0.02, 0.03, 0.05)
ex_ante_grid <- bind_rows(
  tibble(effect = effects, slope = 0),
  tibble(effect = 0.02, slope = 0.01)
)

# The treated column is the control outcome shifted by shift_arms(), which holds every value to the
# outcome's range and solves the common shift so the average effect among responders is exactly
# effect x control SD: people at a bound move less and the rest make up for them. Party ID is
# rounded to its seven categories by balanced rounding, which keeps the average.
household_ex_ante <- map(set_names(effects, str_glue("Ex ante household, effect = {effects}")), \(e) {
  force(e)
  \() {
    reduce(outcomes, \(s, y) on_answered(s, y, \(a) {
      shift_arms(a, outcome = y, assignment = "Z", control = "control", effects = c(treatment = e * control_sd[[y]]),
        values = if (y == "party_id") 1:7 else NULL, bounds = bounds[[y]])
    }), .init = household_base)
  }
})

schedules <- model_set(dat,
  outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(treatment = outcomes), scale = control_sd,
  bounds = bounds, type = list(party_id = "discrete", evaluation = "continuous", identification = "two_part"),
  mass_point = list(party_id = 0, evaluation = 0, identification = c(0, 1)), draw_within_bounds = TRUE,
  extra = c(list("Copula OLS, household effects" = \() household_base), household_ex_ante))
support <- attr(schedules, "support")
models <-
  model_table(ex_ante_grid, c("Copula OLS, household effects", names(household_ex_ante))) |>
  mutate(
    effect = if_else(str_starts(design, "Ex ante household"), as.numeric(str_extract(design, "[0-9.]+$")), effect),
    slope = if_else(str_starts(design, "Ex ante household"), 0, slope),
    household_effects = str_starts(design, "Ex ante household") | design == "Copula OLS, household effects",
    family = case_when(str_starts(design, "Ex ante household") ~ "Ex ante", design == "Copula OLS, household effects" ~ "Copula household", .default = family),
    rho = if_else(family == "Ex ante", 0, rho)
  )
