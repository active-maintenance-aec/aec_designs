# Coppock, Gerber, Green, and Kern (2017), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# Completing the outcome for the attriters ----
# The estimand is the effect on all 1,980 respondents, so every respondent needs a wave 2
# outcome under each arm, the 464 whose wave 2 outcome was never observed included (536
# nonrespondents less the 72 who answered the follow-up). Within each arm, their outcome is an
# OLS prediction from party identification fitted on everyone observed (initial and double
# sampled responders) plus a residual drawn from that arm's observed residuals, rounded to the
# scale's 0.25 steps and held in [0, 6]. The double sampled responders' means sit within 0.2 of
# the initial responders' (Table 2), so the base completion treats attriters as like
# responders given party; the sensitivity model below does not.
bounds <- c(0, 6)
complete <- dat |> mutate(Y = y_obs)
for (arm in levels(dat$Z)) {
  in_arm <- dat$Z == arm
  fit <- lm(y_obs ~ rep + dem, data = dat[in_arm, ])
  residuals_observed <- residuals(fit)
  missing_y <- in_arm & is.na(dat$y_obs)
  draw <- predict(fit, newdata = dat[missing_y, ]) + sample(residuals_observed, sum(missing_y), replace = TRUE)
  complete$Y[missing_y] <- pmin(pmax(round(4 * draw) / 4, bounds[1]), bounds[2])
}

# Model set ----
# Ex ante effects are the Polarized mean minus the Moderate mean on the 0 to 6 scale. The
# observed effect on wave 2 is 0.13 and the double sampling bounds on it are about 0.9 wide,
# so the grid runs to a full point to show what the bounds can detect.
ex_ante_grid <- tibble(effect = c(0, 0.125, 0.25, 0.5, 1), slope = 0)

raw <- model_set(complete,
  outcomes = "Y", assignment = "Z", control = "moderate", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(polarized = "Y"), scale = c(Y = 1),
  bounds = bounds, type = "two_part", mass_point = bounds, draw_within_bounds = TRUE)

# Response potential outcomes ----
# Response is post-treatment, so each respondent has a wave 2 response R1 under each arm, and
# a response to the follow-up invitation R2 under each arm (used only if the respondent is a
# wave 2 nonrespondent who is invited). A respondent's response under the arm they were assigned
# is observed and stays; under the other arm it is a Bernoulli draw with the arm's logistic
# response probability given party (R1), or the arm's follow-up response rate (R2: 39 of 50
# Moderate, 33 of 50 Polarized). These draws do not depend on the outcome, so they are common
# to every model.
response_columns <- tibble(id = dat$id)
for (arm in levels(dat$Z)) {
  in_arm <- dat$Z == arm
  p_r1 <- predict(glm(R1 ~ rep + dem, family = binomial, data = dat[in_arm, ]), newdata = dat, type = "response")
  p_r2 <- mean(dat$R2[in_arm & dat$Attempt == 1])
  response_columns[[str_c("R1_Z_", arm)]] <- if_else(in_arm, dat$R1, rbinom(nrow(dat), 1, p_r1))
  response_columns[[str_c("R2_Z_", arm)]] <- if_else(in_arm & dat$Attempt == 1, dat$R2, rbinom(nrow(dat), 1, p_r2))
}

# Sensitivity model: hard-to-reach attriters ----
# A respondent who would answer neither wave 2 nor the follow-up under an arm is invisible to
# every estimator except the bounds. Here the hard-to-reach Polarized respondents (about 10 percent
# of the sample) answer 1.5 points higher than the Copula OLS model (rho = 0) gives them, held
# at the top of the scale. The observed outcomes do not move: a hard-to-reach respondent's
# outcome was never observed. The true effect rises by about 0.14, more than the
# effect the study found.
hard_to_reach <- "Hard-to-reach attriters, Polarized +1.5"
shifted <- raw[["Copula OLS, rho = 0"]]
never <- response_columns$R1_Z_polarized == 0 & response_columns$R2_Z_polarized == 0
shifted$Y_Z_polarized <- shifted$Y_Z_polarized + if_else(never, pmin(1.5, bounds[2] - shifted$Y_Z_polarized), 0)

schedules <-
  c(raw[1:6], set_names(list(shifted), hard_to_reach), raw[-(1:6)]) |>
  map(\(s) bind_cols(select(dat, id, pid), select(s, matches("^Y_Z_")), select(response_columns, -id)))
attr(schedules, "support") <- attr(raw, "support")
models <- model_table(ex_ante_grid, hard_to_reach)
stopifnot(identical(names(schedules), models$design))
support <- attr(raw, "support")
