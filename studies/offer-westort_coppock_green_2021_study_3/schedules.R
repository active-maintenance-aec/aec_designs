# Offer-Westort, Coppock, and Green (2021), Study 3: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.
#
# A conjoint's potential outcomes are not a table of arms with covariates, so this study builds
# its own model set (guide_outline, Stage 3). The units are the 3,916 task rows of both arms, 1,958
# respondents with two rows each. A unit's potential outcome under profile p is
#   Y_ij(p) = 1{ a_p + sqrt(rho_u) u_i + sqrt(1 - rho_u) e_ij(p) > 0 },
# with u_i a respondent effect shared by the respondent's two rows, e_ij(p) a standard normal
# drawn once per row (shared by every profile, so a unit keeps its rank: "rho = 1") or once per row
# and profile ("rho = 0"), and a_p the model's latent mean for the profile. So a profile's success
# probability is Phi(a_p) in every model, and the models differ in a_p and in how units are tied
# across profiles.

set.seed(343)

# The additive probit fitted to every row of both arms ----
# The sampler's own model, fitted by maximum likelihood to the 3,916 task rows. Under a model the
# adaptive arm's selection of profiles is ignorable for the likelihood, so both arms contribute.
# the data's own level order, so the coefficients line up with `profile_matrix`
dat_fit <- dat
for (a in attributes) dat_fit[[a]] <- factor(dat[[a]], levels = level_sets[[a]])
fit_probit <- glm(Y ~ Z_1 + Z_2 + Z_3 + Z_4, family = binomial(link = "probit"), data = dat_fit)
eta <- drop(profile_matrix %*% coef(fit_probit))

# The latent intraclass correlation of a respondent's two answers ----
# Maximum likelihood on the 1,958 pairs, with each answer's mean fixed at the fitted index.
pairs <-
  dat |>
  mutate(eta = eta[profile], row = row_number(), .by = rid) |>
  summarize(e1 = eta[1], e2 = eta[2], y1 = Y[1], y2 = Y[2], .by = rid)
pair_loglik <- function(rho) {
  p11 <- pbivnorm::pbivnorm(pairs$e1, pairs$e2, rho)
  p1 <- pnorm(pairs$e1)
  p2 <- pnorm(pairs$e2)
  p <- dplyr::case_when(
    pairs$y1 == 1 & pairs$y2 == 1 ~ p11,
    pairs$y1 == 1 & pairs$y2 == 0 ~ p1 - p11,
    pairs$y1 == 0 & pairs$y2 == 1 ~ p2 - p11,
    .default = 1 - p1 - p2 + p11
  )
  sum(log(pmax(p, 1e-12)))
}
rho_u <- optimize(pair_loglik, c(0, 0.95), maximum = TRUE)$maximum

# The spread of profile deviations from the additive fit ----
# Moment estimate of the SD (on the latent scale) of 192 profile deviations delta_p, from the
# excess of each profile's squared standardized residual over 1 (E z^2 = 1 + n phi^2 tau^2 / (P (1 - P))).
profile_check <-
  dat |>
  summarize(n = n(), y_bar = mean(Y), .by = profile) |>
  mutate(P = pnorm(eta[profile]), z2 = (y_bar - P)^2 / (P * (1 - P) / n), x = n * dnorm(eta[profile])^2 / (P * (1 - P)))
tau_hat <- sqrt(max(sum(profile_check$x * (profile_check$z2 - 1)) / sum(profile_check$x^2), 0))
# The data do not call for deviations (the estimate is 0: Pearson 167 on 183 df), so the model that
# breaks the additive probit's assumption hypothesizes an SD of 0.25 on the latent scale.
tau <- max(tau_hat, 0.25)
write_csv(tibble(rho_u = rho_u, tau_hat = tau_hat, tau_used = tau, n_profiles_observed = nrow(profile_check), pearson = sum(profile_check$z2), df = nrow(profile_check) - 9),
  file.path(output_dir, "model_parameters.csv"))

# Potential outcomes under a latent mean for each profile ----
n_units <- nrow(dat)
respondent <- match(dat$rid, unique(dat$rid))
draw_outcomes <- function(a, cross) {
  u <- rnorm(max(respondent))[respondent]
  e <- if (cross == 1) rnorm(n_units) else matrix(rnorm(n_units * 192), n_units, 192)
  latent <- sqrt(rho_u) * u + sqrt(1 - rho_u) * e
  if (cross == 1) latent <- matrix(latent, n_units, 192)
  matrix(as.numeric(sweep(latent, 2, a, `+`) > 0), n_units, 192)
}
base_rate <- mean(dat$Y[dat$arm == "static"])
best_additive <- which.max(eta)
needle <- function(effect) {
  a <- rep(qnorm(base_rate), 192)
  a[best_additive] <- qnorm(base_rate + effect)
  a
}
scaled <- function(s) mean(eta) + s * (eta - mean(eta))

# Models, in a fixed order (the draws depend on it) ----
latent_means <- list(
  "Additive probit, rho = 1" = list(a = eta, cross = 1),
  "Additive probit, rho = 0" = list(a = eta, cross = 0),
  "Additive probit with profile deviations, rho = 1" = list(a = eta + rnorm(192, sd = tau), cross = 1),
  "Ex ante, one best profile, effect = 0" = list(a = needle(0), cross = 1),
  "Ex ante, one best profile, effect = 0.05" = list(a = needle(0.05), cross = 1),
  "Ex ante, one best profile, effect = 0.1" = list(a = needle(0.1), cross = 1),
  "Ex ante, one best profile, effect = 0.2" = list(a = needle(0.2), cross = 1),
  "Ex ante, additive at half the fitted effects" = list(a = scaled(0.5), cross = 1),
  "Ex ante, additive at twice the fitted effects" = list(a = scaled(2), cross = 1)
)
outcome_columns <- str_c("Y_profile_", 1:192)
with_best <- function(po) {
  values <- map(set_names(levels(dat$arm)), \(arm) colMeans(po[dat$arm == arm, , drop = FALSE]))
  colnames(po) <- outcome_columns
  out <- bind_cols(select(dat, unit, arm, rid, batch), as_tibble(po))
  for (arm in names(values)) {
    out[[str_c("best_value_", arm)]] <- max(values[[arm]])
    out[[str_c("best_profile_", arm)]] <- which.max(values[[arm]])
  }
  out
}
schedules <- c(
  list("Sharp null" = with_best(matrix(dat$Y, n_units, 192))),
  map(latent_means, \(m) with_best(draw_outcomes(m$a, m$cross)))
)
models <-
  tibble(design = names(schedules)) |>
  mutate(
    family = case_when(design == "Sharp null" ~ "Sharp null", str_starts(design, "Ex ante") ~ "Ex ante", .default = "Additive probit"),
    rho = case_when(str_detect(design, "rho = 1") ~ 1, str_detect(design, "rho = 0") ~ 0, .default = NA),
    effect = as.numeric(str_extract(design, "(?<=effect = )[0-9.]+")),
    scale = case_when(str_detect(design, "half") ~ 0.5, str_detect(design, "twice") ~ 2, .default = NA)
  )
