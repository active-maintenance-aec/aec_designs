# Coppock, Green, and Porter (2022), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# ZIP-effects copula ----
# Precinct results are correlated within a ZIP code: after the covariates, about 30 percent
# of the residual variance is between ZIPs. The standard copulas draw every precinct's missing
# outcome independently, so the imputed outcomes of a ZIP are far less alike than real ones
# and the cluster-level sampling variance is understated. This schedule imputes each missing
# potential outcome as the arm's OLS fit, plus a ZIP effect shared by every arm (a draw from
# the ZIP's posterior given its observed residuals and the variance components), plus
# independent precinct noise. Observed outcomes never move. Outcomes are clipped to [0, 1];
# the count of clipped values is printed by diagnose.R.
arms <- levels(dat$treatment)
x_cov <- model.matrix(reformulate(covariates), dat)
arm_fit <- map(set_names(arms), \(a) {
  in_arm <- dat$treatment == a
  drop(x_cov %*% lm.fit(x_cov[in_arm, ], dat$dem_share[in_arm])$coefficients)
})
own_fit <- reduce(arms, \(acc, a) if_else(dat$treatment == a, arm_fit[[a]], acc), .init = numeric(nrow(dat)))
residual <- dat$dem_share - own_fit
n_precincts <- nrow(dat)
n_zips <- n_distinct(dat$vb_tsmart_zip)
zip_ids <- sort(unique(dat$vb_tsmart_zip))
zip_size <- as.vector(table(dat$vb_tsmart_zip))
zip_mean <- as.vector(tapply(residual, dat$vb_tsmart_zip, mean))
sigma_e2 <- sum((residual - ave(residual, dat$vb_tsmart_zip))^2) / (n_precincts - n_zips)
msb <- sum(zip_size * (zip_mean - mean(residual))^2) / (n_zips - 1)
n0 <- (n_precincts - sum(zip_size^2) / n_precincts) / (n_zips - 1)
sigma_u2 <- max((msb - sigma_e2) / n0, 0)
shrink <- sigma_u2 / (sigma_u2 + sigma_e2 / zip_size)
zip_effect <- shrink * zip_mean + rnorm(n_zips, 0, sqrt(sigma_u2 * (1 - shrink)))
zip_effect_precinct <- zip_effect[match(dat$vb_tsmart_zip, zip_ids)]

zip_base <- dat
clipped <- 0
for (a in arms) {
  imputed <- arm_fit[[a]] + zip_effect_precinct + rnorm(n_precincts, 0, sqrt(sigma_e2))
  clipped <- clipped + sum(dat$treatment != a & (imputed < 0 | imputed > 1))
  zip_base[[str_glue("dem_share_treatment_{a}")]] <- if_else(dat$treatment == a, dat$dem_share, pmin(pmax(imputed, 0), 1))
}
variance_components <- tibble(sigma_u2, sigma_e2, icc = sigma_u2 / (sigma_u2 + sigma_e2), clipped)

# Ex ante, ZIP version: the ZIP copula's control outcomes plus a constant effect for either ad ----
zip_effects <- c(0, 0.01, 0.02, 0.03, 0.05)
zip_ex_ante <- map(set_names(zip_effects, str_glue("Ex ante ZIP, effect = {zip_effects}")), \(e) {
  force(e)
  \() {
    s <- zip_base
    s$dem_share_treatment_video_1 <- pmin(pmax(s$dem_share_treatment_control + e, 0), 1)
    s$dem_share_treatment_video_2 <- pmin(pmax(s$dem_share_treatment_control + e, 0), 1)
    s
  }
})

# Model set ----
# Ex ante effects are in points of Democratic two-party share (0.01 is one point) and apply
# to both ads. The `Ex ante ZIP` rows are built above; the standard ex ante rows draw each
# precinct's imputed control outcome independently of its ZIP.
ex_ante_grid <- tibble(effect = zip_effects, slope = 0)

schedules <- model_set(dat,
  outcomes = outcomes, assignment = "treatment", control = "control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = list(video_1 = "dem_share", video_2 = "dem_share"),
  scale = c(dem_share = 1), bounds = c(0, 1),
  extra = c(list("Copula OLS, ZIP effects" = \() zip_base), zip_ex_ante), draw_within_bounds = TRUE)
support <- attr(schedules, "support")
models <-
  model_table(ex_ante_grid, c("Copula OLS, ZIP effects", names(zip_ex_ante))) |>
  mutate(
    effect = if_else(str_starts(design, "Ex ante ZIP"), as.numeric(str_extract(design, "[0-9.]+$")), effect),
    slope = if_else(str_starts(design, "Ex ante ZIP"), 0, slope),
    zip_effects = str_starts(design, "Ex ante ZIP") | design == "Copula OLS, ZIP effects",
    family = case_when(str_starts(design, "Ex ante ZIP") ~ "Ex ante", design == "Copula OLS, ZIP effects" ~ "Copula ZIP", .default = family),
    rho = if_else(family == "Ex ante", 0, rho)
  )
