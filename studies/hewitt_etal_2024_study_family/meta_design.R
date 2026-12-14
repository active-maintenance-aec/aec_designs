# Hewitt et al. (2024), a family of 146 Swayable experiments, declared as a meta-analysis ----
# The main design. The unit is the advertisement (the paper's random effect is `~ 1 | content_id`: every
# advertisement is its own random effect, so tau is the SD of true advertisement effects, not of study effects).
# A cell is an outcome by electoral context, each meta-analysed on its own, as in the paper's Table 2: favorability
# and vote choice in 2018, the 2020 downballot races, and the 2020 presidential race. In a cell, each advertisement's
# true effect is drawn from N(mu, tau); each estimate is drawn around its true effect with the study's published
# sampling covariance (the advertisements of a study share a placebo group, so their errors are correlated, which
# is why the paper's model takes the block-diagonal V rather than only the SEs). The inquiries are mu and tau,
# the parameters of the distribution the effects come from (a superpopulation). `se_scale` multiplies the covariance
# blocks' SDs (an n multiplier m gives se_scale = 1 / sqrt(m)); `k_studies` other than the cell's own number of
# studies resamples whole studies with their advertisements and covariance blocks, with replacement. One advertisement
# (content id) appears in two 2018 studies and shares one true effect across them, as in the paper's model.
# The answer strategy is the paper's multilevel REML model (rma.mv with the block V), then three alternatives that
# ignore the correlation: REML and DerSimonian-Laird on the SEs alone, and the plain mean of the estimates.
# Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data: one list per cell, with its advertisements and each study's covariance block ----
ads <- read_csv("studies/hewitt_etal_2024_study_family/output/ad_estimates.csv", show_col_types = FALSE)
blocks <- read_rds("studies/hewitt_etal_2024_study_family/output/study_vcov_blocks.rds")
cell_data <-
  split(ads, ads$cell) |>
  map(\(cell_ads) {
    cell_blocks <- filter(blocks, cell == cell_ads$cell[[1]])
    list(ads = cell_ads, v = set_names(cell_blocks$v, cell_blocks$study_id))
  })

# Drawing one cell's advertisements: true effects and correlated sampling errors ----
# Each row carries its study copy's covariance row (`cov_row`, a list column over the study's advertisements in
# order, with `pos` the row's place in it) so the estimator can rebuild V from the data alone.
draw_ads <- local({
  cell_data <- cell_data
  function(data = NULL, cell, k_studies, se_scale, mu, tau, profile) {
    cd <- cell_data[[cell]]
    study_ids <- unique(cd$ads$study_id)
    real <- is.na(k_studies) || k_studies == length(study_ids)
    drawn <- if (real) study_ids else sample(study_ids, k_studies, replace = TRUE)
    rows <- purrr::imap(drawn, \(s, copy) {
      block <- cd$v[[s]] * se_scale^2
      study_ads <- cd$ads[cd$ads$study_id == s, ]
      stopifnot(identical(study_ads$content_id, rownames(cd$v[[s]]) |> stringr::str_remove("^content_id")))
      error <- as.numeric(t(chol(block + diag(1e-12, nrow(block)))) %*% stats::rnorm(nrow(block)))
      tibble::tibble(
        study_key = paste0("copy", copy), ad_key = if (real) study_ads$content_id else paste0("copy", copy, "_", study_ads$content_id),
        pos = seq_len(nrow(block)), se = sqrt(diag(block)), error = error,
        cov_row = purrr::map(seq_len(nrow(block)), \(i) block[i, ]))
    }) |>
      dplyr::bind_rows()
    effects <- tibble::tibble(ad_key = unique(rows$ad_key), theta = stats::rnorm(length(unique(rows$ad_key)), mean = mu, sd = tau))
    dplyr::left_join(rows, effects, by = "ad_key") |>
      dplyr::mutate(profile = profile)
  }
})

# Pooling one cell's estimates; returns one row for mu and one for tau ----
# "Multilevel REML" is the paper's model: rma.mv with the block-diagonal V from the data's `cov_row` column and one
# random effect per advertisement, t tests, profile-likelihood interval for tau, and the Q test of homogeneity
# (QEp, also with V) as tau's p-value. `profile_tau = FALSE` (carried in the data's `profile` column) skips the profile intervals, the slow step; Stage 5 uses it.
# Only the multilevel model and DL carry an interval for tau (the REML-on-SEs fit differs from DL little and its
# profile is slow). The others use the SEs alone; the plain mean's SE clusters on the study copy, and its tau is
# the moment estimate sqrt(max(0, var(estimates) - mean(se^2))).
pool_meta <- function(data, method) {
  profile <- is.null(data$profile) || isTRUE(data$profile[[1]])
  na_rows <- tibble::tibble(term = c("mu", "tau"), inquiry = c("mu", "tau"), estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  if (method == "mean") {
    studies <- split(data$estimate - mean(data$estimate), data$study_key)
    k <- length(studies)
    se_mean <- sqrt(k / (k - 1) * sum(purrr::map_dbl(studies, sum)^2)) / nrow(data)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(mean(data$estimate), sqrt(max(0, stats::var(data$estimate) - mean(data$se^2)))),
      std.error = c(se_mean, NA_real_),
      p.value = c(2 * stats::pt(-abs(mean(data$estimate) / se_mean), k - 1), NA_real_),
      conf.low = c(mean(data$estimate) - stats::qt(0.975, k - 1) * se_mean, NA_real_),
      conf.high = c(mean(data$estimate) + stats::qt(0.975, k - 1) * se_mean, NA_real_)))
  }
  if (method == "MV") {
    v <- Matrix::bdiag(purrr::map(split(seq_len(nrow(data)), factor(data$study_key, levels = unique(data$study_key))), \(i) {
      do.call(rbind, data$cov_row[i])
    })) |>
      as.matrix()
    v <- (v + t(v)) / 2
    fit <- tryCatch(
      metafor::rma.mv(yi = data$estimate, V = v, random = ~ 1 | ad_key, data = data, test = "t", sparse = TRUE, control = list(rel.tol = 1e-8)),
      error = \(e) NULL)
    if (is.null(fit)) return(na_rows)
    tau_ci <- if (profile) tryCatch(stats::confint(fit)$random["sigma", c("ci.lb", "ci.ub")], error = \(e) c(NA_real_, NA_real_)) else c(NA_real_, NA_real_)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(as.numeric(fit$beta), sqrt(fit$sigma2)),
      std.error = c(fit$se, NA_real_),
      p.value = c(fit$pval, fit$QEp),
      conf.low = c(fit$ci.lb, tau_ci[[1]]),
      conf.high = c(fit$ci.ub, tau_ci[[2]])))
  }
  fit <- tryCatch(
    metafor::rma(yi = data$estimate, sei = data$se, method = method, control = list(stepadj = 0.5, maxiter = 1000)),
    error = \(e) NULL)
  if (is.null(fit)) return(na_rows)
  tau_ci <- if (profile && method == "DL") tryCatch(stats::confint(fit)$random["tau", c("ci.lb", "ci.ub")], error = \(e) c(NA_real_, NA_real_)) else c(NA_real_, NA_real_)
  tibble::tibble(
    term = c("mu", "tau"), inquiry = c("mu", "tau"),
    estimate = c(as.numeric(fit$beta), sqrt(fit$tau2)),
    std.error = c(fit$se, NA_real_),
    p.value = c(fit$pval, fit$QEp),
    conf.low = c(fit$ci.lb, tau_ci[[1]]),
    conf.high = c(fit$ci.ub, tau_ci[[2]]))
}

# Parameters: a cell, the published mu and tau (pp) of its multilevel model, the cell's own studies ----
cell <- "votechoice | 2020 Presidential"
mu <- 0.847
tau <- 0.343
k_studies <- NA_real_
se_scale <- 1
profile_tau <- TRUE

meta_design <-
  declare_model(handler = draw_ads, cell = cell, k_studies = k_studies, se_scale = se_scale, mu = mu, tau = tau, profile = profile_tau) +
  declare_inquiry(mu = mu, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(pool_meta), method = "MV",  label = "Multilevel REML") +
  declare_estimator(handler = label_estimator(pool_meta), method = "REML",  label = "REML, SEs only") +
  declare_estimator(handler = label_estimator(pool_meta), method = "DL",  label = "DL, SEs only") +
  declare_estimator(handler = label_estimator(pool_meta), method = "mean", label = "Plain mean")
