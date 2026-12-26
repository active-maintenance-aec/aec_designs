# Murphy, Coppock, Hill, and Vavreck (2026): the family redeclared with randomized ad versions ----
# A second data strategy for the same question. Each week fields a high-emotion and a low-emotion version of one
# base ad in place of two distinct ads, with the same respondents, parties, and placebo group. The unit is the pair:
# the two versions' CATEs on one outcome in one week among one party's respondents. The inquiry is the version
# effect, delta = mean(theta_high - theta_low), in the outcome's units. It is not a slope on the emotion rating:
# dividing by the rating gap would treat the rating as the only channel from the edit to persuasion, which no
# design guarantees. The base ad's own effect cancels in the pair difference, so the model holds it at `a`.
# `tau_diff` is the SD of the pair-level version effects around delta (a superpopulation).
# Sampling errors come from the published covariance blocks that hold two CATEs (two ads on one outcome in one
# week among one party, sharing a placebo group), which arrive in whole weeks: 10 favorability weeks and 6 vote
# choice weeks, three parties each. A week of the versions design is one of those weeks drawn with replacement,
# with its three blocks. The covariance is unsigned: the published blocks sign each CATE by its ad's valence, and
# two versions of one ad share a valence. `se_scale` multiplies the blocks' SDs (an n multiplier m gives
# se_scale = 1 / sqrt(m)).
# The answer strategy is a random-effects meta-analysis of the pair differences, each with variance
# V11 + V22 - 2 V12, followed by robust(cluster = week, clubSandwich = TRUE), as in the paper; then the same fit
# with the model-based test, and the unweighted mean difference with CR2 by week.
# Also here: the as-run design under one confounded model, in which the CATE moves with the rating at slope b + g
# while the causal slope is b. Run from the repository root.

source("studies/murphy_etal_2026_study_family/meta_design.R")

# Drawing one outcome's pairs: version effects and correlated sampling errors ----
draw_versions <- local({
  pair_data <- map(dv_data, \(cd) {
    pairs <- cd$cates |> filter(n() == 2, .by = block)
    list(pairs = pairs, v = cd$v, weeks = sort(unique(pairs$date)))
  })
  function(data = NULL, dv, k_weeks, se_scale, a, delta, tau_diff) {
    pd <- pair_data[[dv]]
    drawn <- sample(pd$weeks, k_weeks, replace = TRUE)
    rows <- purrr::imap(drawn, \(w, copy) {
      week_pairs <- pd$pairs[pd$pairs$date == w, ]
      purrr::map(unique(week_pairs$block), \(bl) {
        i <- week_pairs$row_id[week_pairs$block == bl]
        v <- abs(pd$v[i, i]) * se_scale^2
        error <- as.numeric(t(chol(v)) %*% stats::rnorm(2))
        tibble::tibble(
          week_key = paste0("copy", copy), pair_key = paste0("copy", copy, "_", bl),
          error_low = error[1], error_high = error[2], var_diff = v[1, 1] + v[2, 2] - 2 * v[1, 2])
      }) |>
        dplyr::bind_rows()
    }) |>
      dplyr::bind_rows()
    dplyr::mutate(rows, theta_low = a, theta_high = a + delta + stats::rnorm(dplyr::n(), mean = 0, sd = tau_diff))
  }
})

# Estimating the version effect; returns delta and tau_diff ----
estimate_version_effect <- function(data, method) {
  terms <- c("delta", "tau_diff")
  na_rows <- tibble::tibble(term = terms, inquiry = terms, estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  if (method == "mean") {
    fit <- estimatr::lm_robust(difference ~ 1, clusters = week_key, se_type = "CR2", data = data)
    return(tibble::tibble(
      term = terms, inquiry = terms,
      estimate = c(fit$coefficients[[1]], NA_real_), std.error = c(fit$std.error[[1]], NA_real_),
      p.value = c(fit$p.value[[1]], NA_real_), conf.low = c(fit$conf.low[[1]], NA_real_), conf.high = c(fit$conf.high[[1]], NA_real_)))
  }
  fit <- tryCatch(
    suppressWarnings(metafor::rma.mv(yi = difference, V = var_diff, random = ~ 1 | pair_key, data = data, test = "t")),
    error = \(e) NULL)
  if (is.null(fit)) return(na_rows)
  if (method == "published") {
    fit <- tryCatch(suppressWarnings(metafor::robust(fit, cluster = data$week_key, clubSandwich = TRUE)), error = \(e) NULL)
    if (is.null(fit)) return(na_rows)
  }
  tibble::tibble(
    term = terms, inquiry = terms,
    estimate = c(as.numeric(fit$beta[1]), sqrt(fit$sigma2)),
    std.error = c(fit$se[1], NA_real_), p.value = c(fit$pval[1], NA_real_),
    conf.low = c(fit$ci.lb[1], NA_real_), conf.high = c(fit$ci.ub[1], NA_real_))
}

# Parameters: favorability at its own number of weeks, a version effect of 1 point ----
dv <- "Favorability"
k_weeks <- 29
se_scale <- 1
a <- 0.01
delta <- 0.01
tau_diff <- 0

versions_design <-
  declare_model(handler = draw_versions, dv = dv, k_weeks = k_weeks, se_scale = se_scale, a = a, delta = delta, tau_diff = tau_diff) +
  declare_inquiry(delta = delta, tau_diff = tau_diff) +
  declare_measurement(estimate_low = theta_low + error_low, estimate_high = theta_high + error_high, difference = estimate_high - estimate_low) +
  declare_estimator(handler = label_estimator(estimate_version_effect), method = "published", label = "rma.mv, CR2 by week") +
  declare_estimator(handler = label_estimator(estimate_version_effect), method = "model", label = "rma.mv, model-based") +
  declare_estimator(handler = label_estimator(estimate_version_effect), method = "mean", label = "Mean difference, CR2 by week")

# The as-run design under a confounded model ----
# Ads that differ in their emotion rating differ in other ways too. Here the CATE moves with the rating at slope
# b + g, of which only b is the effect of the emotion; the inquiry stays at b.
index <- "positive_index"
b <- 0
g <- 0.0415
tau <- 0.004
k_weeks_as_run <- NA_real_

confounded_design <-
  declare_model(handler = draw_cates, dv = dv, index = index, k_weeks = k_weeks_as_run, se_scale = se_scale, a = a, b = b + g, tau = tau) +
  declare_inquiry(slope = b) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(estimate_meta_regression), method = "published", label = "rma.mv, CR2 by week")
