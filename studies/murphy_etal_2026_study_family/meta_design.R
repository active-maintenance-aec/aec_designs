# Murphy, Coppock, Hill, and Vavreck (2026), a family of 29 weekly YouGov ad experiments, declared as a meta-regression ----
# The main design. The unit is the CATE: an advertisement's effect on one outcome in one week among one party's
# respondents (the deposit's weighted lm_robust(value ~ ad_id_fac + pid_7_pre) per outcome, week, and party, signed
# by the ad's valence). A cell is an outcome (dv) by emotion index (positive, negative, or intended), meta-regressed
# on its own, as in the paper's Figures 2 to 4. In a cell, each CATE's true effect is a + b * rating + u with
# u ~ N(0, tau); the rating is the ad's mean emotion index among that party in that week, fixed at its published
# value (it is itself an estimate, with its own sampling error, which this design ignores). Each estimate is drawn
# around its true effect with the published covariance of the week's regressions (the ads of one outcome, week, and
# party share a placebo group, so their errors are correlated: the block-diagonal V of the paper). The inquiries are
# the slope b (the paper's headline), the intercept a (the CATE at a rating of 0, outside the observed range for the
# positive and negative indices), and tau, the SD of the residual true effects (a superpopulation). `se_scale`
# multiplies the covariance blocks' SDs (an n multiplier m gives se_scale = 1 / sqrt(m)); `k_weeks` other than the
# cell's own number of weeks resamples whole weeks, with all their CATEs and covariance blocks, with replacement
# (each copy is its own cluster for the robust variance).
# The answer strategy is the paper's: rma.mv(yi, mods = ~ rating, random = ~ 1 | id, V = block-diagonal V) followed
# by robust(cluster = week, clubSandwich = TRUE); then the same fit with the model-based test (no robust step), and
# a plain OLS of the estimates on the rating. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data: one list per dv, with its CATEs, their ratings, and the block-diagonal covariance ----
panel <- read_csv("studies/murphy_etal_2026_study_family/output/cate_estimates.csv", show_col_types = FALSE)
dv_blocks <- read_rds("studies/murphy_etal_2026_study_family/output/dv_vcov.rds")
dv_data <-
  dv_blocks |>
  map(\(b) list(cates = filter(panel, dv == b$dv) |> mutate(row_id = row_number()), v = b$v)) |>
  set_names(map_chr(dv_blocks, "dv"))
stopifnot(all(map_lgl(dv_blocks, \(b) isTRUE(all.equal(as.numeric(b$rows), as.numeric(panel$row[panel$dv == b$dv]))))))

# Drawing one cell's CATEs: true effects and correlated sampling errors ----
# Each row carries its week copy's covariance row (`cov_row`, a list column over the copy's CATEs in order) so the
# estimator can rebuild V from the data alone.
draw_cates <- local({
  dv_data <- dv_data
  function(data = NULL, dv, index, k_weeks, se_scale, a, b, tau) {
    cd <- dv_data[[dv]]
    weeks <- sort(unique(cd$cates$date))
    real <- is.na(k_weeks) || k_weeks == length(weeks)
    drawn <- if (real) weeks else sample(weeks, k_weeks, replace = TRUE)
    rows <- purrr::imap(drawn, \(w, copy) {
      i <- which(cd$cates$date == w)
      block <- cd$v[i, i, drop = FALSE] * se_scale^2
      error <- as.numeric(t(chol(block + diag(1e-12, nrow(block)))) %*% stats::rnorm(nrow(block)))
      tibble::tibble(
        week_key = paste0("copy", copy), cate_key = paste0("copy", copy, "_", i),
        rating = cd$cates[[index]][i], se = sqrt(diag(block)), error = error,
        cov_row = purrr::map(seq_len(nrow(block)), \(j) block[j, ]))
    }) |>
      dplyr::bind_rows()
    dplyr::mutate(rows, theta = a + b * rating + stats::rnorm(dplyr::n(), mean = 0, sd = tau))
  }
})

# Estimating one cell's meta-regression; returns the slope, the intercept, and tau ----
# "Published" is the paper's estimator: rma.mv with the block-diagonal V rebuilt from the data's `cov_row` column and
# one random effect per CATE, then robust() with CR2 (Satterthwaite) clustered on the week. "Model-based" stops
# before robust() (t tests on the model's own variance). "OLS" regresses the estimates on the rating with
# conventional SEs, ignoring V and the clustering; it has no tau.
estimate_meta_regression <- function(data, method) {
  terms <- c("slope", "intercept", "tau")
  na_rows <- tibble::tibble(term = terms, inquiry = terms, estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  if (method == "OLS") {
    fit <- stats::lm(estimate ~ rating, data = data)
    s <- summary(fit)$coefficients
    ci <- stats::confint(fit)
    return(tibble::tibble(
      term = terms, inquiry = terms,
      estimate = c(s[2, 1], s[1, 1], NA_real_), std.error = c(s[2, 2], s[1, 2], NA_real_),
      p.value = c(s[2, 4], s[1, 4], NA_real_), conf.low = c(ci[2, 1], ci[1, 1], NA_real_), conf.high = c(ci[2, 2], ci[1, 2], NA_real_)))
  }
  v <- Matrix::bdiag(purrr::map(split(seq_len(nrow(data)), factor(data$week_key, levels = unique(data$week_key))), \(i) {
    do.call(rbind, data$cov_row[i])
  })) |>
    as.matrix()
  v <- (v + t(v)) / 2
  fit <- tryCatch(
    suppressWarnings(metafor::rma.mv(yi = estimate, mods = ~ rating, random = ~ 1 | cate_key, V = v, data = data, test = "t")),
    error = \(e) NULL)
  if (is.null(fit)) return(na_rows)
  if (method == "published") {
    fit <- tryCatch(suppressWarnings(metafor::robust(fit, cluster = data$week_key, clubSandwich = TRUE)), error = \(e) NULL)
    if (is.null(fit)) return(na_rows)
  }
  tibble::tibble(
    term = terms, inquiry = terms,
    estimate = c(as.numeric(fit$beta[2]), as.numeric(fit$beta[1]), sqrt(fit$sigma2)),
    std.error = c(fit$se[2], fit$se[1], NA_real_),
    p.value = c(fit$pval[2], fit$pval[1], NA_real_),
    conf.low = c(fit$ci.lb[2], fit$ci.lb[1], NA_real_),
    conf.high = c(fit$ci.ub[2], fit$ci.ub[1], NA_real_))
}

# The real data as the design's data frame (used by real_data_check.R) ----
real_data <- function(dv, index) {
  cd <- dv_data[[dv]]
  map(sort(unique(cd$cates$date)), \(w) {
    i <- which(cd$cates$date == w)
    tibble(week_key = as.character(w), cate_key = as.character(i), estimate = cd$cates$estimate[i], rating = cd$cates[[index]][i],
      se = cd$cates$std.error[i], cov_row = map(seq_along(i), \(j) cd$v[i, i, drop = FALSE][j, ]))
  }) |>
    list_rbind()
}

# Parameters: a cell, the published intercept, slope, and tau of its meta-regression, the cell's own weeks ----
dv <- "Favorability"
index <- "positive_index"
a <- 0.007
b <- 0.008
tau <- 0.004
k_weeks <- NA_real_
se_scale <- 1

meta_design <-
  declare_model(handler = draw_cates, dv = dv, index = index, k_weeks = k_weeks, se_scale = se_scale, a = a, b = b, tau = tau) +
  declare_inquiry(slope = b, intercept = a, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(estimate_meta_regression), method = "published", label = "rma.mv, CR2 by week") +
  declare_estimator(handler = label_estimator(estimate_meta_regression), method = "model", label = "rma.mv, model-based") +
  declare_estimator(handler = label_estimator(estimate_meta_regression), method = "OLS", label = "OLS")
