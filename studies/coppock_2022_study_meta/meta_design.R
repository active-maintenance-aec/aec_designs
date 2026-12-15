# Coppock (2022), chapter 6: twelve panel experiments, declared as a paired meta-analysis of persistence ----
# The unit is an effect estimated twice on the same respondents: immediately after treatment (wave 1) and about ten days
# later (wave 2). Effects sit in cells (one study's sample) and the book sorts the cells' studies into two groups, those
# predicted to show stronger and weaker persistence.
#
# Model. Each effect's true wave-1 effect tau1 is fixed at its empirical Bayes value (the published estimate shrunk
# toward zero by V / (V + se_w1^2), V the net variance of the wave-1 estimates), times tau1_scale. Its true persistence
# ratio is rho_i = rho_g + sigma_rho * z, rho_g its group's mean, and its true wave-2 effect is tau2 = rho_i * tau1.
# Estimates add normal errors at the published bootstrap SEs (times se_scale), correlated within a cell as the respondent
# bootstrap of error_cov.R measured (wave 1 with wave 2 of one effect, and effects sharing a control), weighted by
# error_cor (1 is the design as run, 0 independent errors). k resamples whole cells (NA is the published 12).
#
# Inquiries: the mean persistence ratio over the drawn effects (overall), its mean in each group, and the difference
# between the groups (the book's prediction). Answer strategies: the book's Table 6.2 (each effect's ratio of estimates,
# its SE from a bootstrap, pooled by DerSimonian and Laird overall and in each group), its Figure 6.2 (the same ratios
# pooled by REML in each group), and a moment estimator of each group's ratio net of the sampling covariance, with a
# percentile interval from a bootstrap of cells within groups. The book's ratio SEs come from 2,000 respondent bootstraps;
# a simulated draw has no respondents, so its ratio SEs come from 2,000 draws of the pair's two errors at their SEs and
# correlation, the same resampling applied to the estimates' sampling distribution (real_data_check.R compares the two on
# the real data). Run from the repository root.

library(tidyverse)
library(DeclareDesign)

pairs <- read_csv("studies/coppock_2022_study_meta/output/pairs.csv", show_col_types = FALSE)
covariance <- read_csv("studies/coppock_2022_study_meta/output/error_covariance.csv", show_col_types = FALSE)
pairs$group <- if_else(pairs$prediction == "stronger persistence", "stronger", "weaker")

# Each cell's error correlation matrix over (wave 1 effects, wave 2 effects), in the order of `pairs`, and its root ----
error_root <- function(cl) {
  effects <- pairs$effect[pairs$cell == cl]
  keys <- c(str_c("w1|", effects), str_c("w2|", effects))
  v <- covariance |> filter(cell == cl) |> mutate(a = str_c(wave_a, "|", effect_a), b = str_c(wave_b, "|", effect_b))
  m <- matrix(NA_real_, length(keys), length(keys), dimnames = list(keys, keys))
  m[cbind(v$a, v$b)] <- v$covariance
  stopifnot(!anyNA(m))
  r <- cov2cor(m)
  stopifnot(min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) > 0)
  t(chol(r))
}
error_roots <- map(set_names(unique(pairs$cell)), error_root)
pairs$error_cor_w1w2 <- map2_dbl(pairs$cell, pairs$effect, \(cl, e) {
  r <- error_roots[[cl]] %*% t(error_roots[[cl]])
  r[str_c("w1|", e), str_c("w2|", e)]
})

# True wave-1 effects: empirical Bayes shrinkage of the published wave-1 estimates toward zero ----
v_w1 <- mean(pairs$estimate_w1^2) - mean(pairs$se_w1^2)
pairs$tau1_eb <- pairs$estimate_w1 * v_w1 / (v_w1 + pairs$se_w1^2)

# Published parameters: each group's moment ratio, net of the sampling covariance ----
moment_ratio <- function(e1, e2, se1, se2, r12) {
  denominator <- sum(e1^2) - sum(se1^2)
  if (denominator <= 0) return(NA_real_)
  (sum(e1 * e2) - sum(r12 * se1 * se2)) / denominator
}
published_pars <- pairs |>
  summarize(rho = moment_ratio(estimate_w1, estimate_w2, se_w1, se_w2, error_cor_w1w2), .by = group) |>
  deframe() |>
  as.list()

# Drawing the pairs ----
# Each cell is drawn whole, as its own copy, so a resampled cell is a new cluster. Within a copy each effect's true
# wave-2 effect is its persistence ratio rho (its group's mean plus sigma_rho noise) times its true wave-1 effect, and
# each estimate adds the sampling error: the bootstrap correlations among the cell's wave-1 and wave-2 estimates,
# weighted by error_cor, plus independent noise, all times the published SE (times se_scale). r12 is the correlation
# of an effect's two errors, which the estimators use.
draw_pairs <- local({
  pairs <- pairs
  error_roots <- error_roots
  function(data = NULL, k, se_scale, tau1_scale, rho_stronger, rho_weaker, sigma_rho, error_cor) {
    cells <- unique(pairs$cell)
    if (!is.na(k) && k != length(cells)) cells <- sample(cells, k, replace = TRUE)
    draw_cell <- function(from, copy) {
      x <- pairs[pairs$cell == from, ]
      n <- nrow(x)
      # One draw of the 2n correlated errors: wave 1 first, then wave 2
      u <- as.numeric(error_roots[[from]] %*% rnorm(2 * n))
      x |>
        mutate(
          cell = str_c("c", copy),
          rho = if_else(group == "stronger", rho_stronger, rho_weaker) + sigma_rho * rnorm(n),
          tau1 = tau1_scale * tau1_eb,
          tau2 = rho * tau1,
          se_w1 = se_w1 * se_scale,
          se_w2 = se_w2 * se_scale,
          estimate_w1 = tau1 + se_w1 * (sqrt(error_cor) * u[1:n] + sqrt(1 - error_cor) * rnorm(n)),
          estimate_w2 = tau2 + se_w2 * (sqrt(error_cor) * u[n + 1:n] + sqrt(1 - error_cor) * rnorm(n)),
          r12 = error_cor * error_cor_w1w2) |>
        select(cell, group, effect, rho, tau1, tau2, estimate_w1, se_w1, estimate_w2, se_w2, r12)
    }
    imap(cells, draw_cell) |> list_rbind()
  }
})

persistence_inquiries <- function(data) {
  stronger <- mean(data$rho[data$group == "stronger"])
  weaker <- mean(data$rho[data$group == "weaker"])
  tibble::tibble(
    inquiry = c("rho_overall", "rho_stronger", "rho_weaker", "rho_difference"),
    estimand = c(mean(data$rho), stronger, weaker, stronger - weaker))
}

# Answer strategies ----
estimate_rows <- function(inquiry, estimate, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate = estimate, std.error = std.error, p.value = NA_real_, conf.low = conf.low, conf.high = conf.high)
}

# Each effect's ratio and its bootstrap SE: 2,000 draws of the two estimates around themselves at their SEs and
# correlation, the SD of the drawn ratios
ratio_se <- function(e1, e2, se1, se2, r12, boots = 2000) {
  purrr::pmap_dbl(list(e1, e2, se1, se2, r12), \(a, b, s1, s2, r) {
    u <- stats::rnorm(boots)
    w <- r * u + sqrt(1 - r^2) * stats::rnorm(boots)
    stats::sd((b + s2 * w) / (a + s1 * u))
  })
}
with_ratios <- function(data) {
  data$ratio <- data$estimate_w2 / data$estimate_w1
  data$se_ratio <- ratio_se(data$estimate_w1, data$estimate_w2, data$se_w1, data$se_w2, data$r12)
  data
}

pool <- function(d, inquiry, method) {
  if (nrow(d) < 2) return(estimate_rows(inquiry, NA_real_))
  fit <- tryCatch(metafor::rma(yi = d$ratio, sei = d$se_ratio, method = method), error = function(e) NULL)
  if (is.null(fit)) return(estimate_rows(inquiry, NA_real_))
  estimate_rows(inquiry, as.numeric(fit$b), fit$se, fit$ci.lb, fit$ci.ub)
}

# Table 6.2: DerSimonian and Laird, overall and in each group. The group difference is the two pooled estimates' difference
# with their SEs added in quadrature (the groups' effects are disjoint), which the book does not report but its
# prediction implies
table_6_2 <- function(data) {
  d <- with_ratios(data)
  s <- pool(d[d$group == "stronger", ], "rho_stronger", "DL")
  w <- pool(d[d$group == "weaker", ], "rho_weaker", "DL")
  difference_se <- sqrt(s$std.error^2 + w$std.error^2)
  difference <- s$estimate - w$estimate
  dplyr::bind_rows(pool(d, "rho_overall", "DL"), s, w,
    estimate_rows("rho_difference", difference, difference_se, difference - 1.96 * difference_se, difference + 1.96 * difference_se))
}

# Figure 6.2: REML in each group
figure_6_2 <- function(data) {
  d <- with_ratios(data)
  dplyr::bind_rows(pool(d[d$group == "stronger", ], "rho_stronger", "REML"), pool(d[d$group == "weaker", ], "rho_weaker", "REML"))
}

# Moments: each group's ratio net of the sampling covariance; the overall ratio is the groups' ratios weighted by their
# effect counts. Percentile interval from 200 bootstraps of whole cells within each group
moment_fit <- function(d) {
  g <- c(stronger = "stronger", weaker = "weaker")
  r <- purrr::map_dbl(g, \(x) { y <- d[d$group == x, ]; if (nrow(y) == 0) NA_real_ else moment_ratio(y$estimate_w1, y$estimate_w2, y$se_w1, y$se_w2, y$r12) })
  n <- c(sum(d$group == "stronger"), sum(d$group == "weaker"))
  c(rho_overall = sum(n * r) / sum(n), rho_stronger = r[["stronger"]], rho_weaker = r[["weaker"]], rho_difference = r[["stronger"]] - r[["weaker"]])
}
moments_bootstrap <- function(data, boots = 200) {
  point <- moment_fit(data)
  by_cell <- split(data, data$cell)
  cell_group <- purrr::map_chr(by_cell, \(x) x$group[1])
  draws <- replicate(boots, moment_fit(dplyr::bind_rows(c(
    sample(by_cell[cell_group == "stronger"], sum(cell_group == "stronger"), replace = TRUE),
    sample(by_cell[cell_group == "weaker"], sum(cell_group == "weaker"), replace = TRUE)))))
  purrr::map(names(point), \(q) estimate_rows(q, point[[q]], stats::sd(draws[q, ], na.rm = TRUE),
    stats::quantile(draws[q, ], 0.025, na.rm = TRUE, names = FALSE), stats::quantile(draws[q, ], 0.975, na.rm = TRUE, names = FALSE))) |>
    dplyr::bind_rows()
}

# Diagnosands, over the simulations in which an estimate was made ----
meta_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand, na.rm = TRUE), mean_estimate = mean(estimate, na.rm = TRUE), median_estimate = median(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE), median_error = median(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  reject_0 = mean(conf.low > 0 | conf.high < 0, na.rm = TRUE), mean_ci_width = mean(conf.high - conf.low, na.rm = TRUE),
  failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the published model is the fitted one, with the error correlations of the design as run ----
k <- NA_real_
se_scale <- 1
tau1_scale <- 1
rho_stronger <- published_pars$stronger
rho_weaker <- published_pars$weaker
sigma_rho <- 0
error_cor <- 1

design <-
  declare_model(handler = draw_pairs, k = k, se_scale = se_scale, tau1_scale = tau1_scale, rho_stronger = rho_stronger, rho_weaker = rho_weaker, sigma_rho = sigma_rho, error_cor = error_cor) +
  declare_inquiry(handler = persistence_inquiries) +
  declare_estimator(handler = label_estimator(table_6_2), label = "Table 6.2, DerSimonian-Laird (the book's)") +
  declare_estimator(handler = label_estimator(figure_6_2), label = "Figure 6.2, REML (the book's)") +
  declare_estimator(handler = label_estimator(moments_bootstrap), label = "Moments, cell bootstrap")
