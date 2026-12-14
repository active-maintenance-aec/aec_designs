# Coppock (2022), Figure 5.16: the correlation of subgroup effects across experiments, declared one facet at a time ----
# The unit is a point of the figure: one experiment's effect (one regression term in one study, sample, and topic)
# estimated in two disjoint groups of its respondents, group 1 on the x axis and group 2 on the y axis. Within a facet,
# each cluster (one data file and sample) has a cluster effect; each point's true group-1 CATE is m + a cluster effect +
# a point departure, and its true group-2 CATE is b * (true group-1 CATE) + delta. Estimates add normal errors at the
# HC2 SEs (times se_scale). Parameters:
#   facet: which of the six contrasts (Partisanship, Ideology, Race, Gender, Age, Education).
#   b, sigma_delta: the slope of true group-2 CATEs on true group-1 CATEs, and the SD of departures from that line.
#   m, sd_cluster, sd_within: the mean of the true group-1 CATEs and the SDs of cluster effects and of point departures.
#   error_cor: the weight on the bootstrap correlations of sampling errors among one cluster's CATEs in one group
#     (cate_data.R: several arms against one control, several topics answered by the same respondents); the two
#     groups' errors are independent, being different respondents. 1, the default, is the design as run.
#   k: the number of clusters, resampled whole with their points, SEs, and error correlations (NA is the published).
# Inquiries: the correlation of true CATEs across experiments, b V / sqrt(V (b^2 V + sigma_delta^2)) with
# V = sd_cluster^2 + sd_within^2, and the slope b. Parallel effects, the book's claim, are b = 1 and sigma_delta = 0.
# Answer strategies: the book's Pearson correlation of the estimates, and moments net of the sampling error covariance
# (a sample variance of estimates exceeds the variance of the true CATEs by the expected sample variance of the errors,
# which with errors correlated within a cluster is (sum of variances - sum of all covariances / n) / (n - 1)), with a
# percentile interval from 200 bootstraps of whole clusters. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

cate_pairs <- read_csv("studies/coppock_2022_study_meta/output/cate_pairs.csv", show_col_types = FALSE)
cate_error_correlation <- read_csv("studies/coppock_2022_study_meta/output/cate_error_correlation.csv", show_col_types = FALSE)
facets <- unique(cate_pairs$facet)

# Each facet's points and, for each cluster and group, its bootstrap error correlation matrix ----
error_matrix <- function(f, cl, s, points) {
  r <- diag(length(points))
  dimnames(r) <- list(points, points)
  e <- cate_error_correlation[cate_error_correlation$facet == f & cate_error_correlation$cluster == cl & cate_error_correlation$side == s, ]
  r[cbind(e$point_a, e$point_b)] <- e$correlation
  r[cbind(e$point_b, e$point_a)] <- e$correlation
  stopifnot(min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) > 0)
  r
}
facet_data <- map(set_names(facets), \(f) {
  p <- cate_pairs[cate_pairs$facet == f, ]
  clusters <- map(set_names(unique(p$cluster)), \(cl) {
    points <- p$point[p$cluster == cl]
    r <- map(1:2, \(s) error_matrix(f, cl, s, points))
    list(r = r, root = map(r, \(x) t(chol(x))))
  })
  list(pairs = p, clusters = clusters)
})

# Row sums of the error covariance matrix within each cluster, for the error-variance correction: with these, the sum of
# all covariances of a set of rows is the sum of the row sums
error_rowsums <- function(se, r, error_cor) {
  r <- error_cor * r + (1 - error_cor) * diag(nrow(r))
  as.numeric((se %o% se * r) %*% rep(1, length(se)))
}

# Moments of a set of points, net of the sampling error covariance, and the correlation and slope they imply ----
net_var <- function(x, se, rowsum) {
  n <- length(x)
  stats::var(x) - (sum(se^2) - sum(rowsum) / n) / (n - 1)
}
moment_fit <- function(d) {
  v1 <- net_var(d$estimate_1, d$se_1, d$rowsum_1)
  v2 <- net_var(d$estimate_2, d$se_2, d$rowsum_2)
  covariance <- stats::cov(d$estimate_1, d$estimate_2)
  c(correlation = if (v1 > 0 && v2 > 0) covariance / sqrt(v1 * v2) else NA_real_, b = if (v1 > 0) covariance / v1 else NA_real_)
}

# Published parameters of each facet, by those moments on the real data with the bootstrap error correlations ----
with_rowsums <- function(p, clusters, error_cor) {
  p$rowsum_1 <- NA_real_
  p$rowsum_2 <- NA_real_
  for (cl in unique(p$cluster)) {
    i <- which(p$cluster == cl)
    p$rowsum_1[i] <- error_rowsums(p$se_1[i], clusters[[cl]]$r[[1]], error_cor)
    p$rowsum_2[i] <- error_rowsums(p$se_2[i], clusters[[cl]]$r[[2]], error_cor)
  }
  p
}
published_pars <-
  map(facets, \(f) {
    p <- with_rowsums(facet_data[[f]]$pairs, facet_data[[f]]$clusters, 1)
    v1 <- net_var(p$estimate_1, p$se_1, p$rowsum_1)
    v2 <- net_var(p$estimate_2, p$se_2, p$rowsum_2)
    covariance <- stats::cov(p$estimate_1, p$estimate_2)
    # The within-cluster variance of true group-1 CATEs: the sum of squared deviations from cluster means, net of its
    # expected sampling part (within each cluster, the sum of error variances less the sum of all covariances over the
    # cluster's size), over n minus the number of clusters. Clusters of one point carry no within information.
    within <- p |> summarize(ssw = sum((estimate_1 - mean(estimate_1))^2), error_part = sum(se_1^2) - sum(rowsum_1) / n(), n = n(), .by = cluster)
    v_within <- min(v1, max(0, (sum(within$ssw) - sum(within$error_part)) / (sum(within$n) - nrow(within))))
    # The total is what the inquiries use; the cluster SD takes the rest of the net variance
    tibble(facet = f, m = mean(p$estimate_1), b = covariance / v1, sigma_delta = sqrt(max(0, v2 - covariance^2 / v1)),
      sd_cluster = sqrt(v1 - v_within), sd_within = sqrt(v_within))
  }) |>
  list_rbind()

# Drawing the points ----
draw_points <- local({
  facet_data <- facet_data
  with_rowsums <- with_rowsums
  error_rowsums <- error_rowsums
  function(data = NULL, facet, k, se_scale, m, b, sigma_delta, sd_cluster, sd_within, error_cor) {
    fd <- facet_data[[facet]]
    clusters <- unique(fd$pairs$cluster)
    drawn <- if (is.na(k) || k == length(clusters)) clusters else sample(clusters, k, replace = TRUE)
    rows <- purrr::imap(drawn, \(cl, copy) {
      x <- fd$pairs[fd$pairs$cluster == cl, ]
      x$cluster_key <- paste0("c", copy)
      x$source_cluster <- cl
      x
    }) |>
      dplyr::bind_rows()
    keys <- unique(rows$cluster_key)
    j <- match(rows$cluster_key, keys)
    n <- nrow(rows)
    rows$tau_1 <- m + sd_cluster * stats::rnorm(length(keys))[j] + sd_within * stats::rnorm(n)
    rows$tau_2 <- b * rows$tau_1 + sigma_delta * stats::rnorm(n)
    rows$se_1 <- rows$se_1 * se_scale
    rows$se_2 <- rows$se_2 * se_scale
    draw_z <- function(s) {
      z <- stats::rnorm(n)
      if (error_cor == 0) return(z)
      for (i in split(seq_len(n), rows$cluster_key)) {
        root <- fd$clusters[[rows$source_cluster[i[1]]]]$root[[s]]
        z[i] <- sqrt(error_cor) * as.numeric(root %*% stats::rnorm(length(i))) + sqrt(1 - error_cor) * z[i]
      }
      z
    }
    rows$estimate_1 <- rows$tau_1 + rows$se_1 * draw_z(1)
    rows$estimate_2 <- rows$tau_2 + rows$se_2 * draw_z(2)
    rows$rowsum_1 <- NA_real_
    rows$rowsum_2 <- NA_real_
    for (i in split(seq_len(n), rows$cluster_key)) {
      cl <- fd$clusters[[rows$source_cluster[i[1]]]]
      rows$rowsum_1[i] <- error_rowsums(rows$se_1[i], cl$r[[1]], error_cor)
      rows$rowsum_2[i] <- error_rowsums(rows$se_2[i], cl$r[[2]], error_cor)
    }
    rows[, c("cluster_key", "point", "tau_1", "tau_2", "estimate_1", "se_1", "rowsum_1", "estimate_2", "se_2", "rowsum_2")] |>
      dplyr::rename(cluster = cluster_key)
  }
})

cate_inquiries <- function(data, b, sigma_delta, sd_cluster, sd_within) {
  v <- sd_cluster^2 + sd_within^2
  tibble::tibble(inquiry = c("correlation", "b"), estimand = c(b * v / sqrt(v * (b^2 * v + sigma_delta^2)), b))
}

# Answer strategies ----
estimate_rows <- function(inquiry, estimate, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate = estimate, std.error = std.error, p.value = NA_real_, conf.low = conf.low, conf.high = conf.high)
}

pearson <- function(data) estimate_rows("correlation", stats::cor(data$estimate_1, data$estimate_2))

moments_bootstrap <- function(data, boots = 200) {
  point <- moment_fit(data)
  by_cluster <- split(data, data$cluster)
  draws <- replicate(boots, moment_fit(dplyr::bind_rows(sample(by_cluster, length(by_cluster), replace = TRUE))))
  purrr::map(names(point), \(q) estimate_rows(q, point[[q]], stats::sd(draws[q, ], na.rm = TRUE),
    stats::quantile(draws[q, ], 0.025, na.rm = TRUE, names = FALSE), stats::quantile(draws[q, ], 0.975, na.rm = TRUE, names = FALSE))) |>
    dplyr::bind_rows()
}

# Diagnosands, over the simulations in which an estimate was made. `share_at_or_below_published` reads the facet's
# published correlation as a test: how often a draw's estimate is as low as the book's ----
cate_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand, na.rm = TRUE), mean_estimate = mean(estimate, na.rm = TRUE), median_estimate = median(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE), median_error = median(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  q05_estimate = quantile(estimate, 0.05, na.rm = TRUE), q95_estimate = quantile(estimate, 0.95, na.rm = TRUE),
  mean_ci_width = mean(conf.high - conf.low, na.rm = TRUE), failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the fitted model of the first facet; meta_diagnose_cates.R redesigns to each facet's own ----
facet <- facets[1]
pars <- published_pars[published_pars$facet == facet, ]
k <- NA_real_
se_scale <- 1
m <- pars$m
b <- pars$b
sigma_delta <- pars$sigma_delta
sd_cluster <- pars$sd_cluster
sd_within <- pars$sd_within
error_cor <- 1

cate_design <-
  declare_model(handler = draw_points, facet = facet, k = k, se_scale = se_scale, m = m, b = b, sigma_delta = sigma_delta, sd_cluster = sd_cluster, sd_within = sd_within, error_cor = error_cor) +
  declare_inquiry(handler = cate_inquiries, b = b, sigma_delta = sigma_delta, sd_cluster = sd_cluster, sd_within = sd_within) +
  declare_estimator(handler = label_estimator(pearson), label = "Pearson (the book's)") +
  declare_estimator(handler = label_estimator(moments_bootstrap), label = "Moments net of error covariance, cluster bootstrap")
