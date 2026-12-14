# Green et al. (2016), Experiment 3: the paper's randomization inference F test ----
# The paper's test of the joint null of no direct and no spillover effect: the F statistic for the
# two condition terms in the weighted regression with the past-vote covariates, compared with its
# distribution over the permutation matrix's columns (each column re-assigns the precincts, and the
# weights are re-computed from the deposit's probabilities of the new condition). The p-value is the
# share of columns whose F is at least the observed one. `ri_f_test()` takes `columns` so a
# diagnosis can use a subsample of the 10,000 columns.

ri_f_test <- function(data, z_matrix, adjacency, columns, outcome = "share",
                      covariates = c("obama_share_2012", "shannon_share_2009")) {
  keep <- rep(TRUE, nrow(data))
  y <- data[[outcome]][keep]
  x_cov <- cbind(1, as.matrix(data[keep, covariates]))
  f_stat <- function(treated, adjacent, w) {
    x_full <- cbind(x_cov, treated, adjacent)
    rss <- function(x) sum(w * stats::lm.wfit(x, y, w)$residuals^2)
    rss_restricted <- rss(x_cov)
    rss_full <- rss(x_full)
    ((rss_restricted - rss_full) / 2) / (rss_full / (length(y) - ncol(x_full)))
  }
  f_of <- function(z) {
    spill <- as.numeric(adjacency %*% z) > 0
    treated <- z == 1
    adjacent <- !treated & spill
    w <- ifelse(treated, 1 / data$prob_treated, ifelse(adjacent, 1 / data$prob_adjacent, 1 / data$prob_control))
    f_stat(treated[keep], adjacent[keep], w[keep])
  }
  observed <- f_of(as.numeric(data$arm == "Treated"))
  simulated <- vapply(columns, \(j) f_of(z_matrix[, j]), numeric(1))
  c(f_observed = observed, p_value = mean(simulated >= observed))
}
