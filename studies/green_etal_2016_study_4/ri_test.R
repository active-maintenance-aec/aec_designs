# Green et al. (2016), Experiment 4: the randomization tests ----
# At each column of the permutation matrix (each re-assigns the districts; the weights are
# re-computed from the deposit's probabilities of each district's new condition) the published
# weighted regression with the past-vote covariates is re-fit. Three tests share the loop: the
# paper's joint F of the two condition terms (p is the share of columns whose F is at least the
# observed one), and a two-sided test of each term (p is the share of columns whose |coefficient|
# is at least the observed one), all under the sharp null of no effect on any district. `columns`
# lets a diagnosis use a subsample of the 10,000. `recompute_weights = FALSE` holds every column at
# the observed assignment's weights, which is wrong and exists only as the seeded failure of the gate.

ri_terms_test <- function(data, z_matrix, adjacency, columns, outcome = "share", recompute_weights = TRUE,
                          covariates = c("GOVP2010", "USPP2008", "GOVP2006", "USPP2004", "GOVP2002", "USPP2000")) {
  keep <- rep(TRUE, nrow(data))
  y <- data[[outcome]][keep]
  x_cov <- cbind(1, as.matrix(data[keep, covariates]))
  df_residual <- length(y) - ncol(x_cov) - 2
  weights_of <- function(treated, adjacent) ifelse(treated, 1 / data$prob_treated, ifelse(adjacent, 1 / data$prob_adjacent, 1 / data$prob_control))
  observed_treated <- data$arm == "Treated"
  observed_weights <- weights_of(observed_treated, data$arm == "Adjacent")
  statistics_of <- function(z) {
    treated <- z == 1
    adjacent <- !treated & as.numeric(adjacency %*% z) > 0
    w <- (if (recompute_weights) weights_of(treated, adjacent) else observed_weights)[keep]
    full <- stats::lm.wfit(cbind(x_cov, treated[keep], adjacent[keep]), y, w)
    rss_full <- sum(w * full$residuals^2)
    rss_restricted <- sum(w * stats::lm.wfit(x_cov, y, w)$residuals^2)
    b <- full$coefficients[ncol(x_cov) + 1:2]
    c(f = ((rss_restricted - rss_full) / 2) / (rss_full / df_residual), treated = b[[1]], adjacent = b[[2]])
  }
  observed <- statistics_of(as.numeric(observed_treated))
  simulated <- vapply(columns, \(j) statistics_of(z_matrix[, j]), numeric(3))
  c(
    f_observed = observed[["f"]], p_value = mean(simulated["f", ] >= observed[["f"]]),
    b_treated = observed[["treated"]], p_treated = mean(abs(simulated["treated", ]) >= abs(observed[["treated"]])),
    b_adjacent = observed[["adjacent"]], p_adjacent = mean(abs(simulated["adjacent", ]) >= abs(observed[["adjacent"]]))
  )
}
