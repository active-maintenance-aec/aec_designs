# Offer-Westort, Coppock, and Green (2021), Study 1: adaptive ballot wording ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. The 1,000 respondents arrive in 10 batches of about 100 (the
# deposit's `batch`). For each topic (minimum wage: 10 wordings; right-to-work: 8 wordings) the
# first batch is assigned uniformly, and each later batch draws a wording with probability equal to
# its posterior probability of being the best arm, from a Beta(1, 1) prior on each wording's
# support and the cumulative successes and trials of the earlier batches (Thompson sampling,
# bandit::best_binomial_bandit_sim() as in the deposit's simulations). The paper's estimator is the
# inverse-probability-weighted mean of each wording (weights = 1 / the probability of the realized
# wording), with HC2 standard errors. The inquiries are each wording's mean support and the mean
# support of the best wording.

model <- "Sharp null"

# Thompson sampling, batch by batch ----
# No stock step runs an assignment whose probabilities depend on the outcomes revealed by earlier
# batches, so this one handler does. It reads the potential outcomes only to reveal each batch's
# outcomes to the sampler, as the survey did; the design's measurement step reveals the same
# outcomes again afterwards. Every random draw is a randomizr or bandit call.
thompson_ra <- function(data, assignment, outcome, arms, prob) {
  k <- length(arms)
  potential <- as.matrix(data[stringr::str_c(outcome, "_", assignment, "_", arms)])
  z <- integer(nrow(data))
  p_assigned <- numeric(nrow(data))
  successes <- trials <- numeric(k)
  for (b in sort(unique(data$batch))) {
    rows <- which(data$batch == b)
    p <- if (b == min(data$batch)) rep(1 / k, k) else as.numeric(bandit::best_binomial_bandit_sim(successes, trials))
    p <- p / sum(p)
    z_batch <- match(randomizr::simple_ra(length(rows), prob_each = p, conditions = arms), arms)
    y_batch <- potential[cbind(rows, z_batch)]
    successes <- successes + tabulate(z_batch[y_batch == 1], nbins = k)
    trials <- trials + tabulate(z_batch, nbins = k)
    z[rows] <- z_batch
    p_assigned[rows] <- p[z_batch]
  }
  data[[assignment]] <- factor(arms[z], levels = arms)
  data[[prob]] <- p_assigned
  data
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    mean_mw_p1_Y = mean(Y_mw_Z_mw_p1_Y), mean_mw_p1_N = mean(Y_mw_Z_mw_p1_N),
    mean_mw_p2_Y = mean(Y_mw_Z_mw_p2_Y), mean_mw_p2_N = mean(Y_mw_Z_mw_p2_N),
    mean_mw_p3_Y = mean(Y_mw_Z_mw_p3_Y), mean_mw_p3_N = mean(Y_mw_Z_mw_p3_N),
    mean_mw_p4_Y = mean(Y_mw_Z_mw_p4_Y), mean_mw_p4_N = mean(Y_mw_Z_mw_p4_N),
    mean_mw_p5_Y = mean(Y_mw_Z_mw_p5_Y), mean_mw_p5_N = mean(Y_mw_Z_mw_p5_N),
    best_mw = max(
      mean(Y_mw_Z_mw_p1_Y), mean(Y_mw_Z_mw_p1_N), mean(Y_mw_Z_mw_p2_Y), mean(Y_mw_Z_mw_p2_N), mean(Y_mw_Z_mw_p3_Y),
      mean(Y_mw_Z_mw_p3_N), mean(Y_mw_Z_mw_p4_Y), mean(Y_mw_Z_mw_p4_N), mean(Y_mw_Z_mw_p5_Y), mean(Y_mw_Z_mw_p5_N)
    ),
    mean_rtw_p1_CA = mean(Y_rtw_Z_rtw_p1_CA), mean_rtw_p1_BM = mean(Y_rtw_Z_rtw_p1_BM),
    mean_rtw_p2_CA = mean(Y_rtw_Z_rtw_p2_CA), mean_rtw_p2_BM = mean(Y_rtw_Z_rtw_p2_BM),
    mean_rtw_p3_CA = mean(Y_rtw_Z_rtw_p3_CA), mean_rtw_p3_BM = mean(Y_rtw_Z_rtw_p3_BM),
    mean_rtw_p4_CA = mean(Y_rtw_Z_rtw_p4_CA), mean_rtw_p4_BM = mean(Y_rtw_Z_rtw_p4_BM),
    best_rtw = max(
      mean(Y_rtw_Z_rtw_p1_CA), mean(Y_rtw_Z_rtw_p1_BM), mean(Y_rtw_Z_rtw_p2_CA), mean(Y_rtw_Z_rtw_p2_BM),
      mean(Y_rtw_Z_rtw_p3_CA), mean(Y_rtw_Z_rtw_p3_BM), mean(Y_rtw_Z_rtw_p4_CA), mean(Y_rtw_Z_rtw_p4_BM)
    )
  ) +
  declare_assignment(handler = thompson_ra, assignment = "Z_mw", outcome = "Y_mw", arms = !!arms_mw, prob = "prob_mw", label = "Thompson mw") +
  declare_assignment(handler = thompson_ra, assignment = "Z_rtw", outcome = "Y_rtw", arms = !!arms_rtw, prob = "prob_rtw", label = "Thompson rtw") +
  declare_measurement(
    Y_mw = reveal_outcomes(Y_mw ~ Z_mw),
    Y_rtw = reveal_outcomes(Y_rtw ~ Z_rtw)
  ) +
  declare_measurement(
    w_mw = 1 / prob_mw,
    w_rtw = 1 / prob_rtw
  ) +
  declare_measurement(
    Z_mw_best_first = forcats::fct_relevel(Z_mw, best_mw[1]),
    Z_rtw_best_first = forcats::fct_relevel(Z_rtw, best_rtw[1])
  ) +
  declare_estimator(Y_mw ~ 0 + Z_mw, .method = lm_robust, weights = w_mw, se_type = "HC2", label = "mw IPW",
    term = c("Z_mwp1_Y", "Z_mwp1_N", "Z_mwp2_Y", "Z_mwp2_N", "Z_mwp3_Y", "Z_mwp3_N", "Z_mwp4_Y", "Z_mwp4_N", "Z_mwp5_Y", "Z_mwp5_N"),
    inquiry = c("mean_mw_p1_Y", "mean_mw_p1_N", "mean_mw_p2_Y", "mean_mw_p2_N", "mean_mw_p3_Y", "mean_mw_p3_N", "mean_mw_p4_Y", "mean_mw_p4_N", "mean_mw_p5_Y", "mean_mw_p5_N")) +
  declare_estimator(Y_rtw ~ 0 + Z_rtw, .method = lm_robust, weights = w_rtw, se_type = "HC2", label = "rtw IPW",
    term = c("Z_rtwp1_CA", "Z_rtwp1_BM", "Z_rtwp2_CA", "Z_rtwp2_BM", "Z_rtwp3_CA", "Z_rtwp3_BM", "Z_rtwp4_CA", "Z_rtwp4_BM"),
    inquiry = c("mean_rtw_p1_CA", "mean_rtw_p1_BM", "mean_rtw_p2_CA", "mean_rtw_p2_BM", "mean_rtw_p3_CA", "mean_rtw_p3_BM", "mean_rtw_p4_CA", "mean_rtw_p4_BM")) +
  # The same regression with the true best wording as the reference level: its intercept is that
  # wording's IPW mean, with the same HC2 standard error and degrees of freedom as the arm mean.
  declare_estimator(Y_mw ~ Z_mw_best_first, .method = lm_robust, weights = w_mw, se_type = "HC2", term = "(Intercept)", inquiry = "best_mw", label = "best mw IPW") +
  declare_estimator(Y_rtw ~ Z_rtw_best_first, .method = lm_robust, weights = w_rtw, se_type = "HC2", term = "(Intercept)", inquiry = "best_rtw", label = "best rtw IPW")
