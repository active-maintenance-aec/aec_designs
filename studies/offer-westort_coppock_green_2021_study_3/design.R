# Offer-Westort, Coppock, and Green (2021), Study 3: an adaptive conjoint and its static counterpart ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. The 3,916 task rows are the two arms' 1,958 each (979
# respondents with two rows), in 10 batches (the deposit's `batch`, about 196 rows). A task's profile
# is one of 192 (4 x 3 x 4 x 4 attribute levels, coded 1 to 192 with the first attribute varying
# fastest). The static arm draws every task's profile uniformly. The adaptive arm draws batch 1
# uniformly and each later batch's tasks independently from the posterior probability that each
# profile is best, under an additive probit on the four attributes (flat prior, MCMCpack::MCMCprobit)
# fitted to all earlier batches of the arm; the probability is bandit::prob_winner() on the
# posterior draws of each profile's latent mean. The paper's estimator is the same additive probit
# fitted to a whole arm: its posterior probability that each profile is best, summarized here by
# the profile with the highest probability and its posterior mean success probability with a 95
# percent credible interval. The inquiries are the best profile's success probability and whether
# the chosen profile is the best one.

model <- "Sharp null"
# MCMC draws per fit (the survey's refits used 1e5; 2,000 keeps a simulation near two seconds)
n_mcmc <- 2000

# The additive-probit Thompson sampler, batch by batch within arm ----
# No stock step runs an assignment whose probabilities depend on the outcomes revealed by earlier
# batches, so this one handler does, for both arms (the static arm just draws uniformly). It reads
# the potential outcomes only to reveal each batch's outcomes to the sampler; the design's
# measurement step reveals the same outcomes again afterwards. The posterior is refitted from
# scratch each batch, as the survey's was. Every random draw is a randomizr, MCMCpack, or bandit call.
conjoint_ra <- function(data, n_mcmc, prob) {
  levels_of <- list(Z_1 = 4, Z_2 = 3, Z_3 = 4, Z_4 = 4)
  codes <- function(profile) {
    data.frame(
      Z_1 = factor((profile - 1) %% 4 + 1, levels = 1:4), Z_2 = factor(((profile - 1) %/% 4) %% 3 + 1, levels = 1:3),
      Z_3 = factor(((profile - 1) %/% 12) %% 4 + 1, levels = 1:4), Z_4 = factor((profile - 1) %/% 48 + 1, levels = 1:4)
    )
  }
  grid <- codes(1:192)
  profile_matrix <- stats::model.matrix(~ Z_1 + Z_2 + Z_3 + Z_4, data = grid)
  potential <- as.matrix(data[stringr::str_c("Y_profile_", 1:192)])
  chosen <- integer(nrow(data))
  p_assigned <- numeric(nrow(data))
  for (arm in unique(as.character(data$arm))) {
    seen <- integer(0)
    y_seen <- numeric(0)
    for (b in sort(unique(data$batch[data$arm == arm]))) {
      rows <- which(data$arm == arm & data$batch == b)
      if (arm == "static" || b == min(data$batch[data$arm == arm])) {
        p <- rep(1 / 192, 192)
      } else {
        fit_data <- cbind(codes(seen), y = y_seen)
        fit <- MCMCpack::MCMCprobit(y ~ Z_1 + Z_2 + Z_3 + Z_4, data = fit_data, mcmc = n_mcmc, verbose = 0)
        p <- as.numeric(bandit::prob_winner(fit %*% t(profile_matrix)))
        p <- p / sum(p)
      }
      z_batch <- match(randomizr::simple_ra(length(rows), prob_each = p, conditions = 1:192), 1:192)
      chosen[rows] <- z_batch
      p_assigned[rows] <- p[z_batch]
      seen <- c(seen, z_batch)
      y_seen <- c(y_seen, potential[cbind(rows, z_batch)])
    }
  }
  data$profile <- chosen
  data[[prob]] <- p_assigned
  data
}

# The paper's estimator, one arm: the additive probit's posterior ----
# Rows: the posterior mean success probability of the profile with the highest posterior
# probability of being best (the estimate, with the posterior SD and a 95 percent credible interval);
# and two oracle diagnostics that no analyst could compute, read from the completed schedule when it
# is present: the true success probability of the chosen profile, and whether it is the best profile.
probit_estimator <- function(data, arm_name, n_mcmc) {
  d <- data[data$arm == arm_name, ]
  code <- function(profile) {
    data.frame(
      Z_1 = factor((profile - 1) %% 4 + 1, levels = 1:4), Z_2 = factor(((profile - 1) %/% 4) %% 3 + 1, levels = 1:3),
      Z_3 = factor(((profile - 1) %/% 12) %% 4 + 1, levels = 1:4), Z_4 = factor((profile - 1) %/% 48 + 1, levels = 1:4)
    )
  }
  profile_matrix <- stats::model.matrix(~ Z_1 + Z_2 + Z_3 + Z_4, data = code(1:192))
  fit <- MCMCpack::MCMCprobit(Y ~ Z_1 + Z_2 + Z_3 + Z_4, data = cbind(code(d$profile), Y = d$Y), mcmc = n_mcmc, verbose = 0)
  post <- fit %*% t(profile_matrix)
  probs <- as.numeric(bandit::prob_winner(post))
  chosen <- which.max(probs)
  success <- stats::pnorm(post[, chosen])
  potential <- stringr::str_c("Y_profile_", 1:192)
  oracle <- if (all(potential %in% names(d))) colMeans(as.matrix(d[potential])) else rep(NA_real_, 192)
  data.frame(
    term = c("posterior mean", "oracle value", "oracle chosen is best"),
    estimate = c(mean(success), oracle[chosen], as.numeric(oracle[chosen] >= max(oracle) - 1e-12)),
    std.error = c(stats::sd(success), NA, NA),
    conf.low = c(stats::quantile(success, 0.025), NA, NA),
    conf.high = c(stats::quantile(success, 0.975), NA, NA),
    p.value = NA_real_,
    chosen = chosen,
    prob_best = probs[chosen]
  )
}

# The alternative: an additive linear probability model, clustered on the respondent ----
# The profile with the highest predicted success probability, its prediction and a 95 percent
# confidence interval (delta method, CR2), and the same two oracle rows.
lpm_estimator <- function(data, arm_name) {
  d <- data[data$arm == arm_name, ]
  code <- function(profile) {
    data.frame(
      Z_1 = factor((profile - 1) %% 4 + 1, levels = 1:4), Z_2 = factor(((profile - 1) %/% 4) %% 3 + 1, levels = 1:3),
      Z_3 = factor(((profile - 1) %/% 12) %% 4 + 1, levels = 1:4), Z_4 = factor((profile - 1) %/% 48 + 1, levels = 1:4)
    )
  }
  grid <- code(1:192)
  fit <- estimatr::lm_robust(Y ~ Z_1 + Z_2 + Z_3 + Z_4, data = cbind(code(d$profile), Y = d$Y), clusters = d$rid, se_type = "CR2")
  predicted <- stats::predict(fit, newdata = grid, se.fit = TRUE, interval = "confidence")
  chosen <- which.max(predicted$fit[, "fit"])
  potential <- stringr::str_c("Y_profile_", 1:192)
  oracle <- if (all(potential %in% names(d))) colMeans(as.matrix(d[potential])) else rep(NA_real_, 192)
  data.frame(
    term = c("predicted value", "oracle value", "oracle chosen is best"),
    estimate = c(predicted$fit[chosen, "fit"], oracle[chosen], as.numeric(oracle[chosen] >= max(oracle) - 1e-12)),
    std.error = c(predicted$se.fit[chosen], NA, NA),
    conf.low = c(predicted$fit[chosen, "lwr"], NA, NA),
    conf.high = c(predicted$fit[chosen, "upr"], NA, NA),
    p.value = NA_real_,
    chosen = chosen
  )
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    best_value_adaptive = best_value_adaptive[1],
    best_value_static = best_value_static[1],
    chosen_is_best = 1
  ) +
  declare_assignment(handler = conjoint_ra, n_mcmc = !!n_mcmc, prob = "prob", label = "Additive-probit Thompson sampling") +
  declare_measurement(Y = reveal_outcomes(Y ~ profile), label = "reveal") +
  declare_estimator(handler = label_estimator(probit_estimator), arm_name = "adaptive", n_mcmc = !!n_mcmc, label = "Probit, adaptive arm",
    term = c("posterior mean", "oracle value", "oracle chosen is best"), inquiry = c("best_value_adaptive", "best_value_adaptive", "chosen_is_best")) +
  declare_estimator(handler = label_estimator(probit_estimator), arm_name = "static", n_mcmc = !!n_mcmc, label = "Probit, static arm",
    term = c("posterior mean", "oracle value", "oracle chosen is best"), inquiry = c("best_value_static", "best_value_static", "chosen_is_best")) +
  declare_estimator(handler = label_estimator(lpm_estimator), arm_name = "adaptive", label = "Linear probability, adaptive arm",
    term = c("predicted value", "oracle value", "oracle chosen is best"), inquiry = c("best_value_adaptive", "best_value_adaptive", "chosen_is_best")) +
  declare_estimator(handler = label_estimator(lpm_estimator), arm_name = "static", label = "Linear probability, static arm",
    term = c("predicted value", "oracle value", "oracle chosen is best"), inquiry = c("best_value_static", "best_value_static", "chosen_is_best"))
