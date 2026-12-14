# Offer-Westort, Coppock, and Green (2021), Study 2: a control-augmented bandit ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. The 2,657 Democrats and Republicans arrive in 10 batches
# (the deposit's `batch`), each party's respondents in a batch being the realized count. Within each
# party the first batch is assigned uniformly to the control and five encouragements. Each later
# batch is assigned by the control-augmented Thompson sampler of the deposit's utils.R
# (ca_sampling_probs()): the posterior probability that each arm is best comes from a Beta(1, 1)
# prior on its per-item success rate and the cumulative successes (the three outcomes summed) and
# trials (three per respondent) of the earlier batches; the control then gets the uniform 1/6 plus a
# top-up toward the best arm's cumulative trials, of at most 0.9 of the batch, and the five
# encouragements share the rest in proportion to their posterior probabilities. The paper's
# estimator stacks the three outcomes (one row per respondent and outcome), regresses the outcome
# on the arm with weights equal to 1 over the assignment probability, and clusters on the
# respondent (CR2), separately by party, with and without seven pre-treatment covariates. The
# inquiries are each encouragement's average effect against the control on the mean of the
# three outcomes, by party.

model <- "Sharp null"

# The control-augmented sampler, batch by batch within party ----
# No stock step runs an assignment whose probabilities depend on the outcomes revealed by earlier
# batches, so this one handler does. It reads the potential outcomes only to reveal each batch's
# outcomes to the sampler, as the survey did; the design's measurement steps reveal the same
# outcomes again afterwards. Every random draw is a randomizr call; the posterior comes from the
# bandit package.
control_augmented_ra <- function(data, assignment, outcomes, arms, control, batch_trials, prob) {
  k <- length(arms)
  cn <- match(control, arms)
  reward <- Reduce(`+`, lapply(outcomes, \(y) as.matrix(data[stringr::str_c(y, "_", assignment, "_", arms)])))
  z <- integer(nrow(data))
  p_assigned <- numeric(nrow(data))
  for (party in unique(data$pid)) {
    successes <- trials <- numeric(k)
    for (b in sort(unique(data$batch[data$pid == party]))) {
      rows <- which(data$pid == party & data$batch == b)
      if (b == min(data$batch[data$pid == party])) {
        p <- rep(1 / k, k)
      } else {
        pn <- bandit::best_binomial_bandit(successes, trials)
        top_up <- min(max((trials[which.max(pn)] - trials[cn]) / batch_trials[[party]], 0), 0.9)
        p <- numeric(k)
        p[cn] <- (1 - top_up) / k + top_up
        p[-cn] <- pn[-cn] / sum(pn[-cn]) * ((k - 1) / k) * (1 - top_up)
      }
      z_batch <- match(randomizr::simple_ra(length(rows), prob_each = p, conditions = arms), arms)
      y_batch <- reward[cbind(rows, z_batch)]
      successes <- successes + vapply(seq_len(k), \(j) sum(y_batch[z_batch == j]), numeric(1))
      trials <- trials + 3 * tabulate(z_batch, nbins = k)
      z[rows] <- z_batch
      p_assigned[rows] <- p[z_batch]
    }
  }
  data[[assignment]] <- factor(arms[z], levels = arms)
  data[[prob]] <- p_assigned
  data
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate_democrat_lottery = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_accuracy = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_google = mean((Y_bar_Z_google - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_direction = mean((Y_bar_Z_direction - Y_bar_Z_control)[pid == "democrat"]),
    ate_democrat_extratime = mean((Y_bar_Z_extratime - Y_bar_Z_control)[pid == "democrat"]),
    ate_republican_lottery = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_accuracy = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_google = mean((Y_bar_Z_google - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_direction = mean((Y_bar_Z_direction - Y_bar_Z_control)[pid == "republican"]),
    ate_republican_extratime = mean((Y_bar_Z_extratime - Y_bar_Z_control)[pid == "republican"])
  ) +
  declare_assignment(handler = control_augmented_ra, assignment = "Z", outcomes = !!outcomes, arms = !!arms, control = "control",
    batch_trials = !!set_names(batch_trials$batch_trials, batch_trials$pid), prob = "prob", label = "Control-augmented Thompson") +
  declare_measurement(
    Y_deficit = reveal_outcomes(Y_deficit ~ Z),
    Y_unemp = reveal_outcomes(Y_unemp ~ Z),
    Y_nfi = reveal_outcomes(Y_nfi ~ Z),
    label = "reveal"
  ) +
  declare_measurement(w = 1 / prob, label = "weights") +
  # One row per respondent and outcome, the paper's stacked regression
  declare_measurement(handler = \(data) tidyr::pivot_longer(data, c(Y_deficit, Y_unemp, Y_nfi), names_to = "out", values_to = "Y"), label = "stacked") +
  declare_estimator(Y ~ Z, .method = lm_robust, clusters = id, weights = w, se_type = "CR2", subset = pid == "democrat",
    label = "Democrats IPW", term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_democrat_lottery", "ate_democrat_accuracy", "ate_democrat_google", "ate_democrat_direction", "ate_democrat_extratime")) +
  declare_estimator(Y ~ Z, .method = lm_robust, clusters = id, weights = w, se_type = "CR2", subset = pid == "republican",
    label = "Republicans IPW", term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_republican_lottery", "ate_republican_accuracy", "ate_republican_google", "ate_republican_direction", "ate_republican_extratime")) +
  declare_estimator(Y ~ Z + follow_pol_pre + race_pre + educ_5_pre + female_pre + age_pre + pid_7_pre + ideo_7_pre, .method = lm_robust,
    clusters = id, weights = w, se_type = "CR2", subset = pid == "democrat", label = "Democrats IPW adjusted",
    term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_democrat_lottery", "ate_democrat_accuracy", "ate_democrat_google", "ate_democrat_direction", "ate_democrat_extratime")) +
  declare_estimator(Y ~ Z + follow_pol_pre + race_pre + educ_5_pre + female_pre + age_pre + pid_7_pre + ideo_7_pre, .method = lm_robust,
    clusters = id, weights = w, se_type = "CR2", subset = pid == "republican", label = "Republicans IPW adjusted",
    term = c("Zlottery", "Zaccuracy", "Zgoogle", "Zdirection", "Zextratime"),
    inquiry = c("ate_republican_lottery", "ate_republican_accuracy", "ate_republican_google", "ate_republican_direction", "ate_republican_extratime"))
