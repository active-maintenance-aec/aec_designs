# Offer-Westort, Coppock, and Green (2021), Study 2: a model in which the best encouragement changes ----
# Sourced by drift_diagnose.R after data.R. design.R, schedules.R, and variations.R are not edited.
# The control-augmented sampler pools every earlier batch into one posterior per arm, which is
# right when an encouragement's effect does not depend on when a respondent arrives. This
# declaration changes the model: within each party the leading encouragement switches partway
# through the arrivals. Every arm starts at the party's observed weighted control mean on each
# of the three items. Before the changepoint the early encouragement (the lottery, the one the
# ex ante models of schedules.R raise) is higher by `effect` on every item; after it the late
# encouragement (accuracy) is higher by `effect` and the lottery is back at the control level.
# `changepoint` is the share of a party's arrivals before the switch; at 1 there is no switch
# and the model is the ex ante lottery model with the control level in place of the control
# arm's imputed outcomes.
# The data strategy is the one variations.R declares: `n` respondents resampled within party, in
# 10 equal batches per party, under the control-augmented Thompson sampler or static uniform
# assignment. The answer strategy keeps the paper's stacked inverse-probability-weighted
# regression and adds the same regression among the second half of the batches, plus the
# encouragement a researcher would carry forward (the one with the highest posterior
# probability of being best after the last batch, from the pooled successes and trials).

set.seed(343)

# The latent schedule: one draw per respondent and item, in arrival order within party ----
# A respondent answers an item accurately under an arm when the draw falls below that arm's
# level at the respondent's arrival, so the potential outcomes are built inside the design,
# after the resampled respondents are put back in arrival order. Within a party the draws are
# evenly spaced values on (0, 1) in random order, so the share below the control level is the
# control level to within 1 over twice the party's size. The three items' draws are independent.
# The late encouragement is accuracy: the runner-up among Democrats in the data, and the same
# arm is used for Republicans so the two parties run one model.
control_levels <-
  dat |>
  filter(Z == "control") |>
  summarize(across(all_of(outcomes), \(y) weighted.mean(y, weights), .names = "base_{.col}"), .by = pid)

latent <-
  dat |>
  arrange(pid, batch, unit) |>
  mutate(arrival = row_number(), across(all_of(outcomes), \(y) (sample(n()) - 0.5) / n(), .names = "u_{.col}"), .by = pid) |>
  select(pid, arrival, starts_with("u_")) |>
  left_join(control_levels, by = "pid")

resample_by_party <- function(data, N) {
  n_democrat <- round(N * mean(data$pid == "democrat"))
  rows <- c(
    sample(which(data$pid == "democrat"), n_democrat, replace = TRUE),
    sample(which(data$pid == "republican"), N - n_democrat, replace = TRUE)
  )
  data[rows, ]
}

drift_outcomes <- function(data, outcomes, arms, early, late) {
  for (arm in arms) {
    raised <- (arm == early & !data$after) | (arm == late & data$after)
    for (y in outcomes) {
      level <- data[[stringr::str_c("base_", y)]] + data$effect * raised
      data[[stringr::str_c(y, "_Z_", arm)]] <- as.integer(data[[stringr::str_c("u_", y)]] < level)
    }
    data[[stringr::str_c("Y_bar_Z_", arm)]] <- rowMeans(data[stringr::str_c(outcomes, "_Z_", arm)])
  }
  data
}

# The control-augmented sampler, batch by batch within party: variations.R's handler, unchanged ----
control_augmented_ra <- function(data, assignment, outcomes, arms, control, prob) {
  k <- length(arms)
  cn <- match(control, arms)
  reward <- Reduce(`+`, lapply(outcomes, \(y) as.matrix(data[stringr::str_c(y, "_", assignment, "_", arms)])))
  z <- integer(nrow(data))
  p_assigned <- numeric(nrow(data))
  for (party in unique(data$pid)) {
    successes <- trials <- numeric(k)
    batch_trials <- 3 * sum(data$pid == party) / length(unique(data$batch[data$pid == party]))
    for (b in sort(unique(data$batch[data$pid == party]))) {
      rows <- which(data$pid == party & data$batch == b)
      if (b == min(data$batch[data$pid == party]) || !data$adaptive[1]) {
        p <- rep(1 / k, k)
      } else {
        pn <- bandit::best_binomial_bandit(successes, trials)
        top_up <- min(max((trials[which.max(pn)] - trials[cn]) / batch_trials, 0), 0.9)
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

# Effects of the early and late encouragements, over all batches or the second half ----
# The paper's estimator (the three items stacked, lm_robust on the arm indicators, weights 1 /
# the recorded probability, CR2 clustered on the respondent) for one party, restricted to the
# rows asked for. An encouragement with no respondent among those rows has no estimate, and its
# row is returned as NA so the share of such runs can be counted.
encouragement_effects <- function(data, party, encouragements, second_half) {
  rows <- dplyr::filter(data, pid == party, !second_half | batch > max(batch) / 2)
  rows$Z <- forcats::fct_drop(rows$Z)
  stacked <- tidyr::pivot_longer(rows, c(Y_deficit, Y_unemp, Y_nfi), names_to = "out", values_to = "Y")
  fit <- estimatr::lm_robust(Y ~ Z, data = stacked, clusters = id, weights = w, se_type = "CR2")
  tibble::tibble(term = stringr::str_c("Z", encouragements)) |>
    dplyr::left_join(estimatr::tidy(fit), by = "term") |>
    dplyr::select(term, estimate, std.error, statistic, p.value, conf.low, conf.high, df)
}

# The encouragement carried forward, and where the last batch went ----
# Rows: whether the encouragement with the highest posterior probability of being best is the
# early or the late one, and the share of the party's last batch assigned to each and to the
# control. The rule is the sampler's own (Beta(1, 1) priors on the per-item success rate,
# successes and trials pooled over batches), applied to the static design's data too.
carried_forward <- function(data, party, arms, control, early, late) {
  rows <- dplyr::filter(data, pid == party)
  z <- as.integer(rows$Z)
  successes <- vapply(seq_along(arms), \(j) sum((rows$Y_deficit + rows$Y_unemp + rows$Y_nfi)[z == j]), numeric(1))
  trials <- 3 * tabulate(z, nbins = length(arms))
  pn <- bandit::best_binomial_bandit(successes, trials)
  pn[arms == control] <- -Inf
  chosen <- arms[which.max(pn)]
  last <- rows$Z[rows$batch == max(rows$batch)]
  tibble::tibble(
    term = c("chosen_early", "chosen_late", "last_batch_early", "last_batch_late", "last_batch_control"),
    estimate = c(chosen == early, chosen == late, mean(last == early), mean(last == late), mean(last == control))
  )
}

effect <- 0.1
changepoint <- 0.5
n <- 2657
adaptive <- TRUE
batches <- 10

drift <-
  declare_model(data = latent, N = n, handler = resample_by_party) +
  declare_step(dplyr::arrange, pid, arrival) +
  declare_measurement(
    id = seq_len(N),
    position = ave(seq_len(N), pid, FUN = \(i) seq_along(i) / length(i)),
    batch = ceiling(batches * position),
    after = position > changepoint,
    effect = effect,
    adaptive = adaptive
  ) +
  declare_step(handler = drift_outcomes, outcomes = !!outcomes, arms = !!arms, early = "lottery", late = "accuracy", label = "outcomes") +
  declare_inquiry(
    democrat_early_all = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "democrat"]),
    democrat_late_all = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "democrat"]),
    democrat_early_second_half = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "democrat" & batch > batches / 2]),
    democrat_late_second_half = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "democrat" & batch > batches / 2]),
    republican_early_all = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "republican"]),
    republican_late_all = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "republican"]),
    republican_early_second_half = mean((Y_bar_Z_lottery - Y_bar_Z_control)[pid == "republican" & batch > batches / 2]),
    republican_late_second_half = mean((Y_bar_Z_accuracy - Y_bar_Z_control)[pid == "republican" & batch > batches / 2])
  ) +
  declare_assignment(handler = control_augmented_ra, assignment = "Z", outcomes = !!outcomes, arms = !!arms, control = "control",
    prob = "prob", label = "Control-augmented Thompson") +
  declare_measurement(
    Y_deficit = reveal_outcomes(Y_deficit ~ Z),
    Y_unemp = reveal_outcomes(Y_unemp ~ Z),
    Y_nfi = reveal_outcomes(Y_nfi ~ Z)
  ) +
  declare_measurement(w = 1 / prob) +
  declare_estimator(handler = label_estimator(encouragement_effects), party = "democrat", encouragements = !!c("lottery", "accuracy"), second_half = FALSE,
    inquiry = c("democrat_early_all", "democrat_late_all"), label = "democrat all batches") +
  declare_estimator(handler = label_estimator(encouragement_effects), party = "democrat", encouragements = !!c("lottery", "accuracy"), second_half = TRUE,
    inquiry = c("democrat_early_second_half", "democrat_late_second_half"), label = "democrat second half") +
  declare_estimator(handler = label_estimator(encouragement_effects), party = "republican", encouragements = !!c("lottery", "accuracy"), second_half = FALSE,
    inquiry = c("republican_early_all", "republican_late_all"), label = "republican all batches") +
  declare_estimator(handler = label_estimator(encouragement_effects), party = "republican", encouragements = !!c("lottery", "accuracy"), second_half = TRUE,
    inquiry = c("republican_early_second_half", "republican_late_second_half"), label = "republican second half") +
  declare_estimator(handler = label_estimator(carried_forward), party = "democrat", arms = !!arms, control = "control", early = "lottery", late = "accuracy",
    label = "democrat carried forward") +
  declare_estimator(handler = label_estimator(carried_forward), party = "republican", arms = !!arms, control = "control", early = "lottery", late = "accuracy",
    label = "republican carried forward")
