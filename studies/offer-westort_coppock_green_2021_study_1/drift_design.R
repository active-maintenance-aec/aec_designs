# Offer-Westort, Coppock, and Green (2021), Study 1: a model in which the best wording changes ----
# Sourced by drift_diagnose.R after data.R. design.R and variations.R are not edited.
# Thompson sampling pools every earlier batch into one posterior per wording, which is right when
# a wording's support does not depend on when a respondent arrives. This declaration changes the
# model: support for two wordings of each topic switches partway through the arrivals. Every
# wording starts at the reference wording's observed weighted mean. Before the changepoint the
# early wording (the one the ex ante models raise) is higher by
# `effect`; after it the late wording is higher by `effect` and the early
# wording is back at the reference level. `changepoint` is the share of arrivals before the
# switch; at 1 there is no switch and the model is the ex ante model of schedules.R.
# The data strategy is the one variations.R declares: `n` respondents in 10 equal batches,
# Thompson sampling or static uniform assignment. The answer strategy keeps the paper's
# inverse-probability-weighted means and adds the same means among the second half of the batches,
# plus the wording a researcher would carry forward (the one with the highest posterior
# probability of being best after the last batch, from the pooled successes and trials).

set.seed(343)

# The two wordings and the reference level of each topic ----
# The early wording is the one the ex ante models of schedules.R raise (the wording with the
# highest plain mean). The late wording is the wording with the highest weighted mean, which in
# both topics is the same proposal with the other suffix. The reference level is the first
# wording's weighted mean, as in the ex ante models.
drift_arms <- list(
  mw = list(early = "p3_N", late = "p3_Y", base = weighted.mean(dat$Y_mw[dat$Z_mw == arms_mw[1]], dat$weights_mw[dat$Z_mw == arms_mw[1]])),
  rtw = list(early = "p4_BM", late = "p4_CA", base = weighted.mean(dat$Y_rtw[dat$Z_rtw == arms_rtw[1]], dat$weights_rtw[dat$Z_rtw == arms_rtw[1]]))
)

# The latent schedule: one draw per respondent and topic, in arrival order ----
# A respondent supports a wording when the draw falls below that wording's support at the
# respondent's arrival, so the potential outcomes are built inside the design, after the
# resampled respondents are put back in arrival order. The draws are the 1,000 evenly spaced
# values on (0, 1) in random order, so the share below the reference level is the reference
# level to within 1 / 2,000.
latent <-
  dat |>
  arrange(batch, unit) |>
  transmute(arrival = row_number(), u_mw = (sample(n()) - 0.5) / n(), u_rtw = (sample(n()) - 0.5) / n())

drift_outcomes <- function(data, topic, arms, early, late, base) {
  u <- data[[stringr::str_c("u_", topic)]]
  for (arm in arms) {
    support <- base + data$effect * ((arm == early & !data$after) | (arm == late & data$after))
    data[[stringr::str_c("Y_", topic, "_Z_", topic, "_", arm)]] <- as.integer(u < support)
  }
  data
}

# Thompson sampling, batch by batch: variations.R's handler, unchanged ----
thompson_ra <- function(data, assignment, outcome, arms, prob) {
  k <- length(arms)
  potential <- as.matrix(data[stringr::str_c(outcome, "_", assignment, "_", arms)])
  z <- integer(nrow(data))
  p_assigned <- numeric(nrow(data))
  successes <- trials <- numeric(k)
  for (b in sort(unique(data$batch))) {
    rows <- which(data$batch == b)
    p <- if (b == min(data$batch) || !data$adaptive[1]) rep(1 / k, k) else as.numeric(bandit::best_binomial_bandit_sim(successes, trials))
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

# Weighted means of the early and late wordings, over all batches or the second half ----
# The paper's estimator (lm_robust on the wording indicators, weights 1 / the recorded
# probability, HC2) restricted to the rows asked for. A wording with no respondent among those
# rows has no estimate, and the row is returned as NA so the share of such runs can be counted.
wording_means <- function(data, topic, wordings, second_half) {
  rows <- if (second_half) dplyr::filter(data, batch > max(batch) / 2) else data
  rows$Z <- forcats::fct_drop(rows[[stringr::str_c("Z_", topic)]])
  rows$Y <- rows[[stringr::str_c("Y_", topic)]]
  rows$w <- 1 / rows[[stringr::str_c("prob_", topic)]]
  # When the bandit sends every one of these rows to one wording, the regression is that wording's mean alone.
  one_wording <- nlevels(rows$Z) == 1
  fit <- if (one_wording) estimatr::lm_robust(Y ~ 1, data = rows, weights = w, se_type = "HC2") else estimatr::lm_robust(Y ~ 0 + Z, data = rows, weights = w, se_type = "HC2")
  estimates <- estimatr::tidy(fit)
  if (one_wording) estimates$term <- stringr::str_c("Z", levels(rows$Z))
  tibble::tibble(term = stringr::str_c("Z", wordings)) |>
    dplyr::left_join(estimates, by = "term") |>
    dplyr::select(term, estimate, std.error, statistic, p.value, conf.low, conf.high, df)
}

# The wording carried forward, and where the last batch went ----
# Rows: whether the wording with the highest posterior probability of being best is the early or
# the late wording, and the share of the last batch assigned to each. The rule is the bandit's own
# (Beta(1, 1) priors, pooled successes and trials), applied to the static design's data too.
carried_forward <- function(data, topic, arms, early, late) {
  z <- data[[stringr::str_c("Z_", topic)]]
  y <- data[[stringr::str_c("Y_", topic)]]
  successes <- tabulate(as.integer(z)[y == 1], nbins = length(arms))
  trials <- tabulate(as.integer(z), nbins = length(arms))
  chosen <- arms[which.max(as.numeric(bandit::best_binomial_bandit_sim(successes, trials)))]
  last <- z[data$batch == max(data$batch)]
  tibble::tibble(
    term = c("chosen_early", "chosen_late", "last_batch_early", "last_batch_late"),
    estimate = c(chosen == early, chosen == late, mean(last == early), mean(last == late))
  )
}

effect <- 0.1
changepoint <- 0.5
n <- 1000
adaptive <- TRUE
batches <- 10

drift <-
  declare_model(data = latent, N = n, handler = resample_data) +
  declare_step(dplyr::arrange, arrival) +
  declare_measurement(
    batch = ceiling(batches * seq_len(N) / N),
    after = seq_len(N) / N > changepoint,
    effect = effect,
    adaptive = adaptive
  ) +
  declare_step(handler = drift_outcomes, topic = "mw", arms = !!arms_mw, early = !!drift_arms$mw$early, late = !!drift_arms$mw$late, base = !!drift_arms$mw$base, label = "outcomes mw") +
  declare_step(handler = drift_outcomes, topic = "rtw", arms = !!arms_rtw, early = !!drift_arms$rtw$early, late = !!drift_arms$rtw$late, base = !!drift_arms$rtw$base, label = "outcomes rtw") +
  declare_inquiry(
    mw_early_all = mean(.data[[!!str_c("Y_mw_Z_mw_", drift_arms$mw$early)]]),
    mw_late_all = mean(.data[[!!str_c("Y_mw_Z_mw_", drift_arms$mw$late)]]),
    mw_early_second_half = mean(.data[[!!str_c("Y_mw_Z_mw_", drift_arms$mw$early)]][batch > batches / 2]),
    mw_late_second_half = mean(.data[[!!str_c("Y_mw_Z_mw_", drift_arms$mw$late)]][batch > batches / 2]),
    rtw_early_all = mean(.data[[!!str_c("Y_rtw_Z_rtw_", drift_arms$rtw$early)]]),
    rtw_late_all = mean(.data[[!!str_c("Y_rtw_Z_rtw_", drift_arms$rtw$late)]]),
    rtw_early_second_half = mean(.data[[!!str_c("Y_rtw_Z_rtw_", drift_arms$rtw$early)]][batch > batches / 2]),
    rtw_late_second_half = mean(.data[[!!str_c("Y_rtw_Z_rtw_", drift_arms$rtw$late)]][batch > batches / 2])
  ) +
  declare_assignment(handler = thompson_ra, assignment = "Z_mw", outcome = "Y_mw", arms = !!arms_mw, prob = "prob_mw", label = "Thompson mw") +
  declare_assignment(handler = thompson_ra, assignment = "Z_rtw", outcome = "Y_rtw", arms = !!arms_rtw, prob = "prob_rtw", label = "Thompson rtw") +
  declare_measurement(
    Y_mw = reveal_outcomes(Y_mw ~ Z_mw),
    Y_rtw = reveal_outcomes(Y_rtw ~ Z_rtw)
  ) +
  declare_estimator(handler = label_estimator(wording_means), topic = "mw", wordings = !!c(drift_arms$mw$early, drift_arms$mw$late), second_half = FALSE,
    inquiry = c("mw_early_all", "mw_late_all"), label = "mw all batches") +
  declare_estimator(handler = label_estimator(wording_means), topic = "mw", wordings = !!c(drift_arms$mw$early, drift_arms$mw$late), second_half = TRUE,
    inquiry = c("mw_early_second_half", "mw_late_second_half"), label = "mw second half") +
  declare_estimator(handler = label_estimator(wording_means), topic = "rtw", wordings = !!c(drift_arms$rtw$early, drift_arms$rtw$late), second_half = FALSE,
    inquiry = c("rtw_early_all", "rtw_late_all"), label = "rtw all batches") +
  declare_estimator(handler = label_estimator(wording_means), topic = "rtw", wordings = !!c(drift_arms$rtw$early, drift_arms$rtw$late), second_half = TRUE,
    inquiry = c("rtw_early_second_half", "rtw_late_second_half"), label = "rtw second half") +
  declare_estimator(handler = label_estimator(carried_forward), topic = "mw", arms = !!arms_mw, early = !!drift_arms$mw$early, late = !!drift_arms$mw$late, label = "mw carried forward") +
  declare_estimator(handler = label_estimator(carried_forward), topic = "rtw", arms = !!arms_rtw, early = !!drift_arms$rtw$early, late = !!drift_arms$rtw$late, label = "rtw carried forward")
