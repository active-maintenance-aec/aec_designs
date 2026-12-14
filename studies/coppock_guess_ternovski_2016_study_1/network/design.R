# Coppock, Guess, and Ternovski (2016), Study 1, second stage: network exposure ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. The 1,176 subjects follow at least one petition
# signer but not all of them, so their exposure to a signer's tweet was random with a unit-
# specific probability (prob_1). Z is that random exposure and actual_exposure is whether a
# followed signer actually tweeted the link: noncompliance, and a potential outcome of Z.
# Three inquiries per outcome family. The first stage is the effect of Z on actual_exposure. The
# intent-to-treat effect (ITT) is the effect of Z on signing or tweeting. The complier effect
# (CACE) is the ITT divided by the first stage: it is the average effect of actually being
# shown a tweet on those whose exposure Z moves, if exposure reaches the outcome only through
# actual exposure (exclusion) and Z never lowers it (monotonicity). The models fill in
# potential outcomes of Z and leave exclusion unrestricted, so the CACE is the Wald ratio of the
# two average effects. Every estimator is weighted by the inverse probability of the realized
# exposure, with HC2 standard errors; the IV estimators are Table 6's.

model <- "Sharp null"
net_covariates <- ~ prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    first_stage = mean(actual_exposure_Z_exposed - actual_exposure_Z_unexposed),
    ITT_signed = mean(signed_Z_exposed - signed_Z_unexposed),
    ITT_tweeted = mean(tweeted_Z_exposed - tweeted_Z_unexposed),
    CACE_signed = mean(signed_Z_exposed - signed_Z_unexposed) / mean(actual_exposure_Z_exposed - actual_exposure_Z_unexposed),
    CACE_tweeted = mean(tweeted_Z_exposed - tweeted_Z_unexposed) / mean(actual_exposure_Z_exposed - actual_exposure_Z_unexposed)
  ) +
  declare_assignment(
    Z = simple_ra(N, prob_unit = prob_1, conditions = c("unexposed", "exposed")),
    ipw = if_else(Z == "exposed", 1 / prob_1, 1 / (1 - prob_1))
  ) +
  declare_measurement(
    actual_exposure = reveal_outcomes(actual_exposure ~ Z),
    signed = reveal_outcomes(signed ~ Z),
    tweeted = reveal_outcomes(tweeted ~ Z)
  ) +
  declare_estimator(actual_exposure ~ Z, weights = ipw, term = "Zexposed", inquiry = "first_stage", label = "first_stage OLS") +
  declare_estimator(signed ~ Z, weights = ipw, term = "Zexposed", inquiry = "ITT_signed", label = "ITT_signed DIM") +
  declare_estimator(tweeted ~ Z, weights = ipw, term = "Zexposed", inquiry = "ITT_tweeted", label = "ITT_tweeted DIM") +
  declare_estimator(signed ~ Z, .method = lm_lin, weights = ipw, covariates = net_covariates, term = "Zexposed", inquiry = "ITT_signed", label = "ITT_signed Lin") +
  declare_estimator(tweeted ~ Z, .method = lm_lin, weights = ipw, covariates = net_covariates, term = "Zexposed", inquiry = "ITT_tweeted", label = "ITT_tweeted Lin") +
  declare_estimator(signed ~ actual_exposure | Z, .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_signed", label = "CACE_signed IV") +
  declare_estimator(tweeted ~ actual_exposure | Z, .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_tweeted", label = "CACE_tweeted IV") +
  declare_estimator(
    signed ~ actual_exposure + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing |
      Z + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_signed", label = "CACE_signed IV adjusted") +
  declare_estimator(
    tweeted ~ actual_exposure + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing |
      Z + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_tweeted", label = "CACE_tweeted IV adjusted")
