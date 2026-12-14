# Coppock, Guess, and Ternovski (2016), Study 2, first stage: the direct message arms ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. The inquiries are the effects of a direct message
# from a "follower" and from an "organizer", each against the public tweet alone, on signing the
# petition and on tweeting the link. Assignment is complete random assignment within each of 100
# strata, at the realized arm sizes in the stratum (`strata_sizes`, one row per stratum in order,
# columns pub, fol, org): 3,495 / 2,498 / 2,514 subjects. The published estimators are Table 7's:
# the difference in means and OLS on the covariates, both with HC2 standard errors, which ignore
# the strata.

model <- "Sharp null"
lin_covariates <- ~ account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing
strata_sizes <- as.matrix(count(dat, strata, Z) |> pivot_wider(names_from = Z, values_from = n, values_fill = 0) |> arrange(strata) |> select(pub, fol, org))

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_fol_signed = mean(signed_Z_fol - signed_Z_pub),
    ATE_org_signed = mean(signed_Z_org - signed_Z_pub),
    ATE_fol_tweeted = mean(tweeted_Z_fol - tweeted_Z_pub),
    ATE_org_tweeted = mean(tweeted_Z_org - tweeted_Z_pub)
  ) +
  declare_assignment(Z = block_ra(blocks = strata, block_m_each = strata_sizes, conditions = c("pub", "fol", "org"))) +
  declare_measurement(
    signed = reveal_outcomes(signed ~ Z),
    tweeted = reveal_outcomes(tweeted ~ Z)
  ) +
  declare_estimator(signed ~ Z, term = "Zfol", inquiry = "ATE_fol_signed", label = "fol_signed DIM") +
  declare_estimator(signed ~ Z, term = "Zorg", inquiry = "ATE_org_signed", label = "org_signed DIM") +
  declare_estimator(tweeted ~ Z, term = "Zfol", inquiry = "ATE_fol_tweeted", label = "fol_tweeted DIM") +
  declare_estimator(tweeted ~ Z, term = "Zorg", inquiry = "ATE_org_tweeted", label = "org_tweeted DIM") +
  declare_estimator(signed ~ Z + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    term = "Zfol", inquiry = "ATE_fol_signed", label = "fol_signed OLS") +
  declare_estimator(signed ~ Z + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    term = "Zorg", inquiry = "ATE_org_signed", label = "org_signed OLS") +
  declare_estimator(tweeted ~ Z + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    term = "Zfol", inquiry = "ATE_fol_tweeted", label = "fol_tweeted OLS") +
  declare_estimator(tweeted ~ Z + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    term = "Zorg", inquiry = "ATE_org_tweeted", label = "org_tweeted OLS") +
  declare_estimator(signed ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "fol"), term = "Zfol", inquiry = "ATE_fol_signed", label = "fol_signed Lin") +
  declare_estimator(signed ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "org"), term = "Zorg", inquiry = "ATE_org_signed", label = "org_signed Lin") +
  declare_estimator(tweeted ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "fol"), term = "Zfol", inquiry = "ATE_fol_tweeted", label = "fol_tweeted Lin") +
  declare_estimator(tweeted ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "org"), term = "Zorg", inquiry = "ATE_org_tweeted", label = "org_tweeted Lin")
