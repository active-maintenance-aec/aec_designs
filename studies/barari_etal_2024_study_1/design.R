# Barari, Coppock, Graham, and Padgett (2024), Study 1: question format ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. The inquiry is the format effect on the
# reported effect of the indictment: the change format minus the counterfactual format, on a
# [-1, 1] scale, for two topics (docs, the belief Trump mishandled documents; vote, the
# Republican primary for Republican primary voters and the general election for everyone
# else) within each primary party group, weighted. Respondents are assigned by independent
# coin flips (arm sizes 2,424 and 2,347).

model <- "Sharp null"
lin_covariates <- ~ trump_favorable + biden_approval_4 + ideology_5 + vote_trump_2020 + vote_biden_2020 + republican + democrat + age_6 + education_6 + female + black + hispanic

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    docs_republican = weighted.mean(docs_Z_change - docs_Z_counterfactual, weight * (primary_party == "Republican"), na.rm = TRUE),
    docs_democratic = weighted.mean(docs_Z_change - docs_Z_counterfactual, weight * (primary_party == "Democratic"), na.rm = TRUE),
    docs_neither = weighted.mean(docs_Z_change - docs_Z_counterfactual, weight * (primary_party == "Neither"), na.rm = TRUE),
    vote_republican = weighted.mean(vote_Z_change - vote_Z_counterfactual, weight * (primary_party == "Republican"), na.rm = TRUE),
    vote_democratic = weighted.mean(vote_Z_change - vote_Z_counterfactual, weight * (primary_party == "Democratic"), na.rm = TRUE),
    vote_neither = weighted.mean(vote_Z_change - vote_Z_counterfactual, weight * (primary_party == "Neither"), na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("counterfactual", "change"))) +
  declare_measurement(
    docs = reveal_outcomes(docs ~ Z),
    vote = reveal_outcomes(vote ~ Z)
  ) +
  declare_estimator(docs ~ Z, weights = weight, subset = primary_party == "Republican", term = "Zchange", inquiry = "docs_republican", label = "docs_republican DIM") +
  declare_estimator(docs ~ Z, weights = weight, subset = primary_party == "Democratic", term = "Zchange", inquiry = "docs_democratic", label = "docs_democratic DIM") +
  declare_estimator(docs ~ Z, weights = weight, subset = primary_party == "Neither", term = "Zchange", inquiry = "docs_neither", label = "docs_neither DIM") +
  declare_estimator(vote ~ Z, weights = weight, subset = primary_party == "Republican", term = "Zchange", inquiry = "vote_republican", label = "vote_republican DIM") +
  declare_estimator(vote ~ Z, weights = weight, subset = primary_party == "Democratic", term = "Zchange", inquiry = "vote_democratic", label = "vote_democratic DIM") +
  declare_estimator(vote ~ Z, weights = weight, subset = primary_party == "Neither", term = "Zchange", inquiry = "vote_neither", label = "vote_neither DIM") +
  declare_estimator(docs ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Republican", covariates = lin_covariates, term = "Zchange", inquiry = "docs_republican", label = "docs_republican Lin") +
  declare_estimator(docs ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Democratic", covariates = lin_covariates, term = "Zchange", inquiry = "docs_democratic", label = "docs_democratic Lin") +
  declare_estimator(docs ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Neither", covariates = lin_covariates, term = "Zchange", inquiry = "docs_neither", label = "docs_neither Lin") +
  declare_estimator(vote ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Republican", covariates = lin_covariates, term = "Zchange", inquiry = "vote_republican", label = "vote_republican Lin") +
  declare_estimator(vote ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Democratic", covariates = lin_covariates, term = "Zchange", inquiry = "vote_democratic", label = "vote_democratic Lin") +
  declare_estimator(vote ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Neither", covariates = lin_covariates, term = "Zchange", inquiry = "vote_neither", label = "vote_neither Lin")
