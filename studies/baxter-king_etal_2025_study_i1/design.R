# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-1: contagiousness conversation, September 2021 ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent's potential outcome is whether a conversation
# about the contagiousness of COVID-19 would make them more likely to get vaccinated (`Y`, 1 for
# "more likely", 0 for "it wouldn't affect my decision" or "less likely") under two conditions:
# limited information (control) or detailed information (treatment). The survey weights
# (`weights`, raking weights averaging 0.92) say how many people in the target population each
# respondent stands for, so the paper's inquiry is the population average effect: the weighted
# mean of the effects in the realized sample. The inquiries are `ate`, that effect, and `sate`, the
# unweighted effect in the 8,659 respondents. The published estimator is the weighted Lin
# estimator with HC1 standard errors for `ate` (Table 3); the weighted difference in means is the
# paper's full-sample estimate in its appendix figure, and the unweighted versions are
# alternatives. The conversation's source (CDC, doctor, or friend) is randomized independently of
# the information and the paper pools it; the potential outcomes do not depend on it. Assignment is
# simple at one half for the information and at one third for each source (the procedure is not
# documented; diagnose.R tests the six cells' sizes).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate = weighted.mean(Y_Z_treatment - Y_Z_control, weights),
    sate = mean(Y_Z_treatment - Y_Z_control)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "treatment"))) +
  declare_assignment(source = simple_ra(N, conditions = c("CDC", "Doctor", "Friend"))) +
  declare_measurement(
    Y = reveal_outcomes(Y ~ Z),
    treat = as.numeric(Z == "treatment")
  ) +
  declare_estimator(Y ~ treat, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1",
    term = "treat", inquiry = "ate", label = "Lin") +
  declare_estimator(Y ~ treat, .method = lm_robust, weights = weights, se_type = "HC1",
    term = "treat", inquiry = "ate", label = "DIM") +
  declare_estimator(Y ~ treat, .method = lm_lin, covariates = lin_covariates, se_type = "HC1",
    term = "treat", inquiry = "sate", label = "Lin unweighted") +
  declare_estimator(Y ~ treat, .method = lm_robust, se_type = "HC1",
    term = "treat", inquiry = "sate", label = "DIM unweighted")
