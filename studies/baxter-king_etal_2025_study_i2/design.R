# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-2: Delta variant conversation, September 2021 ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent's potential outcome is whether they would get
# vaccinated in a conversation with their doctor (`Y`, 1 for getting vaccinated that same day or
# making an appointment and keeping it, 0 for making an appointment and cancelling it or
# declining) under two conditions: the conversation with no mention of the Delta variant (control)
# or with it (treatment). The survey weights (`weights`, raking weights averaging 0.92) say how
# many people in the target population each respondent stands for, so the paper's inquiry is the
# population average effect: the weighted mean of the effects in the realized sample. The inquiries
# are `ate`, that effect, and `sate`, the unweighted effect in the 8,690 respondents. The published
# estimator is the weighted Lin estimator with HC1 standard errors for `ate` (Table 3); the
# weighted difference in means is the paper's full-sample estimate in its appendix figure, and the
# unweighted versions are alternatives. Assignment is simple at one half (the procedure is not
# documented; diagnose.R tests the arm sizes).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate = weighted.mean(Y_Z_treatment - Y_Z_control, weights),
    sate = mean(Y_Z_treatment - Y_Z_control)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "treatment"))) +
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
