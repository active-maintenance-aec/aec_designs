# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-2: endorsements of a COVID-19 vaccine, April 2021 ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent's potential outcome is vaccine intention
# (Y, 1 for "very" or "somewhat likely") under each of nine arms: control and eight endorsements
# (Trump, Trump and Fauci, Fauci, Obama, Biden, Biden and Fauci, Jorge Ramos, and LeBron James).
# The survey weights (`weights`, raking weights averaging 1.03) say how many people in the target
# population each respondent stands for, so the paper's inquiry is the population average effect:
# the weighted mean of the effects in the realized sample. The two families of inquiries are
# (1) `ate_<endorser>`, the weighted effect of the endorsement against control, and (2)
# `sate_<endorser>`, the unweighted effect in the 7,197 respondents. The published estimators fit each
# endorsement against control on its own (the two arms only): Lin's weighted adjustment with HC1
# standard errors ("Lin", Table S2) and the weighted difference in means (the appendix figure panels).
# The same two estimators without the weights ("Lin unweighted" and "DIM unweighted") target the
# unweighted inquiry. Each step's label has the method before the first comma; diagnose.R relabels the
# outputs "<inquiry> <method>". The arm is assigned by independent draws over nine arms (the realized
# sizes fit them; the procedure is not documented), and the indicator columns are data preparation.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate_trump = weighted.mean(Y_Z_trump - Y_Z_control, weights),
    ate_trumpfauci = weighted.mean(Y_Z_trumpfauci - Y_Z_control, weights),
    ate_fauci = weighted.mean(Y_Z_fauci - Y_Z_control, weights),
    ate_obama = weighted.mean(Y_Z_obama - Y_Z_control, weights),
    ate_biden = weighted.mean(Y_Z_biden - Y_Z_control, weights),
    ate_bidenfauci = weighted.mean(Y_Z_bidenfauci - Y_Z_control, weights),
    ate_ramos = weighted.mean(Y_Z_ramos - Y_Z_control, weights),
    ate_james = weighted.mean(Y_Z_james - Y_Z_control, weights),
    sate_trump = mean(Y_Z_trump - Y_Z_control),
    sate_trumpfauci = mean(Y_Z_trumpfauci - Y_Z_control),
    sate_fauci = mean(Y_Z_fauci - Y_Z_control),
    sate_obama = mean(Y_Z_obama - Y_Z_control),
    sate_biden = mean(Y_Z_biden - Y_Z_control),
    sate_bidenfauci = mean(Y_Z_bidenfauci - Y_Z_control),
    sate_ramos = mean(Y_Z_ramos - Y_Z_control),
    sate_james = mean(Y_Z_james - Y_Z_control)
  ) +
  declare_assignment(
    Z = simple_ra(N, conditions = c("control", "trump", "trumpfauci", "fauci", "obama", "biden", "bidenfauci", "ramos", "james"))
  ) +
  declare_measurement(
    Y = reveal_outcomes(Y ~ Z),
    T_trump = as.numeric(Z == "trump"),
    T_trumpfauci = as.numeric(Z == "trumpfauci"),
    T_fauci = as.numeric(Z == "fauci"),
    T_obama = as.numeric(Z == "obama"),
    T_biden = as.numeric(Z == "biden"),
    T_bidenfauci = as.numeric(Z == "bidenfauci"),
    T_ramos = as.numeric(Z == "ramos"),
    T_james = as.numeric(Z == "james")
  ) +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "Lin, trump") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trumpfauci"),
    term = "T_trumpfauci", inquiry = "ate_trumpfauci", label = "Lin, trumpfauci") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "Lin, fauci") +
  declare_estimator(Y ~ T_obama, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "ate_obama", label = "Lin, obama") +
  declare_estimator(Y ~ T_biden, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "biden"),
    term = "T_biden", inquiry = "ate_biden", label = "Lin, biden") +
  declare_estimator(Y ~ T_bidenfauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "bidenfauci"),
    term = "T_bidenfauci", inquiry = "ate_bidenfauci", label = "Lin, bidenfauci") +
  declare_estimator(Y ~ T_ramos, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "ramos"),
    term = "T_ramos", inquiry = "ate_ramos", label = "Lin, ramos") +
  declare_estimator(Y ~ T_james, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "james"),
    term = "T_james", inquiry = "ate_james", label = "Lin, james") +
  declare_estimator(Y ~ T_trump, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "DIM, trump") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trumpfauci"),
    term = "T_trumpfauci", inquiry = "ate_trumpfauci", label = "DIM, trumpfauci") +
  declare_estimator(Y ~ T_fauci, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "DIM, fauci") +
  declare_estimator(Y ~ T_obama, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "ate_obama", label = "DIM, obama") +
  declare_estimator(Y ~ T_biden, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "biden"),
    term = "T_biden", inquiry = "ate_biden", label = "DIM, biden") +
  declare_estimator(Y ~ T_bidenfauci, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "bidenfauci"),
    term = "T_bidenfauci", inquiry = "ate_bidenfauci", label = "DIM, bidenfauci") +
  declare_estimator(Y ~ T_ramos, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "ramos"),
    term = "T_ramos", inquiry = "ate_ramos", label = "DIM, ramos") +
  declare_estimator(Y ~ T_james, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "james"),
    term = "T_james", inquiry = "ate_james", label = "DIM, james") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "sate_trump", label = "Lin unweighted, trump") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "trumpfauci"),
    term = "T_trumpfauci", inquiry = "sate_trumpfauci", label = "Lin unweighted, trumpfauci") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "sate_fauci", label = "Lin unweighted, fauci") +
  declare_estimator(Y ~ T_obama, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "sate_obama", label = "Lin unweighted, obama") +
  declare_estimator(Y ~ T_biden, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "biden"),
    term = "T_biden", inquiry = "sate_biden", label = "Lin unweighted, biden") +
  declare_estimator(Y ~ T_bidenfauci, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "bidenfauci"),
    term = "T_bidenfauci", inquiry = "sate_bidenfauci", label = "Lin unweighted, bidenfauci") +
  declare_estimator(Y ~ T_ramos, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "ramos"),
    term = "T_ramos", inquiry = "sate_ramos", label = "Lin unweighted, ramos") +
  declare_estimator(Y ~ T_james, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "james"),
    term = "T_james", inquiry = "sate_james", label = "Lin unweighted, james") +
  declare_estimator(Y ~ T_trump, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "sate_trump", label = "DIM unweighted, trump") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "trumpfauci"),
    term = "T_trumpfauci", inquiry = "sate_trumpfauci", label = "DIM unweighted, trumpfauci") +
  declare_estimator(Y ~ T_fauci, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "sate_fauci", label = "DIM unweighted, fauci") +
  declare_estimator(Y ~ T_obama, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "sate_obama", label = "DIM unweighted, obama") +
  declare_estimator(Y ~ T_biden, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "biden"),
    term = "T_biden", inquiry = "sate_biden", label = "DIM unweighted, biden") +
  declare_estimator(Y ~ T_bidenfauci, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "bidenfauci"),
    term = "T_bidenfauci", inquiry = "sate_bidenfauci", label = "DIM unweighted, bidenfauci") +
  declare_estimator(Y ~ T_ramos, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "ramos"),
    term = "T_ramos", inquiry = "sate_ramos", label = "DIM unweighted, ramos") +
  declare_estimator(Y ~ T_james, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "james"),
    term = "T_james", inquiry = "sate_james", label = "DIM unweighted, james")
