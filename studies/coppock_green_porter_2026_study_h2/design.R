# Coppock, Green, and Porter (2026), Hypotheticals Study 2: as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model` picks one,
# and redesign() swaps it. 3,050 respondents, recruited in three batches (the batch is a covariate), were each
# assigned status quo, pro-Democratic, or pro-Republican hypothetical scenarios (probability 1/3 each), and
# 3,023 answered the post-treatment party identification question (1 = strong Democrat, 7 = strong
# Republican). The inquiries are the average effects of the pro-Democratic and the pro-Republican scenarios
# against the status quo, among the respondents who answer. The published estimator is the paper's: OLS of
# the answer on the two scenario indicators with fixed effects for pre-treatment party identification
# (seven levels) and batch, HC2 standard errors. The unadjusted difference in means shows what the fixed effects buy, and the Lin estimator adds the pre-treatment party
# identification and batch indicators interacted with the scenario. Assignment is independent draws with
# equal probabilities (see the page for the test against complete assignment, overall and by batch).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_pro_dem = mean(Y_Z_pro_dem - Y_Z_status_quo, na.rm = TRUE),
    ATE_pro_rep = mean(Y_Z_pro_rep - Y_Z_status_quo, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("status_quo", "pro_dem", "pro_rep"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d_dem = as.numeric(Z == "pro_dem"),
    d_rep = as.numeric(Z == "pro_rep"),
    pid_f = factor(pid_7_pre),
    batch = factor(batch_dem - batch_rep)
  ) +
  declare_estimator(Y ~ d_dem + d_rep, .method = lm_robust, se_type = "HC2",
    term = c("d_dem", "d_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Unadjusted") +
  declare_estimator(Y ~ d_dem + d_rep + pid_f + batch, .method = lm_robust, se_type = "HC2",
    term = c("d_dem", "d_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Published") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + batch_dem + batch_rep,
    se_type = "HC2", term = c("Zpro_dem", "Zpro_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Lin")
