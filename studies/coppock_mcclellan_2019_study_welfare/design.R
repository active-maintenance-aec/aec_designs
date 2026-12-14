# Coppock and McClellan (2019), the welfare wording experiment: Lucid against fixed benchmarks ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 3,504 Lucid respondents each read one of three wordings of
# the spending question ("welfare", "assistance to the poor", "caring for the poor") and answered
# too much, about right, or too little (1, 2, 3; 3,294 answered). The paper's inquiries are the
# two wording effects (assistance minus welfare, caring minus welfare) and, because the paper's
# argument is that the Lucid effects match the effects in probability samples, the Lucid effect
# minus each benchmark's published effect. How the GSS wordings were assigned is not documented
# in the deposit, so the benchmarks (1984 and 2014 GSS assistance effects, MTurk's two effects)
# are fixed values, the published estimates from the deposit's regressions, and the difference
# inquiries subtract a constant. The published estimator is lm_robust (HC2) of the answer on the
# wording; a difference is the same fit with the benchmark taken off the outcome of the wording
# it is compared with, so its estimate is the Lucid estimate minus the constant and its
# standard error is the Lucid fit's (the benchmark's own sampling error is not carried; see the
# page). Assignment is independent draws, one third to each wording: 3,504 is divisible by 3 and
# complete assignment would have returned 1,168 in every arm; the realized arms are 1,140, 1,172,
# and 1,192.

model <- "Sharp null"

# Benchmark values: the published effects of the wording on the answer, in other samples ----
gss84_assistance <- 0.6931429702400257
gss14_assistance <- 0.8082629645532152
mturk_assistance <- 0.6682340647857892
mturk_caring <- 0.7805013156072567

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    lucid_assistance = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE),
    lucid_caring = mean(Y_Z_caring - Y_Z_welfare, na.rm = TRUE),
    diff_assistance_gss84 = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE) - gss84_assistance,
    diff_assistance_gss14 = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE) - gss14_assistance,
    diff_assistance_mturk = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE) - mturk_assistance,
    diff_caring_mturk = mean(Y_Z_caring - Y_Z_welfare, na.rm = TRUE) - mturk_caring
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("welfare", "assistance", "caring"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    Y_gss84 = Y - gss84_assistance * (Z == "assistance"),
    Y_gss14 = Y - gss14_assistance * (Z == "assistance"),
    Y_mturk_assistance = Y - mturk_assistance * (Z == "assistance"),
    Y_mturk_caring = Y - mturk_caring * (Z == "caring")
  ) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2",
    term = c("Zassistance", "Zcaring"), inquiry = c("lucid_assistance", "lucid_caring"), label = "Lucid, DIM") +
  declare_estimator(Y_gss84 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss84", label = "GSS 1984, DIM") +
  declare_estimator(Y_gss14 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss14", label = "GSS 2014, DIM") +
  declare_estimator(Y_mturk_assistance ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_mturk", label = "MTurk assistance, DIM") +
  declare_estimator(Y_mturk_caring ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zcaring", inquiry = "diff_caring_mturk", label = "MTurk caring, DIM") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = c("Zassistance", "Zcaring"), inquiry = c("lucid_assistance", "lucid_caring"), label = "Lucid, Lin") +
  declare_estimator(Y_gss84 ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss84", label = "GSS 1984, Lin") +
  declare_estimator(Y_gss14 ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss14", label = "GSS 2014, Lin") +
  declare_estimator(Y_mturk_assistance ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_mturk", label = "MTurk assistance, Lin") +
  declare_estimator(Y_mturk_caring ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zcaring", inquiry = "diff_caring_mturk", label = "MTurk caring, Lin")
