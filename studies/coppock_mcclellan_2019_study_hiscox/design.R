# Coppock and McClellan (2019), the Hiscox free-trade experiment: Lucid against fixed benchmarks ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 1,811 Lucid respondents (of 3,504 in the sample) each read, or
# not, a statement from expert economists (`expert`) and, independently, were assigned to one of four
# valence conditions (control, positive, negative, or both a positive and a negative argument); the
# outcome is a binary free-trade question (Y_Hiscox, 1 = favorable). The paper's inquiries are the four
# average effects the additive regression reports (expert, and each valence condition against control,
# each averaging the other factor's levels with equal weight; `tau_*` in schedules.R) and, because the
# paper's argument is that the Lucid effects match the effects in other samples, each Lucid effect minus
# the published effect in the original study (1,578 respondents), TESS (2,084), and MTurk (2,972). The
# other samples' assignments are not simulated (the deposit documents none), so their effects are fixed
# values, the published estimates of the same regression, and a difference subtracts a constant. The
# published estimator is the regression of the answer on the expert statement and the valence condition,
# additively, with HC2 standard errors (lm_robust; "Additive"); the alternatives are the saturated
# estimator (one fit per factor, adjusting for the other; "Saturated") and Lin's estimator adding the five
# demographics ("Lin"). A difference is the additive regression on the answer with the benchmark's four
# effects taken off the regressors they belong to, so its estimate is the Lucid estimate minus the
# constant and its standard error is the Lucid fit's (the benchmark's own sampling error is not carried).
# The assignment is independent draws: the expert statement with probability one half and the valence
# condition uniformly over the four (the procedure is not documented; the realized cell sizes are what
# independent draws give).

model <- "Sharp null"

# Benchmark values: the published effects of the same additive regression, in other samples ----
original_expert <- 0.11069597037632561
original_positive <- -0.058681937032171255
original_negative <- -0.1299081202910553
original_both <- -0.18060028099277992
tess_expert <- 0.0869871554533318
tess_positive <- -0.018988722850123103
tess_negative <- -0.16983082095953794
tess_both <- -0.10854615096102341
mturk_expert <- 0.1260176878254727
mturk_positive <- -0.03514125058168039
mturk_negative <- -0.14643806179869356
mturk_both <- -0.1514625131081297

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    expert = mean(tau_expert),
    positive = mean(tau_positive),
    negative = mean(tau_negative),
    both = mean(tau_both),
    diff_original_expert = mean(tau_expert) - original_expert,
    diff_original_positive = mean(tau_positive) - original_positive,
    diff_original_negative = mean(tau_negative) - original_negative,
    diff_original_both = mean(tau_both) - original_both,
    diff_tess_expert = mean(tau_expert) - tess_expert,
    diff_tess_positive = mean(tau_positive) - tess_positive,
    diff_tess_negative = mean(tau_negative) - tess_negative,
    diff_tess_both = mean(tau_both) - tess_both,
    diff_mturk_expert = mean(tau_expert) - mturk_expert,
    diff_mturk_positive = mean(tau_positive) - mturk_positive,
    diff_mturk_negative = mean(tau_negative) - mturk_negative,
    diff_mturk_both = mean(tau_both) - mturk_both
  ) +
  declare_assignment(
    expert = simple_ra(N, prob = 0.5),
    valence = simple_ra(N, conditions = c("control", "positive", "negative", "both"))
  ) +
  declare_measurement(
    Z = factor(ifelse(expert == 1, ifelse(valence == "control", "expert", paste0("expert_", valence)), as.character(valence)), levels = cells),
    Y_Hiscox = reveal_outcomes(Y_Hiscox ~ Z)
  ) +
  declare_measurement(
    Y_original = Y_Hiscox - original_expert * expert - original_positive * (valence == "positive") - original_negative * (valence == "negative") - original_both * (valence == "both"),
    Y_tess = Y_Hiscox - tess_expert * expert - tess_positive * (valence == "positive") - tess_negative * (valence == "negative") - tess_both * (valence == "both"),
    Y_mturk = Y_Hiscox - mturk_expert * expert - mturk_positive * (valence == "positive") - mturk_negative * (valence == "negative") - mturk_both * (valence == "both"),
    label = "benchmark_shifts"
  ) +
  declare_estimator(Y_Hiscox ~ expert + valence, .method = lm_robust, se_type = "HC2",
    term = c("expert", "valencepositive", "valencenegative", "valenceboth"),
    inquiry = c("expert", "positive", "negative", "both"), label = "Additive") +
  declare_estimator(Y_original ~ expert + valence, .method = lm_robust, se_type = "HC2",
    term = c("expert", "valencepositive", "valencenegative", "valenceboth"),
    inquiry = c("diff_original_expert", "diff_original_positive", "diff_original_negative", "diff_original_both"), label = "Additive, original") +
  declare_estimator(Y_tess ~ expert + valence, .method = lm_robust, se_type = "HC2",
    term = c("expert", "valencepositive", "valencenegative", "valenceboth"),
    inquiry = c("diff_tess_expert", "diff_tess_positive", "diff_tess_negative", "diff_tess_both"), label = "Additive, tess") +
  declare_estimator(Y_mturk ~ expert + valence, .method = lm_robust, se_type = "HC2",
    term = c("expert", "valencepositive", "valencenegative", "valenceboth"),
    inquiry = c("diff_mturk_expert", "diff_mturk_positive", "diff_mturk_negative", "diff_mturk_both"), label = "Additive, mturk") +
  declare_estimator(Y_Hiscox ~ expert, .method = lm_lin, covariates = ~ valence, se_type = "HC2",
    term = "expert", inquiry = "expert", label = "Saturated, expert") +
  declare_estimator(Y_Hiscox ~ valence, .method = lm_lin, covariates = ~ expert, se_type = "HC2",
    term = c("valencepositive", "valencenegative", "valenceboth"), inquiry = c("positive", "negative", "both"), label = "Saturated, valence") +
  declare_estimator(Y_Hiscox ~ expert, .method = lm_lin, covariates = ~ valence + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp, se_type = "HC2",
    term = "expert", inquiry = "expert", label = "Lin, expert") +
  declare_estimator(Y_Hiscox ~ valence, .method = lm_lin, covariates = ~ expert + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp, se_type = "HC2",
    term = c("valencepositive", "valencenegative", "valenceboth"), inquiry = c("positive", "negative", "both"), label = "Lin, valence")
