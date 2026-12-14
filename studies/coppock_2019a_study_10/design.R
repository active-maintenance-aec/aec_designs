# Coppock (2019), Studies 10 and 11: the free-trade experiment in three samples ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 6,705 respondents in three samples (MTurk, GfK, and the
# original study) each read, or not, a statement from expert economists (`expert`), and,
# independently, were assigned to one of four valence conditions (control, positive, negative, or both);
# the outcome is a binary free-trade question (Y_Hiscox, scaled to the paper's standardized units
# by k = 2.19, the reciprocal of the original control group's SD). The paper's inquiries are four
# average effects per sample (expert, and each valence condition against control, each averaging the
# other factor's levels with equal weight; `tau_*` in schedules.R), so twelve, and how far they
# agree across samples: eight differences (original minus MTurk, GfK minus MTurk), and the
# correlation of a sample's four effects with MTurk's (the paper's cross-sample correlation, here over
# four effects). Everything is weighted by the survey weight rescaled within the sample (`w`). The
# published estimator is a weighted lm_robust (HC2) of the standardized outcome on expert and
# valence, additively, within each sample ("Additive"); the alternative is the saturated
# estimator ("Saturated"), one fit per factor, adjusting for the other. The difference
# between samples is the interaction coefficient of one regression in which both factors are
# interacted with the sample, so each coefficient is the difference of two per-sample fits and
# its HC2 standard error is the two fits' combined. The paper's randomization-inference test of
# constant effects (Table 2; Ding, Feller, and Miratrix's shifted Kolmogorov-Smirnov test, run
# unweighted within each sample on the comparison of each treatment group against the reference)
# is declared as a test for each of the twelve comparisons; the rejection rule is max p <= 0.05.
# The assignment is independent draws: the expert statement with probability 0.5 in MTurk and GfK
# and 0.4 in the original study (realized shares 0.498, 0.504, 0.398), the valence condition
# uniformly over the four (the procedure is not documented; the realized cell sizes vary by
# more than complete assignment would allow).

model <- "Sharp null"

# The cross-sample correlation estimator: each sample's four effects from the published
# additive fit, and the correlation of a sample's with MTurk's. No stock function returns it.
cross_sample_correlation <- function(data) {
  effects <- function(s) {
    d <- data[data$sample == s, ]
    stats::coef(estimatr::lm_robust(Y_Hiscox_s ~ expert + valence, weights = w, se_type = "HC2", data = d))[-1]
  }
  data.frame(
    inquiry = c("cor_original_mt", "cor_gfk_mt"),
    estimate = c(stats::cor(effects("original"), effects("mt")), stats::cor(effects("gfk"), effects("mt")))
  )
}

# The paper's heterogeneity test, run on each of a sample's four comparisons ----
# The expert comparison is the 0/1 contrast over everyone in the sample, and each valence
# comparison is the condition against control over everyone in the sample (the other factor is
# ignored, as in the paper). `p.value` is the paper's max_pval. The deposit's functions are sourced
# into a private environment inside the handler, so the handler is self-contained under
# plan(multisession) (a function defined in the design's environment is not found on a worker).
# The deposit's seq_vectorized() is Vectorize(seq.default, c("from", "to")), which fails inside a
# DeclareDesign handler ("object 'vectorize.args' not found"); it is replaced by the same function
# written with mapply().
heterogeneity_test <- function(data, s) {
  ri <- new.env(parent = globalenv())
  source(path.expand("~/git_projects/active_maintenance/coppock_2019a/original/coppock_generalizability_ri_functions.R"), local = ri)
  ri$seq_vectorized <- function(from, to, length.out) mapply(seq.default, from, to, MoreArgs = list(length.out = length.out))
  d <- data[data$sample == s, ]
  expert <- ri$homogenous_fx_test(Y_Hiscox_s, expert, data = d, verbose = FALSE)$summary_df
  valence <- ri$homogenous_fx_test(Y_Hiscox_s, valence, data = d, verbose = FALSE)$summary_df
  data.frame(term = c("expert", "positive", "negative", "both"), p.value = c(expert$max_pval, valence$max_pval))
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    mt_expert = weighted.mean(tau_expert, w * (sample == "mt"), na.rm = TRUE),
    mt_positive = weighted.mean(tau_positive, w * (sample == "mt"), na.rm = TRUE),
    mt_negative = weighted.mean(tau_negative, w * (sample == "mt"), na.rm = TRUE),
    mt_both = weighted.mean(tau_both, w * (sample == "mt"), na.rm = TRUE),
    gfk_expert = weighted.mean(tau_expert, w * (sample == "gfk"), na.rm = TRUE),
    gfk_positive = weighted.mean(tau_positive, w * (sample == "gfk"), na.rm = TRUE),
    gfk_negative = weighted.mean(tau_negative, w * (sample == "gfk"), na.rm = TRUE),
    gfk_both = weighted.mean(tau_both, w * (sample == "gfk"), na.rm = TRUE),
    original_expert = weighted.mean(tau_expert, w * (sample == "original"), na.rm = TRUE),
    original_positive = weighted.mean(tau_positive, w * (sample == "original"), na.rm = TRUE),
    original_negative = weighted.mean(tau_negative, w * (sample == "original"), na.rm = TRUE),
    original_both = weighted.mean(tau_both, w * (sample == "original"), na.rm = TRUE),
    diff_original_expert = weighted.mean(tau_expert, w * (sample == "original"), na.rm = TRUE) - weighted.mean(tau_expert, w * (sample == "mt"), na.rm = TRUE),
    diff_original_positive = weighted.mean(tau_positive, w * (sample == "original"), na.rm = TRUE) - weighted.mean(tau_positive, w * (sample == "mt"), na.rm = TRUE),
    diff_original_negative = weighted.mean(tau_negative, w * (sample == "original"), na.rm = TRUE) - weighted.mean(tau_negative, w * (sample == "mt"), na.rm = TRUE),
    diff_original_both = weighted.mean(tau_both, w * (sample == "original"), na.rm = TRUE) - weighted.mean(tau_both, w * (sample == "mt"), na.rm = TRUE),
    diff_gfk_expert = weighted.mean(tau_expert, w * (sample == "gfk"), na.rm = TRUE) - weighted.mean(tau_expert, w * (sample == "mt"), na.rm = TRUE),
    diff_gfk_positive = weighted.mean(tau_positive, w * (sample == "gfk"), na.rm = TRUE) - weighted.mean(tau_positive, w * (sample == "mt"), na.rm = TRUE),
    diff_gfk_negative = weighted.mean(tau_negative, w * (sample == "gfk"), na.rm = TRUE) - weighted.mean(tau_negative, w * (sample == "mt"), na.rm = TRUE),
    diff_gfk_both = weighted.mean(tau_both, w * (sample == "gfk"), na.rm = TRUE) - weighted.mean(tau_both, w * (sample == "mt"), na.rm = TRUE),
    cor_original_mt = cor(
      c(weighted.mean(tau_expert, w * (sample == "original"), na.rm = TRUE), weighted.mean(tau_positive, w * (sample == "original"), na.rm = TRUE),
        weighted.mean(tau_negative, w * (sample == "original"), na.rm = TRUE), weighted.mean(tau_both, w * (sample == "original"), na.rm = TRUE)),
      c(weighted.mean(tau_expert, w * (sample == "mt"), na.rm = TRUE), weighted.mean(tau_positive, w * (sample == "mt"), na.rm = TRUE),
        weighted.mean(tau_negative, w * (sample == "mt"), na.rm = TRUE), weighted.mean(tau_both, w * (sample == "mt"), na.rm = TRUE))),
    cor_gfk_mt = cor(
      c(weighted.mean(tau_expert, w * (sample == "gfk"), na.rm = TRUE), weighted.mean(tau_positive, w * (sample == "gfk"), na.rm = TRUE),
        weighted.mean(tau_negative, w * (sample == "gfk"), na.rm = TRUE), weighted.mean(tau_both, w * (sample == "gfk"), na.rm = TRUE)),
      c(weighted.mean(tau_expert, w * (sample == "mt"), na.rm = TRUE), weighted.mean(tau_positive, w * (sample == "mt"), na.rm = TRUE),
        weighted.mean(tau_negative, w * (sample == "mt"), na.rm = TRUE), weighted.mean(tau_both, w * (sample == "mt"), na.rm = TRUE)))
  ) +
  declare_assignment(
    expert = ifelse(sample == "original", simple_ra(N, prob = 0.4), simple_ra(N, prob = 0.5)),
    valence = simple_ra(N, conditions = c("control", "positive", "negative", "both"))
  ) +
  declare_measurement(
    Z = factor(ifelse(expert == 1, ifelse(valence == "control", "expert", paste0("expert_", valence)), as.character(valence)), levels = cells),
    Y_Hiscox = reveal_outcomes(Y_Hiscox ~ Z),
    Y_Hiscox_s = k * Y_Hiscox
  ) +
  declare_estimator(Y_Hiscox_s ~ expert + valence, .method = lm_robust, weights = w, se_type = "HC2", subset = sample == "mt",
    term = c("expert", "valencepositive", "valencenegative", "valenceboth"),
    inquiry = c("mt_expert", "mt_positive", "mt_negative", "mt_both"), label = "Additive, mt") +
  declare_estimator(Y_Hiscox_s ~ expert + valence, .method = lm_robust, weights = w, se_type = "HC2", subset = sample == "gfk",
    term = c("expert", "valencepositive", "valencenegative", "valenceboth"),
    inquiry = c("gfk_expert", "gfk_positive", "gfk_negative", "gfk_both"), label = "Additive, gfk") +
  declare_estimator(Y_Hiscox_s ~ expert + valence, .method = lm_robust, weights = w, se_type = "HC2", subset = sample == "original",
    term = c("expert", "valencepositive", "valencenegative", "valenceboth"),
    inquiry = c("original_expert", "original_positive", "original_negative", "original_both"), label = "Additive, original") +
  declare_estimator(Y_Hiscox_s ~ (expert + valence) * sample, .method = lm_robust, weights = w, se_type = "HC2",
    term = c("expert:sampleoriginal", "valencepositive:sampleoriginal", "valencenegative:sampleoriginal", "valenceboth:sampleoriginal",
      "expert:samplegfk", "valencepositive:samplegfk", "valencenegative:samplegfk", "valenceboth:samplegfk"),
    inquiry = c("diff_original_expert", "diff_original_positive", "diff_original_negative", "diff_original_both",
      "diff_gfk_expert", "diff_gfk_positive", "diff_gfk_negative", "diff_gfk_both"), label = "Additive, differences") +
  declare_estimator(handler = label_estimator(cross_sample_correlation), label = "Additive, correlations") +
  declare_estimator(Y_Hiscox_s ~ expert, .method = lm_lin, covariates = ~ valence, weights = w, se_type = "HC2", subset = sample == "mt",
    term = "expert", inquiry = "mt_expert", label = "Saturated, expert, mt") +
  declare_estimator(Y_Hiscox_s ~ valence, .method = lm_lin, covariates = ~ expert, weights = w, se_type = "HC2", subset = sample == "mt",
    term = c("valencepositive", "valencenegative", "valenceboth"), inquiry = c("mt_positive", "mt_negative", "mt_both"), label = "Saturated, valence, mt") +
  declare_estimator(Y_Hiscox_s ~ expert, .method = lm_lin, covariates = ~ valence, weights = w, se_type = "HC2", subset = sample == "gfk",
    term = "expert", inquiry = "gfk_expert", label = "Saturated, expert, gfk") +
  declare_estimator(Y_Hiscox_s ~ valence, .method = lm_lin, covariates = ~ expert, weights = w, se_type = "HC2", subset = sample == "gfk",
    term = c("valencepositive", "valencenegative", "valenceboth"), inquiry = c("gfk_positive", "gfk_negative", "gfk_both"), label = "Saturated, valence, gfk") +
  declare_estimator(Y_Hiscox_s ~ expert, .method = lm_lin, covariates = ~ valence, weights = w, se_type = "HC2", subset = sample == "original",
    term = "expert", inquiry = "original_expert", label = "Saturated, expert, original") +
  declare_estimator(Y_Hiscox_s ~ valence, .method = lm_lin, covariates = ~ expert, weights = w, se_type = "HC2", subset = sample == "original",
    term = c("valencepositive", "valencenegative", "valenceboth"), inquiry = c("original_positive", "original_negative", "original_both"), label = "Saturated, valence, original") +
  declare_test(handler = label_test(heterogeneity_test), s = "mt", label = "RI test, mt") +
  declare_test(handler = label_test(heterogeneity_test), s = "gfk", label = "RI test, gfk") +
  declare_test(handler = label_test(heterogeneity_test), s = "original", label = "RI test, original")
