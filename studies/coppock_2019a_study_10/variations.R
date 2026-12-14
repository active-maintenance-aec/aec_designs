# Coppock (2019), Studies 10 and 11: variations for a future design ----
# Run from the repository root. A follow-up would run the free-trade experiment on a new sample
# and ask how far its effects agree with the earlier samples', so the inquiries kept are the
# per-sample effects and the eight cross-sample differences (original minus MTurk, GfK minus
# MTurk). Holds five models fixed: ex ante effects of 0.2 in every sample ("same"), and 0.2 and 0.3 in
# MTurk with half that in GfK and the original ("differs", so the cross-sample differences are
# -0.1 and -0.15 on the expert and valence effects in the pattern "both factors"), which trace out the power of
# a difference; the constant effect at each sample's observed difference, in which the samples differ
# as the data say; and Copula OLS at rho = 0, a heterogeneous-effects model that checks the standard
# errors. Both compared estimators (the additive fit the paper reports, and Lin's interacted
# fit) rely only on random assignment, so no ex post model is chosen to break an assumption.
# Varies the total number of respondents (the three samples are resampled together, so their shares
# of the total vary from draw to draw around the realized 0.44, 0.32, and 0.24) and the probability of
# the expert statement in the MTurk and GfK samples (the original's stays 0.4). The deposit has no
# pre-treatment covariate, so blocking and adjustment are untested. The realized respondents are a finite
# population, so every variation (the realized N included) resamples rows from the completed schedule
# with replacement. The as-run assignment, independent draws, is defined for any N, so the baseline
# variation is the design as run. Each axis is varied from the baseline (N = 6,705, expert share 0.5).
# Writes output/variations.csv.

source("studies/coppock_2019a_study_10/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_2019a_study_10/schedules.R")
print(check_schedules(schedules, output_dir, "^(Y_Hiscox_Z_|tau_)"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, both factors, same, effect = 0.2", "Ex ante, both factors, differs, effect = 0.2", "Ex ante, both factors, differs, effect = 0.3",
  "Constant, sample-specific DIM", "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) select(s, -unit, -expert, -valence, -Y_Hiscox))

# The design, with the number of respondents and the expert share as parameters ----
model <- variation_models[1]
n <- 6705
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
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
    diff_gfk_both = weighted.mean(tau_both, w * (sample == "gfk"), na.rm = TRUE) - weighted.mean(tau_both, w * (sample == "mt"), na.rm = TRUE)
  ) +
  declare_assignment(
    expert = ifelse(sample == "original", simple_ra(N, prob = 0.4), simple_ra(N, prob = share)),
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
    term = c("valencepositive", "valencenegative", "valenceboth"), inquiry = c("original_positive", "original_negative", "original_both"), label = "Saturated, valence, original")

# Diagnosis ----
# Each axis is varied from the baseline, each under every held model. diagnosands_df drops a parameter
# that a redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("C19_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(3000, 6705, 12000, 20000))
by_share <- redesign(variation, model = variation_models, share = c(0.3, 0.7))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_remove(estimator, ",.*"),
    n = replace_na(n, 6705),
    share = replace_na(share, 0.5)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope, arm, pattern), by = "model") |>
  select(model, family, rho, effect, slope, arm, pattern, n, share, inquiry, term, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = 40, width = Inf)
