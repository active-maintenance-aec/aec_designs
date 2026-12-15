# Coppock and McClellan (2019), the Hiscox free-trade experiment: variations for a future design ----
# Run from the repository root. The question for a future convenience-sample replication is how many
# respondents it needs to detect the four free-trade effects and to tell them from a benchmark's, so the
# variations keep the four effects and the differences from the three fixed benchmarks (design.R).
# Five models are held fixed: ex ante effects in the "both factors" pattern at 0.05 and 0.1 (expert
# raises support by the size; the positive, negative, and both valence conditions lower it by half the
# size, the size, and the size), which trace out power; the zero-effect model, which checks size; the
# original study's published effects, under which each difference from the original's is zero; and the
# copula OLS model at rho = 0, a heterogeneous-effects ex post model that checks the standard errors.
# The three compared estimators (Additive, the published regression; Saturated; and Lin, adding the five
# demographics) rely only on random assignment, so no ex post model is chosen to break an assumption.
# The varied parameters are the number of respondents, the probability of the expert statement (as run
# 0.5), and the share of respondents assigned the valence control (as run one quarter; the variance-minimizing
# share for three treated conditions against one control is sqrt(3) / (sqrt(3) + 3) = 0.366, and the other
# three conditions split the rest equally). Blocking is not varied: the covariates are five demographics,
# and Lin's adjustment on them gains under 10 percent in SD (diagnose.R). The realized respondents are a
# finite population, so every variation (the original N included) resamples respondents from the completed
# schedule with replacement. The as-run assignment, independent draws, is defined for any N, so the
# baseline is the design as run. Each axis is varied from the baseline (N = 1,811, expert share 0.5,
# control share 0.25). Each design's diagnosands are written to output/cells/ as it finishes, and a rerun
# reads the cells it finds there (delete the folder after any change to the design). Writes
# output/variations.csv. With VARIATIONS_RECHECK=1 it reruns the zero-effect model over the sample sizes
# at 2,000 simulations and writes output/variations_size_recheck.csv instead.

source("studies/coppock_mcclellan_2019_study_hiscox/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_mcclellan_2019_study_hiscox/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
check <- check_schedules(schedules, output_dir, "^(Y_Hiscox_Z_|tau_)")
print(check)
stopifnot(max(check$max_difference) == 0, sum(check$na_mismatch) == 0)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Sharp null", "Ex ante, both factors, effect = 0.05", "Ex ante, both factors, effect = 0.1", "Ex ante, original effects", "Copula OLS, rho = 0")
stopifnot(all(variation_models %in% models$design))
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("^(Y_Hiscox_Z_|tau_)")))
rm(cell_sets)

# The design, with the number of respondents and the two shares as parameters ----
model <- variation_models[1]
n <- 1811
share <- 0.5
control_share <- 0.25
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

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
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
    expert = simple_ra(N, prob = share),
    valence = simple_ra(N, prob_each = c(control_share, rep((1 - control_share) / 3, 3)), conditions = c("control", "positive", "negative", "both"))
  ) +
  declare_measurement(
    Z = factor(ifelse(expert == 1, ifelse(valence == "control", "expert", paste0("expert_", valence)), as.character(valence)), levels = cells),
    Y_Hiscox = reveal_outcomes(Y_Hiscox ~ Z)
  ) +
  declare_measurement(
    Y_original = Y_Hiscox - original_expert * expert - original_positive * (valence == "positive") - original_negative * (valence == "negative") - original_both * (valence == "both"),
    Y_tess = Y_Hiscox - tess_expert * expert - tess_positive * (valence == "positive") - tess_negative * (valence == "negative") - tess_both * (valence == "both"),
    Y_mturk = Y_Hiscox - mturk_expert * expert - mturk_positive * (valence == "positive") - mturk_negative * (valence == "negative") - mturk_both * (valence == "both")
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

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df drops a
# parameter that a redesign() did not vary, so the defaults are filled after binding.
recheck <- Sys.getenv("VARIATIONS_RECHECK") == "1"
sims <- if (recheck) 2000 else as.numeric(Sys.getenv("HX_SIMS", "500"))
sizes <- c(500, 1000, 1811, 3600, 7200, 14400, 28800)
by_n <- redesign(variation, model = if (recheck) variation_models[1] else variation_models, n = sizes)
by_share <- redesign(variation, model = variation_models, share = c(0.3, 0.7))
by_control <- redesign(variation, model = variation_models, control_share = 0.366)
all_designs <- if (recheck) by_n else c(by_n, by_share, by_control)

cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells_done <- imap(unname(all_designs), \(design, i) {
  path <- file.path(cell_dir, str_c(if (recheck) "recheck_" else "variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i, " of ", length(all_designs))
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

# The model's parameters are columns joined from models.csv, so a page never parses a model label.
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  cells_done |>
  list_rbind() |>
  # A recheck varies n only, and a cell drops any parameter its redesign() did not vary.
  bind_rows(tibble(n = numeric(), share = numeric(), control_share = numeric())) |>
  mutate(
    method = str_remove(estimator, ",.*"),
    n = replace_na(n, 1811),
    share = replace_na(share, 0.5),
    control_share = replace_na(control_share, 0.25),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope, arm), by = "model") |>
  select(model, family, rho, effect, slope, arm, n, share, control_share, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, if (recheck) "variations_size_recheck.csv" else "variations.csv"))
print(variations, n = 40, width = Inf)
