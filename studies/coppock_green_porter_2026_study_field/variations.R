# Coppock, Green, and Porter (2026), field experiment: variations for a future design ----
# Run from the repository root. Holds three ex ante models fixed (no effect and effects of 0.02
# and 0.03 SD on every outcome, each from the household-effects copula's control outcomes) and the
# household-effects copula, an ex post model whose effects vary from person to person and whose
# residuals are shared within households, so it checks the household-clustered standard errors and
# coverage. Every estimator relies only on random assignment, so there is no ex post model under
# which one estimator's assumption fails and the other's holds. Varies the number of blocks (as a
# larger partner list or more partner organizations would), whether households are assigned within
# blocks, and the estimator: the published adjustment for party and organization, the same plus the
# pre-treatment partisanship index, and block fixed effects. Blocking on a pre-treatment index is
# not a variation here because the blocks are fixed by the partners' lists; adjusting for the
# pre-treatment index is the measurement variation. The realized people are a finite population, so
# every variation (the original N included) resamples whole blocks of households from the completed
# schedule with replacement, renumbers the draws as new blocks and households, and assigns households
# by block_and_cluster_ra() at probability 0.5. Resampling blocks keeps the block and household
# structure; the as-run assignment is defined on the realized block labels, and the labels of a
# resample stand in for them. The post-attrition block groups of Figure B.6 are defined from the
# realized arms and do not survive resampling, so the fixed-effects estimator here uses the
# randomization blocks. The response rate (41 percent for organization 1, 8 percent for
# organization 2) is held at the realized responders, and varying it is untested. Writes
# output/variations.csv.

source("studies/coppock_green_porter_2026_study_field/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/coppock_green_porter_2026_study_field/schedules.R")
# Gate: the rebuilt schedules equal the saved ones (matched = saved, na_mismatch = 0, and
# max_difference at machine precision) before models.csv is joined below.
print(check_schedules(schedules, output_dir, "_Z_(control|treatment)$"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante household, effect = 0", "Ex ante household, effect = 0.02", "Ex ante household, effect = 0.03",
  "Copula OLS, household effects")
schedules <- map(schedules[variation_models], \(s) {
  select(s, org, org2, pid_3_pre_nona, democrat, independent, republican, blocks, hhid_anon,
    identification_pre, identification_pre_missing, evaluation_pre, evaluation_pre_missing,
    matches("^(party_id|evaluation|identification)(_Z_(control|treatment))?$"))
})

# The design, with the number of blocks and the blocking as parameters ----
# resample_blocks() draws whole blocks with replacement and numbers the draws as new blocks and
# households, so a block drawn twice is two blocks.
resample_blocks <- function(data, n_blocks) {
  drawn <- sample(unique(data$blocks), n_blocks, replace = TRUE)
  dplyr::tibble(draw = seq_along(drawn), block_label = drawn) |>
    dplyr::left_join(dplyr::mutate(data, block_label = blocks), by = "block_label", relationship = "many-to-many") |>
    dplyr::mutate(blocks = as.character(draw), hhid_anon = stringr::str_c(draw, "_", hhid_anon)) |>
    dplyr::select(-draw, -block_label)
}

# One declaration per model, with only that model's schedule in its environment: redesign() copies
# every schedule into every design, and the copies exceed future.globals.maxSize.
declare_variation <- function(schedules, model) {
  n_blocks <- 7458
  blocked <- TRUE
  declare_model(data = schedules[[model]], n_blocks = n_blocks, handler = resample_blocks) +
  declare_inquiry(
    ATE_party_id = mean(party_id_Z_treatment - party_id_Z_control, na.rm = TRUE),
    ATE_evaluation = mean(evaluation_Z_treatment - evaluation_Z_control, na.rm = TRUE),
    ATE_identification = mean(identification_Z_treatment - identification_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(Z = if (blocked) {
    block_and_cluster_ra(blocks = blocks, clusters = hhid_anon, prob = 0.5, conditions = c("control", "treatment"), check_inputs = FALSE)
  } else {
    cluster_ra(clusters = hhid_anon, prob = 0.5, conditions = c("control", "treatment"), check_inputs = FALSE)
  }) +
  declare_measurement(
    party_id = reveal_outcomes(party_id ~ Z),
    evaluation = reveal_outcomes(evaluation ~ Z),
    identification = reveal_outcomes(identification ~ Z)
  ) +
  declare_estimator(party_id ~ Z + pid_3_pre_nona + org, .method = lm_robust, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_party_id", label = "Published party_id") +
  declare_estimator(party_id ~ Z + pid_3_pre_nona + org + identification_pre + identification_pre_missing, .method = lm_robust,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_party_id", label = "OLS pre party_id") +
  declare_estimator(party_id ~ Z, .method = lm_robust, fixed_effects = ~blocks, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_party_id", label = "Block FE party_id") +
  declare_estimator(evaluation ~ Z + pid_3_pre_nona + org, .method = lm_robust, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_evaluation", label = "Published evaluation") +
  declare_estimator(evaluation ~ Z + pid_3_pre_nona + org + evaluation_pre + evaluation_pre_missing, .method = lm_robust,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_evaluation", label = "OLS pre evaluation") +
  declare_estimator(evaluation ~ Z, .method = lm_robust, fixed_effects = ~blocks, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_evaluation", label = "Block FE evaluation") +
  declare_estimator(identification ~ Z + pid_3_pre_nona + org, .method = lm_robust, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_identification", label = "Published identification") +
  declare_estimator(identification ~ Z + pid_3_pre_nona + org + identification_pre + identification_pre_missing, .method = lm_robust,
    clusters = hhid_anon, se_type = "stata", term = "Ztreatment", inquiry = "ATE_identification", label = "OLS pre identification") +
  declare_estimator(identification ~ Z, .method = lm_robust, fixed_effects = ~blocks, clusters = hhid_anon, se_type = "stata",
    term = "Ztreatment", inquiry = "ATE_identification", label = "Block FE identification")
}

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df drops a
# parameter that a redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("CGP26_SIMS", "500"))
diagnose_variations <- function(...) {
  map(variation_models, \(m) {
    designs <- redesign(declare_variation(schedules[m], m), model = m, ...)
    as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  }) |>
    list_rbind()
}

# The model's parameters are columns joined from models.csv, so a page never parses a model label.
models_joined <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  bind_rows(diagnose_variations(n_blocks = c(7458, 14916, 29832)), diagnose_variations(blocked = FALSE)) |>
  mutate(
    method = str_remove(estimator, " \\w+$"),
    n_blocks = replace_na(n_blocks, 7458),
    blocked = replace_na(blocked, TRUE)
  ) |>
  left_join(select(models_joined, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n_blocks, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
