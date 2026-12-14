# Coppock, Green, and Porter (2026), Survey Study 4: variations for a future design ----
# Run from the repository root. The question for a follow-up is how many respondents it needs to detect
# the effect of three or six videos on party identification and the difference between them (the
# published dose-by-dose differences in means are -0.19 and -0.17 points, SEs near 0.08), and whether the
# control share, blocking on pre-treatment party identification, or fielding only the largest dose
# would buy any of it. Five models are held fixed: the ex ante effects of 0 (size), -0.1, -0.25, and
# -0.5 points for six videos (three videos get half of it), which trace out power, and the copula OLS
# model at rho = 0, a heterogeneous-effects ex post model that checks the standard errors. Every
# estimator relies only on random assignment, so no ex post model is chosen to break an assumption. The
# varied parameters are the number of respondents, the share assigned to control (the two doses split
# the rest equally), whether assignment is blocked on pre-treatment party identification (seven blocks,
# the same shares within each), and whether the three-video dose is fielded (a control and six videos
# only, the inquiry the effect of six videos). The realized respondents are a finite population, so
# every variation (the original N included) resamples respondents from the completed schedule with
# replacement. The as-run assignment, independent draws, is defined for any N, so the baseline is the
# design as run. Each axis is varied from the baseline (N = 4,631, control share 1/3, unblocked, three
# arms). Writes output/variations.csv.

source("studies/coppock_green_porter_2026_study_s4/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_green_porter_2026_study_s4/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = -0.1, slope = 0", "Ex ante, effect = -0.25, slope = 0",
  "Ex ante, effect = -0.5, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("^Y_Z_")))
rm(cell_sets)

# The stratified difference in means of Figure A.4, for one dose against the control ----
# A difference in means among respondents who answered within each level of pre-treatment party
# identification, averaged with weights equal to the number of treated respondents in the level. Its
# standard error treats each level's difference as independent with variance s1^2 / n1 + s0^2 / n0
# (a level with fewer than two respondents in an arm contributes no variance). Self-contained, so it runs
# on `multisession` workers.
stratified_dose <- function(data, treated) {
  d <- data[!is.na(data$Y) & data$Z %in% c("control", treated), , drop = FALSE]
  in_dose <- d$Z == treated
  by_level <- lapply(split(seq_len(nrow(d)), d$pid_7_pre), function(i) {
    y1 <- d$Y[i][in_dose[i]]
    y0 <- d$Y[i][!in_dose[i]]
    c(n1 = length(y1), n0 = length(y0), diff = mean(y1) - mean(y0),
      v = (if (length(y1) > 1) stats::var(y1) / length(y1) else 0) + (if (length(y0) > 1) stats::var(y0) / length(y0) else 0))
  })
  m <- do.call(rbind, by_level)
  m <- m[m[, "n1"] > 0 & m[, "n0"] > 0, , drop = FALSE]
  w <- m[, "n1"]
  estimate <- sum(w * m[, "diff"]) / sum(w)
  std_error <- sqrt(sum(w^2 * m[, "v"])) / sum(w)
  df <- sum(m[, "n1"] + m[, "n0"]) - 2 * nrow(m)
  data.frame(term = treated, estimate = estimate, std.error = std_error, statistic = estimate / std_error,
    p.value = 2 * stats::pt(-abs(estimate / std_error), df), conf.low = estimate - stats::qt(0.975, df) * std_error,
    conf.high = estimate + stats::qt(0.975, df) * std_error, df = df)
}

# The design, with the number of respondents and the control share as parameters ----
model <- variation_models[1]
n <- 4631
share <- 1 / 3

variation_simple <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_dose_3 = mean(Y_Z_dose_3 - Y_Z_control, na.rm = TRUE),
    ATE_dose_6 = mean(Y_Z_dose_6 - Y_Z_control, na.rm = TRUE),
    ATE_dose_6_vs_3 = mean(Y_Z_dose_6 - Y_Z_dose_3, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(share, rep((1 - share) / 2, 2)), conditions = c("control", "dose_3", "dose_6"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d3 = as.numeric(Z == "dose_3"),
    d6 = as.numeric(Z == "dose_6")
  ) +
  declare_estimator(Y ~ d3 + d6, .method = lm_robust, se_type = "HC2",
    term = c("d3", "d6"), inquiry = c("ATE_dose_3", "ATE_dose_6"), label = "Dose OLS") +
  declare_estimator(Y ~ d6, .method = lm_robust, se_type = "HC2", subset = Z %in% c("dose_3", "dose_6"),
    term = "d6", inquiry = "ATE_dose_6_vs_3", label = "Dose OLS dose_6_vs_3") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_3", inquiry = "ATE_dose_3", label = "Stratified dose_3") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_6", inquiry = "ATE_dose_6", label = "Stratified dose_6") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + age_pre + female_pre + educ_5_pre + white_pre,
    se_type = "HC2", term = c("Zdose_3", "Zdose_6"), inquiry = c("ATE_dose_3", "ATE_dose_6"), label = "Lin") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + age_pre + female_pre + educ_5_pre + white_pre,
    se_type = "HC2", subset = Z %in% c("dose_3", "dose_6"), term = "Zdose_6", inquiry = "ATE_dose_6_vs_3", label = "Lin dose_6_vs_3")

# The blocked version: the same shares within each level of pre-treatment party identification ----
variation_blocked <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_dose_3 = mean(Y_Z_dose_3 - Y_Z_control, na.rm = TRUE),
    ATE_dose_6 = mean(Y_Z_dose_6 - Y_Z_control, na.rm = TRUE),
    ATE_dose_6_vs_3 = mean(Y_Z_dose_6 - Y_Z_dose_3, na.rm = TRUE)
  ) +
  declare_assignment(Z = block_ra(blocks = pid_7_pre, prob_each = c(share, rep((1 - share) / 2, 2)), conditions = c("control", "dose_3", "dose_6"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d3 = as.numeric(Z == "dose_3"),
    d6 = as.numeric(Z == "dose_6")
  ) +
  declare_estimator(Y ~ d3 + d6, .method = lm_robust, se_type = "HC2",
    term = c("d3", "d6"), inquiry = c("ATE_dose_3", "ATE_dose_6"), label = "Dose OLS") +
  declare_estimator(Y ~ d6, .method = lm_robust, se_type = "HC2", subset = Z %in% c("dose_3", "dose_6"),
    term = "d6", inquiry = "ATE_dose_6_vs_3", label = "Dose OLS dose_6_vs_3") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_3", inquiry = "ATE_dose_3", label = "Stratified dose_3") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_6", inquiry = "ATE_dose_6", label = "Stratified dose_6") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + age_pre + female_pre + educ_5_pre + white_pre,
    se_type = "HC2", term = c("Zdose_3", "Zdose_6"), inquiry = c("ATE_dose_3", "ATE_dose_6"), label = "Lin") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + age_pre + female_pre + educ_5_pre + white_pre,
    se_type = "HC2", subset = Z %in% c("dose_3", "dose_6"), term = "Zdose_6", inquiry = "ATE_dose_6_vs_3", label = "Lin dose_6_vs_3") +
  declare_estimator(Y ~ d3 + d6, .method = lm_robust, fixed_effects = ~ pid_7_pre, se_type = "HC2",
    term = c("d3", "d6"), inquiry = c("ATE_dose_3", "ATE_dose_6"), label = "Block FE")

# Only the control and the largest dose are fielded: the inquiry is the effect of six videos ----
variation_ends <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(ATE_dose_6 = mean(Y_Z_dose_6 - Y_Z_control, na.rm = TRUE)) +
  declare_assignment(Z = simple_ra(N, prob_each = c(share, 1 - share), conditions = c("control", "dose_6"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(d6 = as.numeric(Z == "dose_6")) +
  declare_estimator(Y ~ d6, .method = lm_robust, se_type = "HC2", term = "d6", inquiry = "ATE_dose_6", label = "Dose OLS dose_6") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_6", inquiry = "ATE_dose_6", label = "Stratified dose_6") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + age_pre + female_pre + educ_5_pre + white_pre,
    se_type = "HC2", term = "Zdose_6", inquiry = "ATE_dose_6", label = "Lin dose_6")

# Size recheck: the zero-effect model at the as-run size and 2,000 simulations ----
# CGP_S4_RECHECK=1 runs only this and writes output/variations_size_recheck.csv.
if (Sys.getenv("CGP_S4_RECHECK") == "1") {
  recheck <-
    as_tibble(diagnose_design(redesign(variation_simple, model = variation_models[1]), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df) |>
    transmute(model, estimator, inquiry, sims = n_sims, power, coverage)
  write_csv(recheck, file.path(output_dir, "variations_size_recheck.csv"))
  print(recheck, n = Inf)
  quit(save = "no")
}

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CGP_S4_SIMS", "500"))
sizes <- c(2316, 4631, 9262, 18524)
by_n <- redesign(variation_simple, model = variation_models, n = sizes)
by_share <- redesign(variation_simple, model = variation_models, share = c(0.4, 0.5))
blocked_by_n <- redesign(variation_blocked, model = variation_models, n = sizes)
ends_by_n <- redesign(variation_ends, model = variation_models, n = sizes)
ends_by_share <- redesign(variation_ends, model = variation_models, share = c(0.4, 0.5))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(list(by_n, FALSE, "all"), list(by_share, FALSE, "all"), list(blocked_by_n, TRUE, "all"), list(ends_by_n, FALSE, "ends"), list(ends_by_share, FALSE, "ends")) |>
  map(\(x) as_tibble(diagnose_design(x[[1]], sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |> mutate(blocked = x[[2]], doses = x[[3]])) |>
  list_rbind() |>
  mutate(
    method = str_trim(str_remove(estimator, fixed(str_remove(inquiry, "^ATE_")))),
    n = replace_na(n, 4631),
    share = replace_na(share, 1 / 3),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, blocked, doses, estimator, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
stopifnot(nrow(variations) == 5 * (4 + 2) * 8 + 5 * 4 * 10 + 5 * (4 + 2) * 3)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
