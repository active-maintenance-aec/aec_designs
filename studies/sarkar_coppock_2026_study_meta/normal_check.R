# Sarkar and Coppock (2026): the respondent-level check of the normal approximation ----
# The experiment-level design draws each study's estimate from a normal distribution centred on its true effect at the
# published SE, independently across studies. This script checks that on respondents in three studies of typical size
# (278 to 1,291 respondents): Cheeseman and Peiffer (2023) Study 1, a three-arm survey experiment (control, a secular
# message, a religious message) that supplies a religious message estimate and a religious gloss estimate; De Mora et al.
# (2024) Study 1, weighted, with control, a religious message, and the message with an endorsement (a religious message
# estimate and a religious endorsement estimate); and McDaniel and Miller (2018), whose two studies share one control group
# (five arms; two religious message and two religious gloss estimates). Each estimate is the deposit's own regression (the
# outcome on the treated indicator and the study's covariates, HC2, weights where the study has them), refit after the arm
# labels are re-randomized across all of the study's respondents (complete random assignment with the realized arm sizes).
# Two models: the sharp null, and a constant effect of 0.01 (the pooled religious message estimate is 0.012) for every
# respondent in a religious-message-bearing arm, kept on the outcome's support. 500 simulations per model. The first block of the
# output confirms the refit on the real labels reproduces the published estimates and SEs. The correlations between the
# estimates of one study, under the sharp null, are the error correlations the experiment-level design takes as 0 (its
# published model) and 0.5. Run from the repository root.

suppressMessages({
  library(tidyverse)
  library(estimatr)
})

archive <- "~/git_projects/active_maintenance/sarkar_coppock_2026/original_extracted/sarkar_coppock_replication_archive"
output_dir <- "studies/sarkar_coppock_2026_study_meta/output"
sims <- if (identical(Sys.getenv("SARKAR_SMOKE"), "1")) 5 else 500
set.seed(343)
effect <- 0.01

cleaned <- \(f) read_rds(file.path(archive, "cleaned_data", f))
published <- \(f) read_rds(file.path(archive, "estimates", f)) |> select(estimate, std.error)

# Study specifications: data, the arm column, weights, and the published estimands ----
# Each estimand: its name, the treated and comparison arm, the covariate formula, the outcome (a function of the base
# outcome), and the deposit file with the published estimate.
cheeseman <- cleaned("cheeseman_peiffer_2023_study_1_cleaned.rds") |> mutate(Z = as.character(Z), base = Y)
demora <- cleaned("demora_etal_2024_study_1_cleaned.rds") |> mutate(base = Y)
mcdaniel <- cleaned("mcdaniel_miller_2018_cleaned.rds") |> filter(!is.na(Z)) |> mutate(Z = as.character(Z), base = redistribution_index)

studies <- list(
  cheeseman = list(
    data = cheeseman, weights = NULL, religious = "Religious message",
    estimands = tribble(
      ~name, ~treated, ~comparison, ~covariates, ~sign, ~file,
      "religious message", "Religious message", "Control", "woman + age + income_bracket + education", 1, "cheeseman_peiffer_2023_study_1_ate_rm.rds",
      "religious gloss", "Religious message", "Secular message", "woman + age + income_bracket + education", 1, "cheeseman_peiffer_2023_study_1_ate_rg.rds")),
  demora = list(
    data = demora, weights = "weights", religious = c("Religious Message", "Religious Message and Religous Endorsement"),
    estimands = tribble(
      ~name, ~treated, ~comparison, ~covariates, ~sign, ~file,
      "religious message", "Religious Message", "Control", "pid7 + woman + education + birthyr + religiosity_proxy", 1, "demora_etal_2024_study_1_ate_rm.rds",
      "religious endorsement", "Religious Message and Religous Endorsement", "Religious Message", "pid7 + woman + education + birthyr + religiosity_proxy", 1, "demora_etal_2024_study_1_ate_re.rds")),
  mcdaniel = list(
    data = mcdaniel, weights = NULL, religious = c("Equality religious", "Individual religious"),
    estimands = tribble(
      ~name, ~treated, ~comparison, ~covariates, ~sign, ~file,
      "religious message (study 1)", "Equality religious", "Control", "pid_7 + religion_3", 1, "mcdaniel_miller_2018_study_1_ate_rm.rds",
      "religious gloss (study 1)", "Equality religious", "Equality secular", "pid_7 + religion_3", 1, "mcdaniel_miller_2018_study_1_ate_rg.rds",
      "religious message (study 2)", "Individual religious", "Control", "pid_7 + religion_3", -1, "mcdaniel_miller_2018_study_2_ate_rm.rds",
      "religious gloss (study 2)", "Individual religious", "Individual secular", "pid_7 + religion_3", -1, "mcdaniel_miller_2018_study_2_ate_rg.rds")))

# One fit of every estimand in a study, given arm labels and outcomes ----
fit_estimands <- function(spec, d, arm, base) {
  pmap(spec$estimands, \(name, treated, comparison, covariates, sign, file) {
    keep <- arm %in% c(treated, comparison)
    outcome <- sign * base[keep]
    treat <- as.numeric(arm[keep] == treated)
    dd <- d[keep, ]
    dd$treat <- treat
    dd$y <- outcome
    fit <- lm_robust(as.formula(str_c("y ~ treat + ", covariates)), data = dd, weights = if (is.null(spec$weights)) NULL else dd[[spec$weights]])
    tibble(name = name, estimate = fit$coefficients[["treat"]], std.error = fit$std.error[["treat"]])
  }) |>
    list_rbind()
}

run_study <- function(label, spec) {
  d <- spec$data
  arm0 <- d$Z
  real <- fit_estimands(spec, d, arm0, d$base)
  pub <- spec$estimands |> mutate(published = map(file, published)) |> unnest(published) |> select(name, published_estimate = estimate, published_se = std.error)
  reproduction <- real |> inner_join(pub, by = "name") |> mutate(study = label, n = nrow(d), estimate_gap = estimate - published_estimate, se_gap = std.error - published_se)
  stopifnot(nrow(reproduction) == nrow(spec$estimands), max(abs(reproduction$estimate_gap)) < 1e-8, max(abs(reproduction$se_gap)) < 1e-8)
  lo <- min(d$base, na.rm = TRUE)
  hi <- max(d$base, na.rm = TRUE)
  religious_base <- pmin(pmax(d$base + effect, lo), hi)
  draws <-
    c("Sharp null", "Constant effect") |>
    map(\(model) {
      map(seq_len(sims), \(i) {
        arm <- sample(arm0)
        base <- if (model == "Sharp null") d$base else if_else(arm %in% spec$religious, religious_base, d$base)
        fit_estimands(spec, d, arm, base) |> mutate(sim = i)
      }) |>
        list_rbind() |>
        mutate(model = model)
    }) |>
    list_rbind() |>
    left_join(real |> select(name, published_se = std.error), by = "name") |>
    mutate(study = label)
  # The true effect of a constant-effect model: the mean of the treated minus the untreated outcome, in the estimand's sign
  truths <- spec$estimands |> mutate(true_effect = sign * mean(religious_base - d$base, na.rm = TRUE)) |> select(name, true_effect)
  list(reproduction = reproduction, draws = draws |> left_join(truths, by = "name") |> mutate(truth = if_else(model == "Sharp null", 0, true_effect)) |> select(-true_effect))
}

results <- imap(studies, \(spec, label) run_study(label, spec))
reproduction <- results |> map("reproduction") |> list_rbind()
write_csv(reproduction, file.path(output_dir, "normal_check_reproduction.csv"))
print(reproduction)

# Summaries per estimand. The gate: SD ratio (SD of the re-randomized estimates over the published SE) near 1, the two-sided
# tail rate near 0.05, and the mean error near 0 under the sharp null. Under the constant effect the truth is the clipped
# average effect, but the published SE is the same real-data SE. ----
moment <- function(x, k) mean((x - mean(x))^k) / mean((x - mean(x))^2)^(k / 2)
draws <- results |> map("draws") |> list_rbind()
normal_check <-
  draws |>
  summarize(
    mean_error = mean(estimate - truth), sd_estimate = sd(estimate), mean_se_estimate = mean(std.error),
    skewness = moment(estimate, 3), excess_kurtosis = moment(estimate, 4) - 3,
    ks_p = suppressWarnings(ks.test(estimate, "pnorm", mean(estimate), sd(estimate))$p.value),
    tail_two_sided = mean(abs(estimate - truth) > 1.96 * first(published_se)), published_se = first(published_se),
    .by = c(study, name, model)) |>
  mutate(sd_ratio = sd_estimate / published_se, se_ratio = mean_se_estimate / published_se, sims = sims)
write_csv(normal_check, file.path(output_dir, "normal_check.csv"))
print(normal_check, n = Inf, width = Inf)

# Correlations between a study's estimates under re-randomization: the shared arm makes them correlated ----
corr <-
  draws |>
  filter(model == "Sharp null") |>
  select(study, sim, name, estimate) |>
  pivot_wider(names_from = name, values_from = estimate) |>
  group_by(study) |>
  group_map(\(g, key) {
    cols <- setdiff(names(g), c("sim", "study"))
    cols <- cols[map_lgl(cols, \(x) !all(is.na(g[[x]])))]
    combn(cols, 2, simplify = FALSE) |> map(\(p) tibble(study = key$study, estimate_1 = p[[1]], estimate_2 = p[[2]], simulated_corr = cor(g[[p[[1]]]], g[[p[[2]]]]))) |> list_rbind()
  }) |>
  list_rbind()
write_csv(corr, file.path(output_dir, "normal_check_corr.csv"))
print(corr)
