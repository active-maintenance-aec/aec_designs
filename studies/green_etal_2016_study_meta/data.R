# Green et al. (2016), the fixed-effects meta-analysis across the four experiments: the data ----
# The paper pools the four experiments' covariate-adjusted weighted regressions (Model 2 of Tables 3 to 6) by
# inverse-variance weighting, separately for the direct and the spillover effect (Table 7). The unit is the experiment:
# one estimate and one published standard error per experiment per cell. This script reads the maintained
# reproduction's Table 7 and checks each experiment's estimate and standard error against the real-data check of the
# declared experiment (studies 1 to 4), so the meta-study's inputs are the declared studies' own published values.
# Writes output/estimates.csv and output/parameters.csv. Run from the repository root.

library(tidyverse)
library(metafor)

repro <- "~/git_projects/active_maintenance/green_etal_2016/maintained/output"
output_dir <- "studies/green_etal_2016_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

table_7 <- read_csv(file.path(repro, "table_7_pooled.csv"), show_col_types = FALSE)
table_2 <- read_csv(file.path(repro, "table_2_ns.csv"), show_col_types = FALSE)

estimates <-
  table_7 |>
  filter(experiment != "Pooled") |>
  transmute(
    cell = if_else(arm == "Treated", "direct", "spillover"), experiment, estimate, se = std.error,
    study = c("Experiment 1" = "green_etal_2016_study_1", "Experiment 2" = "green_etal_2016_study_2", "Experiment 3" = "green_etal_2016_study_3", "Experiment 4" = "green_etal_2016_study_4")[experiment]
  ) |>
  left_join(select(table_2, experiment = study, units = Total), by = "experiment") |>
  arrange(cell, experiment)

# Each experiment's estimate and SE against the declared study's real-data check (IPW covariates, Model 2) ----
declared <-
  estimates |>
  distinct(study) |>
  pull(study) |>
  map(\(s) read_csv(file.path("studies", s, "output", "real_data_check.csv"), show_col_types = FALSE) |>
    filter(estimator == "IPW covariates") |>
    transmute(study = s, cell = if_else(inquiry == "ATE_direct", "direct", "spillover"), declared_estimate = declared_estimate, declared_se = declared_se)) |>
  list_rbind()
estimates <-
  estimates |>
  left_join(declared, by = c("study", "cell")) |>
  mutate(estimate_gap = estimate - declared_estimate, se_gap = se - declared_se)
stopifnot(nrow(estimates) == 8, all(abs(estimates$estimate_gap) < 1e-8), all(abs(estimates$se_gap) < 1e-8))
write_csv(estimates, file.path(output_dir, "estimates.csv"))
print(estimates)

# Parameters of the published model: the fixed-effects mean (the paper's pooled estimate) and tau by DL and REML ----
parameters <-
  estimates |>
  group_by(cell) |>
  group_modify(\(d, key) {
    fe <- rma(yi = d$estimate, sei = d$se, method = "FE")
    dl <- rma(yi = d$estimate, sei = d$se, method = "DL")
    reml <- rma(yi = d$estimate, sei = d$se, method = "REML")
    tibble(experiments = nrow(d), mu_fe = as.numeric(fe$beta), mu_fe_se = fe$se, tau_dl = sqrt(dl$tau2), tau_reml = sqrt(reml$tau2),
      q = fe$QE, q_p = fe$QEp, mu_mean = mean(d$estimate), median_se = median(d$se), min_se = min(d$se), max_se = max(d$se))
  }) |>
  ungroup()
write_csv(parameters, file.path(output_dir, "parameters.csv"))
print(parameters, width = Inf)
