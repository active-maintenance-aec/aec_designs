# Coppock (2019), Studies 10 and 11: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/ri_check.csv, output/arm_check.csv, output/support_check.csv,
# and output/fidelity_check.csv. The randomization-inference tests are diagnosed separately
# (diagnose_ri.R): one test costs about 0.7 seconds, so the twelve are 8 seconds per simulation.

source("studies/coppock_2019a_study_10/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_2019a_study_10/schedules.R")

# Diagnosis, without the randomization-inference tests ----
source("studies/coppock_2019a_study_10/design.R")
sims <- as.numeric(Sys.getenv("C19_SIMS", "500"))
# The schedules are too large to copy into every design (25 schedules of 6,705 rows), so each model is diagnosed alone.
diagnosands <- diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "^(Y_Hiscox_Z_|tau_)",
  design_file = "studies/coppock_2019a_study_10/design_without_tests.R")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# A step serves several inquiries (one per coefficient), so the outputs are relabeled from the
# step's label ("Additive, mt") and the row's inquiry; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = 40, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The published estimates are Table A1 and Online Appendix Table 11: a weighted lm_robust (HC2) of the
# standardized outcome on expert and valence within each sample.
maintained <- "~/git_projects/active_maintenance/coppock_2019a/maintained/output"
published <-
  read_rds(file.path(maintained, "analysis_results.rds")) |>
  filter(study == "free_trade") |>
  transmute(
    inquiry = str_c(sample, "_", str_remove(term, "^Z_Hiscox_(valence)?")),
    published_estimate = est, published_se = se
  )

real <- reduce(unclass(design)[5:15], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  filter(str_detect(estimator, "^Additive, (mt|gfk|original)$")) |>
  left_join(published, by = "inquiry") |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Not in the paper: the declared differences, Lin estimates, and correlations on the real data ----
real_data_extra <-
  real_estimates |>
  filter(!str_detect(estimator, "^Additive, (mt|gfk|original)$")) |>
  select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra, n = Inf)

# The randomization-inference test: the deposit's comparison statistic and its p-value ----
# The paper's Table 2 counts the comparisons with max p <= 0.05. The observed KS statistics and the
# difference in means are deterministic and must agree with the maintained rewrite's; the p-values
# are permutation draws, so they agree up to simulation error, which is the declared test's own
# size noise. Both run the deposit's function on the declared data.
ri_published <- read_rds(file.path(maintained, "ri_results.rds")) |> filter(study == "free_trade")
set.seed(343)
ri_real <-
  map(levels(dat$sample), \(s) {
    d <- filter(dat, sample == s)
    bind_rows(
      homogenous_fx_test(Y_Hiscox_s, expert, data = d, verbose = FALSE)$summary_df,
      homogenous_fx_test(Y_Hiscox_s, valence, data = d, verbose = FALSE)$summary_df
    ) |>
      mutate(sample = s)
  }) |>
  list_rbind() |>
  as_tibble()
ri_check <-
  ri_real |>
  left_join(ri_published, by = c("sample", "condition_names"), suffix = c("_declared", "_published")) |>
  transmute(sample, comparison = condition_names, ks_declared = ks_obs_declared, ks_published = ks_obs_published,
    ate_declared = ATEs_declared, ate_published = ATEs_published,
    max_p_declared = max_pval_declared, max_p_published = max_pval_published,
    reproduces = abs(ks_declared - ks_published) < 1e-8 & abs(ate_declared - ate_published) < 1e-8)
write_csv(ri_check, file.path(output_dir, "ri_check.csv"))
print(ri_check, n = Inf, width = Inf)

# Arms and the declared samples against the paper's counts ----
arm_check <-
  dat |>
  summarize(rows = n(), answered = sum(!is.na(Y_Hiscox)), expert_share = mean(expert), .by = c(sample, Z)) |>
  arrange(sample, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each cell's imputed potential outcomes against its observed outcomes, by sample ----
fidelity_check <-
  map(levels(dat$sample), \(s) {
    in_sample <- dat$sample == s
    check_fidelity(map(schedules, \(x) x[in_sample, ]), dat[in_sample, ], "Y_Hiscox", "Z", support, weights = "w") |> mutate(sample = s)
  }) |>
  list_rbind()
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = 30, width = Inf)
