# Coppock and McClellan (2019), the Hiscox free-trade experiment: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/benchmarks.csv,
# output/support_check.csv, and output/fidelity_check.csv. HX_SIMS sets the simulations; HX_SMOKE=1
# diagnoses three schedules with four simulations and writes nothing.

source("studies/coppock_mcclellan_2019_study_hiscox/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_mcclellan_2019_study_hiscox/schedules.R")

# Real data: the declared estimators on the observed outcomes ----
# The published estimates are the maintained rewrite's table_7_hiscox.csv (the archive's script 07,
# a regression of the answer on the expert statement and the valence condition). The shifted
# outcomes (design.R) and the estimator steps are selected by class and label, not by position.
source("studies/coppock_mcclellan_2019_study_hiscox/design.R")
published <-
  read_csv(path.expand(file.path(archive, "maintained/output/table_7_hiscox.csv")), show_col_types = FALSE) |>
  filter(survey == "lucid", term != "(Intercept)") |>
  transmute(
    inquiry = c(Z_Hiscox_expert = "expert", Z_Hiscox_valencepositive = "positive", Z_Hiscox_valencenegative = "negative", Z_Hiscox_valenceboth = "both")[term],
    published_estimate = estimate, published_se = std.error, published_n = nobs
  )
real_steps <- keep(unclass(design), \(step) identical(attr(step, "step_type"), "estimator") || identical(attr(step, "label"), "benchmark_shifts"))
real <- reduce(real_steps, `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  filter(estimator == "Additive") |>
  left_join(published, by = "inquiry") |>
  mutate(
    declared_n = nobs(lm_robust(Y_Hiscox ~ expert + valence, data = dat)),
    reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 & declared_n == published_n
  ) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, published_n, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)
stopifnot(nrow(real_data_check) == 4, all(real_data_check$reproduces))

# The fixed benchmarks, recomputed from the deposit ----
benchmark_fits <-
  hiscox_stacked |>
  filter(survey %in% c("hiscox", "tess", "mturk"), !is.na(Y_Hiscox)) |>
  summarize(fit = list(lm_robust(Y_Hiscox ~ Z_Hiscox_expert + Z_Hiscox_valence)), .by = survey) |>
  mutate(tidy = map(fit, \(f) as_tibble(tidy(f)))) |>
  select(survey, tidy) |>
  unnest(tidy) |>
  filter(term != "(Intercept)") |>
  transmute(
    survey = c(hiscox = "original", tess = "tess", mturk = "mturk")[survey],
    inquiry = c(Z_Hiscox_expert = "expert", Z_Hiscox_valencepositive = "positive", Z_Hiscox_valencenegative = "negative", Z_Hiscox_valenceboth = "both")[term],
    benchmark = estimate, benchmark_se = std.error
  )
# The constants typed into design.R must equal the deposit's estimates.
typed <- c(
  original_expert = original_expert, original_positive = original_positive, original_negative = original_negative, original_both = original_both,
  tess_expert = tess_expert, tess_positive = tess_positive, tess_negative = tess_negative, tess_both = tess_both,
  mturk_expert = mturk_expert, mturk_positive = mturk_positive, mturk_negative = mturk_negative, mturk_both = mturk_both
)
benchmark_fits <- benchmark_fits |> mutate(typed = typed[str_c(survey, "_", inquiry)], matches_design = abs(benchmark - typed) < 1e-12)
stopifnot(all(benchmark_fits$matches_design))
write_csv(benchmark_fits, file.path(output_dir, "benchmarks.csv"))
print(benchmark_fits, n = Inf)

real_data_extra <-
  real_estimates |>
  filter(estimator != "Additive") |>
  select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra, n = Inf)

# Diagnosis ----
sims <- as.numeric(Sys.getenv("HX_SIMS", "500"))
smoke <- Sys.getenv("HX_SMOKE") == "1"
if (smoke) {
  sims <- 4
  schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, both factors, effect = 0.1")]
  output_dir <- file.path(Sys.getenv("HX_SCRATCH"), "hx_smoke_out")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
}
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^(Y_Hiscox_Z_|tau_)")
print(count(diagnosands, design, name = "rows"))
print(count(diagnosands, estimator), n = Inf)
if (smoke) {
  print(diagnosands |> summarize(all_na_coverage = all(is.na(coverage)), .by = estimator), n = Inf)
  stop("Smoke run done; nothing else written.")
}

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# A step serves several inquiries (one per coefficient), so the outputs are relabeled from the
# step's label ("Saturated, expert") and the row's inquiry; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*")), sims = sims) |> write_csv(path)
}

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each cell's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y_Hiscox", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = 30, width = Inf)
