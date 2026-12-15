# Coppock et al. (2023): recheck of the near-0.8 crossing at 4,000 simulations ----
# Run from the repository root. Sources the declaration in variations.R (everything before its
# "# Diagnosis" section), then diagnoses only the cell that decides the page's size recommendation:
# the 2-point misinformation effect at 13,222 rows (scale 0.25, 24 experiments, control share 1/3),
# where the pooled random-effects estimator with covariates had power 0.78 in 500 simulations and the
# page recommends the next size (26,444 rows). CR_SIMS sets the simulations (default 4,000).
# Writes output/crossing_recheck.csv.

lines <- readLines("studies/coppock_etal_2023_study_1/variations.R")
eval(parse(text = lines[seq_len(grep("^# Diagnosis", lines) - 1)]))
plan(multisession, workers = 2)

sims <- as.numeric(Sys.getenv("CR_SIMS", "4000"))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE)
model <- "Ex ante, misinformation arm, effect = 2, slope = 0"

new <-
  as_tibble(diagnose_design(redesign(variation, model = model, scale = 0.25), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  mutate(method = estimator, scale = 0.25, n_experiments = 24, share = 1 / 3, n = round(scale * rows_in[["24"]]))

recheck <-
  new |>
  select(model, n, scale, n_experiments, share, inquiry, method, sims = n_sims, power_new = power) |>
  left_join(
    select(old, model, n, scale, n_experiments, share, inquiry, method, power_old = power),
    by = c("model", "n", "scale", "n_experiments", "share", "inquiry", "method")
  ) |>
  mutate(
    sims_old = 500,
    se_new = sqrt(power_new * (1 - power_new) / sims),
    z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2)
  )
write_csv(recheck, file.path(output_dir, if (sims == 4000) "crossing_recheck.csv" else str_c("crossing_recheck_", sims, ".csv")))
print(recheck, n = Inf, width = Inf)
