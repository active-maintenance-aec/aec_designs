# Guess and Coppock (2020), Study 3: recheck of the near-0.8 crossings at 4,000 simulations ----
# Run from the repository root. Sources the declaration in variations.R (everything before its
# "# Diagnosis" section), then diagnoses only the cells that decide the page's claims about the
# 0.1-point backlash: n = 3,000 (the covariate-adjusted estimator at 0.788 for the support item) and
# n = 6,000 (the unadjusted estimator at 0.806), each at the baseline allocation and no blocking.
# CR_SIMS sets the simulations (default 4,000). Writes output/crossing_recheck.csv.

lines <- readLines("studies/guess_coppock_2020_study_3/variations.R")
eval(parse(text = lines[seq_len(grep("^# Diagnosis", lines) - 1)]))
plan(multisession, workers = 2)

sims <- as.numeric(Sys.getenv("CR_SIMS", "4000"))
cells <- tibble(model = "Ex ante, backlash, effect = 0.1, slope = 0", n = c(3000, 6000))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE)

new <-
  pmap(cells, \(model, n) {
    message(Sys.time(), " ", model, ", n = ", n)
    as_tibble(diagnose_design(redesign(variation, model = model, n = n), sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  }) |>
  list_rbind() |>
  mutate(method = str_remove(estimator, ",.*"), null_share = 1 / 6, blocked = FALSE)

recheck <-
  new |>
  select(model, n, null_share, blocked, inquiry, method, sims = n_sims, power_new = power) |>
  left_join(
    select(old, model, n, null_share, blocked, inquiry, method, sims_old = n_sims, power_old = power),
    by = c("model", "n", "null_share", "blocked", "inquiry", "method")
  ) |>
  mutate(
    se_new = sqrt(power_new * (1 - power_new) / sims),
    z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2)
  )
write_csv(recheck, file.path(output_dir, if (sims == 4000) "crossing_recheck.csv" else str_c("crossing_recheck_", sims, ".csv")))
print(filter(recheck, abs(power_old - 0.8) < 0.05 | abs(power_new - 0.8) < 0.05), n = Inf, width = Inf)
