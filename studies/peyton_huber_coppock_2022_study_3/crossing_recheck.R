# Peyton, Huber, and Coppock (2022), Study 3: recheck of the near-0.8 crossing at 4,000 simulations ----
# Run from the repository root. Sources the declaration in variations.R (everything before its
# "# Diagnosis" section), then diagnoses only the cell that decides the page's claim: the
# meaningful effect (0.05) at the realized 3,413 respondents, where the blocked difference in
# means had power 0.796 in 500 simulations. CR_SIMS sets the simulations (default 4,000).
# Writes output/crossing_recheck.csv.

lines <- readLines("studies/peyton_huber_coppock_2022_study_3/variations.R")
eval(parse(text = lines[seq_len(grep("^# Diagnosis", lines) - 1)]))
plan(multisession, workers = 2)

sims <- as.numeric(Sys.getenv("CR_SIMS", "4000"))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE)
model <- "Ex ante, effect = 0.05, slope = 0"

new <-
  as_tibble(diagnose_design(redesign(variation, model = model, n = 3413), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  mutate(method = case_when(str_detect(estimator, "Lin") ~ "Lin", str_detect(estimator, "Pooled") ~ "Pooled by weeks", .default = "DIM"))

recheck <-
  new |>
  select(model, n, inquiry, method, sims = n_sims, power_new = power) |>
  left_join(select(old, model, n, inquiry, method, sims_old = sims, power_old = power), by = c("model", "n", "inquiry", "method")) |>
  mutate(
    se_new = sqrt(power_new * (1 - power_new) / sims),
    z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2)
  )
write_csv(recheck, file.path(output_dir, if (sims == 4000) "crossing_recheck.csv" else str_c("crossing_recheck_", sims, ".csv")))
print(recheck, n = Inf, width = Inf)
