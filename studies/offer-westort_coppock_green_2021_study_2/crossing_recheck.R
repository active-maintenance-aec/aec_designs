# Offer-Westort, Coppock, and Green (2021), Study 2: recheck of the near-0.8 crossing at 4,000 simulations ----
# Run from the repository root. Sources the declaration in variations.R (everything before its
# "# Diagnosis, one cell at a time" section), then diagnoses only the cell that decides the page's
# claim: the adaptive design at 2,657 respondents under the lottery-only ex ante model with a 0.05
# effect, where the weighted lottery effect among Republicans had power 0.812 in 500 simulations.
# CR_SIMS sets the simulations (default 4,000). Writes output/crossing_recheck.csv.

lines <- readLines("studies/offer-westort_coppock_green_2021_study_2/variations.R")
eval(parse(text = lines[seq_len(grep("^# Diagnosis, one cell", lines) - 1)]))
plan(multisession, workers = 2)

sims <- as.numeric(Sys.getenv("CR_SIMS", "4000"))
model <- "Ex ante, lottery arm, effect = 0.05, slope = 0"
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE)

diagnosis <- diagnose_design(redesign(variation, model = model, n = 2657, adaptive = TRUE), sims = sims, bootstrap_sims = FALSE)
new <-
  as_tibble(diagnosis$diagnosands_df) |>
  mutate(
    party = if_else(str_detect(inquiry, "democrat"), "Democrats", "Republicans"),
    method = str_extract(estimator, "[A-Za-z]+$"), n = 2657, adaptive = TRUE, sims = sims
  )

recheck <-
  new |>
  select(model, n, adaptive, party, inquiry, method, sims, power_new = power) |>
  left_join(
    select(old, model, n, adaptive, party, inquiry, method, sims_old = sims, power_old = power),
    by = c("model", "n", "adaptive", "party", "inquiry", "method")
  ) |>
  mutate(
    se_new = sqrt(power_new * (1 - power_new) / sims),
    z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2)
  )
write_csv(recheck, file.path(output_dir, if (sims == 4000) "crossing_recheck.csv" else str_c("crossing_recheck_", sims, ".csv")))
print(filter(recheck, inquiry %in% c("ate_republican_lottery", "ate_democrat_lottery")), n = Inf, width = Inf)
