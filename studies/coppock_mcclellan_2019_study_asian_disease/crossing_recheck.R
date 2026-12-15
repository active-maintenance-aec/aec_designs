# Coppock and McClellan (2019), the Asian disease experiment: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page says an average framing effect of 0.05 first reaches power 0.8 at 5,000
# respondents, against 0.78 at 3,000 (500 simulations; Lin's adjustment 0.782). This reruns the 3,000-respondent
# cell of the ex ante model with an effect of 0.05 with the study's own declaration (the lines of variations.R
# before its diagnosis) and writes output/crossing_recheck.csv beside the 500-simulation power.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
src <- readLines("studies/coppock_mcclellan_2019_study_asian_disease/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = globalenv())

m <- "Ex ante, effect = 0.05, slope = 0"
new <-
  as_tibble(diagnose_design(redesign(variation, model = m, n = 3000), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  transmute(model, n = 3000, share = 0.5, estimator, inquiry, mean_estimand, power_new = power, sims_new = n_sims, se_new = sqrt(power * (1 - power) / n_sims))
old <-
  read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  filter(model == m, n == 3000, abs(share - 0.5) < 1e-9) |>
  select(estimator, power_old = power, sims_old = sims)
out <-
  left_join(new, old, by = "estimator") |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, width = Inf)
if (sims >= 4000) write_csv(out, file.path(output_dir, "crossing_recheck.csv"))
