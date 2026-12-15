# Coppock, Guess, and Ternovski (2016), Study 2, second stage: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page says an intent-to-treat effect of 1 point on signing first
# reaches power 0.8 at 4,000 users with the difference in means (0.804 in 500 simulations), the adjusted
# IV estimator first reaches it at 4,000 (0.812), and the unadjusted IV at 8,000 (0.956; 0.766 at 4,000).
# This reruns the one design cell that holds all of them (effect 0.01 at 4,000 users) with the study's own
# declaration (the lines of variations.R before its diagnosis) and writes output/crossing_recheck.csv.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
src <- readLines("studies/coppock_guess_ternovski_2016_study_2/network/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = globalenv())
plan(multisession, workers = 2)

m <- "Ex ante, effect = 0.01, slope = 0"
new <-
  as_tibble(diagnose_design(redesign(variation, model = m, n = 4000), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  mutate(method = str_remove(estimator, "^[A-Za-z]+_[A-Za-z]+ ")) |>
  transmute(model, n = 4000, inquiry, method, sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  transmute(model, n, inquiry, method, sims_old = 500, power_old = power)
out <- left_join(new, old, by = c("model", "n", "inquiry", "method")) |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, n = Inf, width = Inf)
if (sims >= 4000) write_csv(out, file.path(output_dir, "crossing_recheck.csv"))
