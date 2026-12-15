# Coppock, Green, and Porter (2026), field experiment: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page says that with the pre-treatment adjustment (OLS pre) an effect
# of 0.03 SD passes 0.8 at the as-run 7,458 blocks for the evaluation index (0.806) and the identification
# index (0.814) and falls short for party identification (0.776). This reruns that design cell (blocked,
# as-run size) with the study's own declaration (the lines of variations.R before its diagnosis) and
# writes output/crossing_recheck.csv.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
src <- readLines("studies/coppock_green_porter_2026_study_field/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = globalenv())
plan(multisession, workers = 2)

m <- "Ex ante household, effect = 0.03"
new <-
  as_tibble(diagnose_design(redesign(declare_variation(schedules[m], m), model = m), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  transmute(model, n_blocks = 7458, blocked = TRUE, inquiry, method = str_remove(estimator, " \\w+$"), sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  transmute(model, n_blocks, blocked, inquiry, method, sims_old = 500, power_old = power)
out <- left_join(new, old, by = c("model", "n_blocks", "blocked", "inquiry", "method")) |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, n = Inf, width = Inf)
if (sims >= 4000) write_csv(out, file.path(output_dir, "crossing_recheck.csv"))
