# Coppock, Green, and Porter (2026), Survey Study 2: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page says Lin first passes 0.8 at the as-run 1,484 respondents for an
# effect of a quarter of a point (0.810 in 500 simulations, unblocked, as-run control share). This reruns
# that design cell with the study's own declaration (the lines of variations.R before its diagnosis) and
# writes output/crossing_recheck.csv. The next size down (500) has power 0.42 and the published estimator
# at 2,968 has 0.67, so neither decides a claim.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
src <- readLines("studies/coppock_green_porter_2026_study_s2/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = globalenv())
plan(multisession, workers = 2)

m <- "Ex ante, effect = -0.25, slope = 0"
new <-
  as_tibble(diagnose_design(redesign(variation_simple, model = m, n = 1484), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  transmute(model, n = 1484, share = 1 / 6, blocked = FALSE, inquiry, method = estimator, sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  transmute(model, n, share, blocked, inquiry, method, sims_old = sims, power_old = power)
out <- left_join(new, old, by = c("model", "n", "share", "blocked", "inquiry", "method")) |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, n = Inf, width = Inf)
if (sims >= 4000) write_csv(out, file.path(output_dir, "crossing_recheck.csv"))
