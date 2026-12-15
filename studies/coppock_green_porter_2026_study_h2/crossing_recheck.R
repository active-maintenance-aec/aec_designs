# Coppock, Green, and Porter (2026), Hypotheticals Study 2: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page says that for the pro-Democratic scenarios' effect of a tenth of
# a point, Lin first passes 0.8 at the smallest simulated size, 1,525 respondents (0.814 in 500
# simulations), and for a twentieth of a point Lin first passes at 6,100 (0.820). This reruns those two
# design cells (all three arms, unblocked, as-run status quo share) with the study's own declaration (the
# lines of variations.R before its diagnosis) and writes output/crossing_recheck.csv. The sizes below
# (3,050 at a twentieth: 0.534) are far from 0.8.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
src <- readLines("studies/coppock_green_porter_2026_study_h2/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = globalenv())
plan(multisession, workers = 2)

cells <- tibble(model = c("Ex ante, effect = -0.1, slope = 0", "Ex ante, effect = -0.05, slope = 0"), n = c(1525, 6100))
new <-
  pmap(cells, \(model, n) {
    as_tibble(diagnose_design(redesign(variation_simple, model = model, n = n), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
      mutate(model = .env$model, n = .env$n)
  }) |>
  list_rbind() |>
  transmute(model, n, share = 1 / 3, blocked = FALSE, doses = "all", inquiry, method = str_trim(str_remove(estimator, fixed(str_remove(inquiry, "^ATE_")))), sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  transmute(model, n, share, blocked, doses, inquiry, method, sims_old = sims, power_old = power)
out <- left_join(new, old, by = c("model", "n", "share", "blocked", "doses", "inquiry", "method")) |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, n = Inf, width = Inf)
if (sims >= 4000) write_csv(out, file.path(output_dir, "crossing_recheck.csv"))
