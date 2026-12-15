# Coppock and Green (2022), Study 2: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page recommends sizes on cells near power 0.8 that have 500
# simulations: Lin at the replication's size (0.816), the published estimator there (0.776), and Lin at
# 12,000 for an effect of 0.05 (0.832). This reruns those two design cells with the study's own
# declaration (the lines of variations.R before its diagnosis) and writes output/crossing_recheck.csv.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
src <- readLines("studies/coppock_green_2022_study_2/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = globalenv())
plan(multisession, workers = 2)

cells <- tibble(model = c("Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.05, slope = 0"), n = c(2976, 12000), share = 0.5)
new <-
  pmap(cells, \(model, n, share) {
    as_tibble(diagnose_design(redesign(variation, model = model, n = n, share = share), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
      mutate(model = .env$model, n = .env$n, share = .env$share)
  }) |>
  list_rbind() |>
  filter(inquiry == "replication_employers") |>
  transmute(model, n, share, inquiry, method = str_extract(estimator, "[A-Za-z]+$"), sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  transmute(model, n, share, inquiry, method, sims_old = sims, power_old = power)
out <- left_join(new, old, by = c("model", "n", "share", "inquiry", "method")) |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, n = Inf, width = Inf)
if (sims >= 4000) write_csv(out, file.path(output_dir, "crossing_recheck.csv"))
