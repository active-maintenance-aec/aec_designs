# Coppock, Green, and Porter (2022), Florida ZIP experiment: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page says an effect of 2 points is within reach of the as-run 154
# ZIP clusters with pair fixed effects (0.806 in 500 simulations, and 0.756 to 0.758 for the adjusted
# estimators) and that the unadjusted difference in means needs about 1,000 clusters (0.804). This reruns
# the two design cells (2-point effect at 154 and at 1,000 clusters) with the study's own declaration
# (the lines of variations.R before its diagnosis) and writes output/crossing_recheck.csv.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
src <- readLines("studies/coppock_green_porter_2022_study_1/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = globalenv())
plan(multisession, workers = 2)

cells <- tibble(model = "Ex ante ZIP, effect = 0.02", k_zips = c(154, 1000))
new <-
  pmap(cells, \(model, k_zips) {
    t0 <- Sys.time()
    r <- as_tibble(diagnose_design(redesign(variation, model = model, k_zips = k_zips), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
      mutate(model = .env$model, k_zips = .env$k_zips)
    message("k_zips = ", k_zips, ": ", round(difftime(Sys.time(), t0, units = "mins"), 1), " minutes")
    r
  }) |>
  list_rbind() |>
  transmute(model, k_zips, inquiry, method = str_remove(estimator, " \\w+$"), sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  transmute(model, k_zips, inquiry, method, sims_old = 500, power_old = power)
out <- left_join(new, old, by = c("model", "k_zips", "inquiry", "method")) |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, n = Inf, width = Inf)
if (sims >= 4000) write_csv(out, file.path(output_dir, "crossing_recheck.csv"))
