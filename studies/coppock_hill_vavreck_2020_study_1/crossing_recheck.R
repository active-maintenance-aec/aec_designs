# Coppock, Hill, and Vavreck (2020), Study 1: recheck of the vote-choice crossing at 4,000 simulations ----
# Run from the repository root. The page says no simulated size passes 0.8 for the published mu = 0.0072 at the
# weekly samples as run (K = 272, power 0.789 at 1,000 simulations). This reruns that cell and, as a cell with
# power well clear of 0.8 (0.843, 3.7 SE), the four-times-size crossing at K = 136, with the same design code
# (meta_design.R, meta_diagnose_vote_choice.R's redesign call). CROSSING_SIMS sets the simulations (default 4000).
# Writes output/crossing_recheck.csv with the old power at 1,000 and the new power.

source("studies/coppock_hill_vavreck_2020_study_1/meta_design.R")
library(future)
plan(multisession, workers = 2)
set.seed(343)

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
output_dir <- "studies/coppock_hill_vavreck_2020_study_1/output"
cells <- tribble(~k_experiments, ~n_multiplier, 272, 1, 136, 4)

new <-
  pmap(cells, \(k_experiments, n_multiplier) {
    redesign(meta_design, outcome = "vote_choice", mu = 0.0072, tau = 0.0222, k_experiments = k_experiments, se_scale = 1 / sqrt(n_multiplier)) |>
      diagnose_design(sims = sims) |>
      pluck("diagnosands_df") |>
      filter(estimator == "DL", inquiry == "mu") |>
      transmute(mu, tau, k_experiments = !!k_experiments, n_multiplier = !!n_multiplier, estimator, inquiry, power_new = power, sims_new = !!sims)
  }) |>
  list_rbind()

old <-
  read_csv(file.path(output_dir, "meta_vote_choice_variations.csv"), show_col_types = FALSE) |>
  filter(estimator == "DL", inquiry == "mu", mu == 0.0072, tau == 0.0222) |>
  select(k_experiments, n_multiplier, power_old = power, sims_old = sims)
result <- left_join(new, old, by = c("k_experiments", "n_multiplier")) |> mutate(se_new = sqrt(power_new * (1 - power_new) / sims_new))
print(result, width = Inf)
if (sims >= 1000) write_csv(result, file.path(output_dir, "crossing_recheck.csv"))
