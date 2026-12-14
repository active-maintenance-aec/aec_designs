# Aggarwal et al. (2023), Study 1: variations ----
# What a campaign could buy for the next holdout experiment: the holdout as run (stratum shares 0.02 to 0.37, 14.4
# percent overall) against one control probability for everyone (0.144, the same total; 0.25; 0.5), crossed with the
# number of voters (0.5, 1, and 2 times the analysis set). One model: ATE 0 and the published difference in CATEs (-0.7
# points), so the equivalence test's rate is its power to show a null and the DIC test's is its power at the published
# value. Writes output/variations.csv with a sims column. Run from the repository root.

suppressMessages({
  library(future)
  library(future.apply)
})
source("studies/aggarwal_etal_2023_study_1/design.R")

sims <- if (identical(Sys.getenv("AGGARWAL_SMOKE"), "1")) 5 else 1000
output_dir <- "studies/aggarwal_etal_2023_study_1/output"
plan(multisession, workers = 4)
set.seed(343)

designs <- redesign(design, ate = 0, dic = -0.007, holdout = c(NA, 0.144, 0.25, 0.5), n_scale = c(0.5, 1, 2))
diagnosis <- diagnose_designs(designs, sims = sims, bootstrap_sims = FALSE)
variations <-
  diagnosis$diagnosands_df |>
  as_tibble() |>
  select(design, holdout, n_scale, inquiry, estimator, n_sims, mean_estimand, bias, sd_estimate, rmse, power, coverage) |>
  mutate(sims = sims)
print(variations |> filter(estimator %in% c("Equivalence test", "IPW DIC")) |> select(holdout, n_scale, estimator, sd_estimate, power, coverage), n = Inf)
stopifnot(nrow(variations) == 12 * 4, !anyNA(variations$power))
write_csv(variations, file.path(output_dir, "variations.csv"))
