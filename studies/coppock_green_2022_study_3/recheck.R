# Coppock and Green (2022), Study 3: the size and coverage recheck ----
# Run from the repository root. The 500-simulation diagnosis has two cells below 0.93 coverage (the
# cross-sample difference on the manipulation check under the sharp null, 0.924, and the pure
# control's effect on it under an ex ante effect of 0.2, 0.926). Following the guide, the two models
# that hold them are rerun with 2,000 simulations. Writes output/size_recheck.csv.

source("studies/coppock_green_2022_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_3/schedules.R")
source("studies/coppock_green_2022_study_3/design.R")

recheck_models <- c("Sharp null", "Ex ante, effect = 0.2, slope = 0")
schedules <- schedules[recheck_models]
recheck <-
  diagnose_design(redesign(design, model = recheck_models), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df |>
  as_tibble() |>
  transmute(design = model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims = 2000)
write_csv(recheck, file.path(output_dir, "size_recheck.csv"))
print(recheck |> filter(coverage < 0.93 | power > 0.07), n = Inf)
