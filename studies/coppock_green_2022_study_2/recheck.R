# Coppock and Green (2022), Study 2: the size and coverage recheck ----
# Run from the repository root. The 500-simulation diagnosis has cells below 0.93 coverage
# (the sharp null's cross-sample difference on employers, the ex ante cross-sample difference on
# officials, and Lin's adjustment for the original sample's prayer amendment item). Following the
# guide, the three models that hold them are rerun with 2,000 simulations. Writes
# output/size_recheck.csv.

source("studies/coppock_green_2022_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_2/schedules.R")
source("studies/coppock_green_2022_study_2/design.R")

recheck_models <- c("Sharp null", "Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.1, slope = 0")
schedules <- schedules[recheck_models]
recheck <-
  diagnose_design(redesign(design, model = recheck_models), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df |>
  as_tibble() |>
  transmute(design = model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims = 2000)
write_csv(recheck, file.path(output_dir, "size_recheck.csv"))
print(recheck |> filter(coverage < 0.93 | power > 0.07 & design != "Ex ante, effect = 0.1, slope = 0"), n = Inf)
