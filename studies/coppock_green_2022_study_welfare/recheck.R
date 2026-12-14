# Coppock and Green (2022), the welfare wording experiment: the size and coverage recheck ----
# Run from the repository root. The 500-simulation diagnosis has cells at or below 0.926 coverage (the
# replication's Medicaid item under the sharp null with Lin's adjustment, 0.926, and under an ex ante
# effect of 0.2, 0.928 and 0.924). Following the guide, the two models that hold them are rerun with
# 2,000 simulations. Writes output/size_recheck.csv.

source("studies/coppock_green_2022_study_welfare/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_welfare/schedules.R")
source("studies/coppock_green_2022_study_welfare/design.R")

recheck_models <- c("Sharp null", "Ex ante, effect = 0.2, slope = 0")
schedules <- schedules[recheck_models]
recheck <-
  diagnose_design(redesign(design, model = recheck_models), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df |>
  as_tibble() |>
  transmute(design = model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims = 2000)
write_csv(recheck, file.path(output_dir, "size_recheck.csv"))
print(recheck |> filter(coverage < 0.93 | power > 0.07), n = Inf)
