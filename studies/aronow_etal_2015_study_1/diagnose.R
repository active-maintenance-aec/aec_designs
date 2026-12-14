# Aronow et al. (2015), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R).

source("studies/aronow_etal_2015_study_1/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/aronow_etal_2015_study_1/schedules.R")

# Diagnosis ----
source("studies/aronow_etal_2015_study_1/design.R")
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = 500, po_pattern = "_Z\\d_(control|treatment)$")
print(diagnosands, n = Inf, width = Inf)
