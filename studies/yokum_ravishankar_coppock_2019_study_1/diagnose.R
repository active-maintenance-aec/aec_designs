# Yokum, Ravishankar and Coppock (2019), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R).

source("studies/yokum_ravishankar_coppock_2019_study_1/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/yokum_ravishankar_coppock_2019_study_1/schedules.R")

# Diagnosis ----
source("studies/yokum_ravishankar_coppock_2019_study_1/design.R")
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = 500, po_pattern = "_Z_(control|treatment)$")
print(diagnosands, n = Inf, width = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", weights = "weights")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
