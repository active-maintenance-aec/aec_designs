# Coppock, Green, and Porter (2022), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R).

source("studies/coppock_green_porter_2022_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_green_porter_2022_study_1/schedules.R")
print(variance_components)

# Diagnosis ----
source("studies/coppock_green_porter_2022_study_1/design.R")
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = 500, po_pattern = "^dem_share_treatment_(control|video_1|video_2)$")
print(diagnosands, n = Inf, width = Inf)

# Support: how many potential outcomes fall outside each outcome's range ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "treatment", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
