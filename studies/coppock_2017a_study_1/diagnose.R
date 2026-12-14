# Coppock (2017), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R).

source("studies/coppock_2017a_study_1/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/coppock_2017a_study_1/schedules.R")

# Diagnosis ----
source("studies/coppock_2017a_study_1/design.R")
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = 500, po_pattern = "_Z_(control|treatment)$")
print(diagnosands, n = Inf, width = Inf)

# Support: how many potential outcomes fall outside each outcome's range ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "list_Y", "Z", support, weights = "WEIGHTS")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
