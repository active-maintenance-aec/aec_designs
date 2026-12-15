# Baxter-King et al. (2025), G-1: recheck of the diagnosis cell behind "an effect of 2 points is detected with power 0.80" ----
# Run from the repository root. Rediagnoses one model at the as-run size, the way diagnose.R does
# (diagnose_each() in R/model_set.R: the model's own schedule in scope, design.R sourced, the model
# picked with redesign()), without touching output/diagnosands.csv: the weighted Lin and the
# weighted difference in means for the average effect under the 0.02 ex ante model, 0.796 and 0.774 at
# 500 simulations. The page sentence is a statement of power at the realized size, not a recommendation.
# CR_SIMS sets the simulations (default 4000). Writes output/crossing_recheck.csv; CR_OUT overrides
# the file for a timing run.

source("studies/baxter-king_etal_2025_study_g1/data.R")
library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)
source("studies/baxter-king_etal_2025_study_g1/schedules.R")

sims_new <- as.integer(Sys.getenv("CR_SIMS", "4000"))
m <- "Ex ante, effect = 0.02, slope = 0"
scope <- new.env(parent = globalenv())
scope$schedules <- set_names(list(schedules[[m]]), m)
source("studies/baxter-king_etal_2025_study_g1/design.R", local = scope)
message(Sys.time(), " ", m)
new <-
  as_tibble(diagnose_design(redesign(scope$design, model = m), sims = sims_new, bootstrap_sims = FALSE)$diagnosands_df) |>
  filter(inquiry == "ate", term == "T") |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(inquiry, method, power_new = power)
old <-
  read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE) |>
  filter(design == m, inquiry == "ate") |>
  mutate(method = str_remove(estimator, "^ate ")) |>
  select(inquiry, method, power_old = power, sims_old = n_sims)
out <-
  new |>
  left_join(old, by = c("inquiry", "method")) |>
  mutate(model = m, n = nrow(schedules[[m]]), sims_new = sims_new, se_new = sqrt(power_new * (1 - power_new) / sims_new),
    z_vs_old = (power_new - power_old) / sqrt(se_new^2 + power_old * (1 - power_old) / sims_old)) |>
  relocate(model, n)
print(out, width = Inf)
write_csv(out, Sys.getenv("CR_OUT", file.path(output_dir, "crossing_recheck.csv")))
