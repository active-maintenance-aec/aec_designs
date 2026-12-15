# Coppock and Green (2022), welfare wording experiment: crossing recheck at 4,000 simulations (2026-12-14) ----
# Run from the repository root. Two sets of cells near power 0.8 carry page sentences, each with 500
# simulations. (1) The variations at the replication's size (2,976 respondents, effect 0.1): the
# published estimator 0.776 and Lin 0.814. (2) The diagnosis of the realized respondents under the ex ante
# effect of 0.1: the published estimator 0.794 and Lin 0.820. Cell (1) reruns the study's own declaration
# (the lines of variations.R before its diagnosis); cell (2) reruns design.R as recheck.R does. Writes
# output/crossing_recheck.csv; no existing output is touched.
# CROSSING_SIMS sets the simulations (default 4,000); a run under 4,000 prints and writes nothing.

sims <- as.numeric(Sys.getenv("CROSSING_SIMS", "4000"))
ea <- "Ex ante, effect = 0.1, slope = 0"

# (1) Variations cell, in a child environment so the two declarations do not collide ----
env1 <- new.env(parent = globalenv())
src <- readLines("studies/coppock_green_2022_study_welfare/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src)[1] - 1)]), envir = env1)
plan(multisession, workers = 2)
var_new <-
  as_tibble(diagnose_design(redesign(env1$variation, model = ea, n = 2976, share = 0.5), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  filter(inquiry == "replication_welfare_good") |>
  transmute(source = "variations", model = ea, n = 2976, share = 0.5, inquiry, method = str_extract(estimator, "[A-Za-z]+$"), sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
var_old <- read_csv("studies/coppock_green_2022_study_welfare/output/variations.csv", show_col_types = FALSE) |>
  filter(model == ea, n == 2976, share == 0.5) |>
  transmute(model, n, share, inquiry, method, sims_old = sims, power_old = power)
var_out <- left_join(var_new, var_old, by = c("model", "n", "share", "inquiry", "method"))

# (2) Diagnosis cell: design.R on the realized respondents, as recheck.R does ----
rm(list = intersect(c("schedules", "design"), ls(globalenv())), envir = globalenv())
source("studies/coppock_green_2022_study_welfare/schedules.R")
source("studies/coppock_green_2022_study_welfare/design.R")
schedules <- schedules[ea]
dx_new <-
  as_tibble(diagnose_design(redesign(design, model = ea), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  filter(inquiry == "replication_welfare_good") |>
  transmute(source = "diagnosis", model = ea, n = NA_real_, share = NA_real_, inquiry, method = str_extract(estimator, "[A-Za-z]+$"), sims = n_sims, power_new = power, se_new = sqrt(power * (1 - power) / n_sims))
dx_old <- read_csv("studies/coppock_green_2022_study_welfare/output/diagnosands.csv", show_col_types = FALSE) |>
  filter(design == ea, inquiry == "replication_welfare_good") |>
  transmute(inquiry, method = str_extract(estimator, "[A-Za-z]+$"), sims_old = sims, power_old = power)
dx_out <- left_join(dx_new, dx_old, by = c("inquiry", "method"))

out <- bind_rows(var_out, dx_out) |>
  mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(out, n = Inf, width = Inf)
if (sims >= 4000) write_csv(out, "studies/coppock_green_2022_study_welfare/output/crossing_recheck.csv")
