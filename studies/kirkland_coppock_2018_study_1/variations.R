# Kirkland and Coppock (2018), Study 1: variations for a future design ----
# Run from the repository root. Holds four models fixed: two ex ante ones (every attribute level
# has a 2 point AMCE in both election types, which traces out power for a single AMCE; and a
# 5 point AMCE in nonpartisan elections with half of it in partisan elections, which traces out
# power for the difference between election types), and two ex post ones under which the standard
# errors are tested hardest (workers' effects differ by party, and by party with a random scale and
# position bias, which raises the correlation among a worker's elections). The estimator is the
# paper's regressions (design.R). Varies the number of workers (600 to 4,800) and the number of elections each
# judges (2 to 20), one at a time from the design as run (1,204 workers, 5 elections each).
# The realized workers are a finite population, so every variation (the original N included)
# resamples workers from the completed schedule with replacement; each resampled worker judges
# `tasks` new elections with fresh profiles and fresh noise. The as-run assignment (independent
# coin flips for the party label, independent uniform attributes) is defined for any number of
# workers and elections, so the baseline variation is the design as run. Writes output/variations.csv.

source("studies/kirkland_coppock_2018_study_1/data.R")

library(future)
plan(multisession, workers = 3)
options(future.globals.maxSize = 3e9)

source("studies/kirkland_coppock_2018_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "^(b_|amce_)"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0.02, partisan ratio = 1", "Ex ante, effect = 0.05, partisan ratio = 0.5", "Observed, by party", "Observed, random scale")
schedules <- map(schedules[variation_models], \(s) select(s, resp, pid, bias, sd_e, starts_with("b_"), starts_with("amce_")))

# The design, with the number of workers and elections as parameters ----
source("studies/kirkland_coppock_2018_study_1/design.R")
model <- variation_models[1]
n <- 1204
tasks <- 5

# Every step of design.R after the model step (the inquiries, the expansion into elections, the
# randomization of the party label and the attributes, the choice, the regressors, and the published
# regressions; Lin's adjustment, the last three steps, is dropped because it narrows the standard
# deviation of the estimates by at most 6 percent under any model (Stage 4) and costs six times as
# much to run),
# under a model step that resamples n workers with replacement.
variation <- reduce(unclass(design)[2:(length(design) - 3)], `+`, .init = declare_model(data = schedules[[model]], N = n, handler = resample_data))

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df drops a
# parameter that a redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("KIRKLAND_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(600, 1204, 2400, 4800))
by_tasks <- redesign(variation, model = variation_models, tasks = c(2, 10, 20))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_tasks) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(n = replace_na(n, 1204), tasks = replace_na(tasks, 5), estimator = method_of(estimator)) |>
  left_join(select(models, model = design, family, rho, effect, partisan_ratio), by = "model") |>
  select(model, family, effect, partisan_ratio, n, tasks, inquiry, method = estimator, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = 20, width = Inf)
