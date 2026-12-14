# Kirkland and Coppock (2018), Study 2: variations for a future design ----
# Run from the repository root. The question is how many respondents a YouGov replication needs to
# detect the difference between partisan and nonpartisan elections in the key attribute effects.
# Holds four models fixed: three ex ante ones (a nonpartisan AMCE of 5, 10, or 20 points on every
# level with half of it in partisan elections, a difference of 2.5, 5, or 10 points, the last the
# size of the paper's political experience differences), and one ex post one (the by-party
# effects scale with the survey weight, so that the weighted AMCE differs from the unweighted one
# and the weights are not ignorable). The estimator is the paper's weighted regressions (target:
# the weighted AMCE); the unweighted regressions, Lin's adjustment, and the by-party regressions
# are dropped (the diagnosis gives the cost of weighting and the gain from Lin, and the first
# diagnosis took 2 hours 41 minutes at 13 models, so the grid is cut to 4 models and 4 sizes).
# Varies the number of respondents (1,200 to 9,600) from the design as run (1,200 respondents,
# 5 elections each). The number of elections per respondent is not varied: Study 1 shows that the
# standard deviation of an estimate falls with the total number of elections, and a YouGov
# panel's elections cost less than its respondents, so the page carries that result over untested. The realized respondents are a finite population, so every
# variation (the original N included) resamples respondents, with their weights, from the
# completed schedule with replacement; each resampled respondent judges `tasks` new elections
# with fresh profiles and fresh noise. The as-run assignment (independent coin flips for the
# party label, independent uniform attributes) is defined for any number of respondents and
# elections, so the baseline variation is the design as run. A replication would draw a new
# weighted sample, so the weights' spread (Kish design effect) is carried at its realized value.
# Writes output/variations.csv.

source("studies/kirkland_coppock_2018_study_2/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 3e9)

source("studies/kirkland_coppock_2018_study_2/schedules.R")
print(check_schedules(schedules, output_dir, "^(b_|amce_)"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, effect = 0.05, partisan ratio = 0.5", "Ex ante, effect = 0.1, partisan ratio = 0.5",
  "Ex ante, effect = 0.2, partisan ratio = 0.5", "Observed, weight-related"
)
stopifnot(all(variation_models %in% names(schedules)))
schedules <- map(schedules[variation_models], \(s) select(s, resp, pid, weight, bias, sd_e, starts_with("b_"), starts_with("amce_")))

# The design, with the number of respondents and elections as parameters ----
source("studies/kirkland_coppock_2018_study_2/design.R")
model <- variation_models[1]
n <- 1200
tasks <- 5

# Every step of design.R after the model step that the variations keep: the inquiries, the
# expansion into elections, the randomization of the party label and the attributes, the choice,
# the regressors, and the three weighted regressions (Published). Steps 12 to 23 (Lin, unweighted,
# and by respondent party) are dropped. The model step resamples n respondents with replacement.
stopifnot(length(design) == 23)
variation <- reduce(unclass(design)[2:11], `+`, .init = declare_model(data = schedules[[model]], N = n, handler = resample_data))

# Diagnosis ----
# Each design's diagnosands are written to output/cells/ as it finishes, and a rerun reads the cells
# it finds there (delete the folder after any change to the design).
sims <- as.numeric(Sys.getenv("KIRKLAND_SIMS", "500"))
dir.create(file.path(output_dir, "cells"), showWarnings = FALSE)
cell_of <- function(m, nn) {
  path <- file.path(output_dir, "cells", str_c(str_replace_all(str_c(m, "_", nn), "[^A-Za-z0-9.]+", "_"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  started <- Sys.time()
  cell <- as_tibble(diagnose_design(redesign(variation, model = m, n = nn), sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(cell, path)
  message(path, ": ", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " minutes")
  cell
}
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  expand_grid(m = variation_models, nn = c(1200, 2400, 4800, 9600)) |>
  pmap(cell_of) |>
  list_rbind() |>
  filter(!is.na(estimator)) |>
  mutate(estimator = method_of(estimator)) |>
  left_join(select(models, model = design, family, rho, effect, partisan_ratio), by = "model") |>
  select(model, family, effect, partisan_ratio, n, inquiry, method = estimator, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = 20, width = Inf)
