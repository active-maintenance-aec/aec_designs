# Coppock, Guess, and Ternovski (2016), Study 2, second stage: trimming the exposure probabilities ----
# Run from the repository root. The first stage's HC2 standard error is too small under every model
# (diagnose.R). This script diagnoses the same design on the full sample and on the samples that
# leave out users whose exposure probability is above 0.99 or above 0.95, whose rare unexposed draws
# carry weights above 100 or above 20. Two models: the sharp null (coverage and size) and an
# intent-to-treat effect of one percentage point (power). Trimming changes the population, so the
# estimands are those of the remaining users. Writes network/output/trim_check.csv.

source("studies/coppock_guess_ternovski_2016_study_2/data.R")
output_dir <- "studies/coppock_guess_ternovski_2016_study_2/network/output"

library(future)
plan(multisession, workers = 2)

source("studies/coppock_guess_ternovski_2016_study_2/network/schedules.R")
sims <- as.numeric(Sys.getenv("LCV_SIMS", "2000"))

# The design on each trimmed sample ----
trim_models <- c("Sharp null", "Ex ante, effect = 0.01, slope = 0")
grid <- expand_grid(design = trim_models, max_probability = c(1, 0.99, 0.95))

trimmed <- pmap(grid, \(design, max_probability) filter(schedules[[design]], prob_1 <= max_probability))
users <- map_int(trimmed, nrow)
schedules <- set_names(trimmed, str_c(grid$design, " | ", grid$max_probability))

source("studies/coppock_guess_ternovski_2016_study_2/network/design.R")
diagnosis <-
  diagnose_design(
    redesign(design, model = names(schedules)),
    diagnosands = declare_diagnosands(
      mean_estimand = mean(estimand), bias = mean(estimate - estimand), sd_estimate = sd(estimate), mean_se = mean(std.error, na.rm = TRUE),
      power = mean(p.value <= 0.05, na.rm = TRUE), coverage = mean(conf.low <= estimand & estimand <= conf.high, na.rm = TRUE),
      missing_se = sum(is.na(std.error))
    ),
    sims = sims, bootstrap_sims = FALSE
  )

trim_check <-
  as_tibble(diagnosis$diagnosands_df) |>
  select(-design) |>
  separate_wider_delim(model, " | ", names = c("design", "max_probability")) |>
  mutate(max_probability = as.numeric(max_probability), sims = sims) |>
  left_join(mutate(grid, users = users), by = c("design", "max_probability")) |>
  select(design, max_probability, users, inquiry, estimator, mean_estimand, bias, sd_estimate, mean_se, power, coverage, missing_se, sims)
write_csv(trim_check, file.path(output_dir, "trim_check.csv"))
print(trim_check, n = Inf, width = Inf)
