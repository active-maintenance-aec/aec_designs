# Offer-Westort, Coppock, and Green (2021), Study 3: variations for a future design ----
# Run from the repository root. Holds two models fixed: an ex ante model with one best profile
# whose success probability is 0.1 above the base rate (what the adaptive arm is built to find), and
# the additive probit fitted to the paper's data (rho = 1, the ex post model). Varies two things: the
# number of respondents per arm (two task rows each), and the number of batches. Every cell carries
# both arms, the adaptive additive-probit Thompson sampler and the static uniform assignment, so the
# comparison the paper makes (adaptive against static at the same N) is in every cell. The 1,958
# realized respondents are a finite population, so every variation (979 per arm included) resamples
# respondents from the completed schedule with replacement, within arm, and splits each arm's
# respondents into equal batches. Writes output/variations.csv, one cell at a time to
# output/variation_cells/, so a killed run keeps what finished. OWG3_SIMS sets the number of
# simulations; OWG3_SMOKE=1 runs two cells of 2 simulations and writes nothing to output/.

source("studies/offer-westort_coppock_green_2021_study_3/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/offer-westort_coppock_green_2021_study_3/schedules.R")
checked <- check_schedules(schedules, output_dir, "^Y_profile_")
print(checked)
stopifnot(checked$max_difference == 0, checked$na_mismatch == 0)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, one best profile, effect = 0.1", "Additive probit, rho = 1")
stopifnot(all(variation_models %in% models$design))
schedules <- map(schedules[variation_models], \(s) select(s, arm, rid, matches("^(Y_profile_|best_value_|best_profile_)")))
rm(dat, dat_fit, pairs, profile_check)

# The design: the study's own steps, with the sample drawn by resampling respondents ----
source("studies/offer-westort_coppock_green_2021_study_3/design.R")
model <- variation_models[1]
respondents_per_arm <- 979
batches <- 10

resample_respondents <- function(data, N, batches) {
  keep <- map(c("adaptive", "static"), \(a) {
    ids <- unique(data$rid[data$arm == a])
    drawn <- sample(ids, N, replace = TRUE)
    rows <- map(seq_along(drawn), \(k) {
      r <- which(data$rid == drawn[k])
      mutate(data[r, ], rid = str_c(a, "_", k), batch = ceiling(batches * k / N))
    })
    list_rbind(rows)
  })
  out <- list_rbind(keep)
  out$unit <- seq_len(nrow(out))
  out
}

variation <-
  declare_model(data = schedules[[model]], N = respondents_per_arm, batches = batches, handler = resample_respondents) +
  reduce(unclass(design)[-1], `+`)

# Diagnosis, one cell at a time ----
sims <- as.numeric(Sys.getenv("OWG3_SIMS", "500"))
smoke <- Sys.getenv("OWG3_SMOKE", "") != ""
grid <-
  bind_rows(
    expand_grid(model = variation_models, respondents_per_arm = c(490, 979, 1958, 3916), batches = 10),
    expand_grid(model = variation_models, respondents_per_arm = 979, batches = c(5, 20))
  )
if (smoke) {
  grid <- grid[c(1, 2), ]
  respondents_per_arm <- 100
}
cell_dir <- file.path(output_dir, "variation_cells")
if (!smoke) dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
models_table <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)

cells <- pmap(grid, \(model, respondents_per_arm, batches) {
  path <- file.path(cell_dir, str_c(sims, "_", make.names(model), "_", respondents_per_arm, "_", batches, ".rds"))
  if (!smoke && file.exists(path)) return(read_rds(path))
  message(Sys.time(), " ", model, ", respondents per arm = ", respondents_per_arm, ", batches = ", batches)
  designs <- redesign(variation, model = model, respondents_per_arm = respondents_per_arm, batches = batches)
  diagnosis <- diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)
  cell <-
    as_tibble(diagnosis$diagnosands_df) |>
    mutate(model = model, respondents_per_arm = respondents_per_arm, batches = batches, sims = sims)
  rows <-
    as_tibble(diagnosis$simulations_df) |>
    summarize(share_missing = 1 - n() / sims, .by = c(inquiry, estimator, term)) |>
    mutate(model = model, respondents_per_arm = respondents_per_arm, batches = batches)
  cell <- left_join(cell, rows, by = c("model", "respondents_per_arm", "batches", "inquiry", "estimator", "term"))
  if (!smoke) write_rds(cell, path)
  cell
})
variations <-
  list_rbind(cells) |>
  mutate(arm = if_else(str_detect(estimator, "adaptive"), "adaptive", "static"), method = if_else(str_detect(estimator, "^Probit"), "Probit", "Linear probability")) |>
  left_join(select(models_table, model = design, family, effect), by = "model") |>
  select(model, family, effect, respondents_per_arm, batches, arm, method, term, inquiry, sims, mean_estimand, mean_estimate, bias, sd_estimate, rmse, coverage, share_missing)
if (!smoke) write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
