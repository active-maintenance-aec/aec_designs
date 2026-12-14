# <Authors> (<year>), Study <k>: variations for a future design ----
# Template. Copy to studies/<id>/variations.R and replace every <...>. Keep the header comment
# as the page's account of the stage (guide outline, Stage 5): which models are held fixed and
# why (the ex ante models the power claim rests on, plus at least one ex post model under
# which each compared estimator's assumption fails, or one heterogeneous-effects model when
# every estimator relies only on random assignment); which parameters vary and from what
# baseline; that the realized units are a finite population, so every variation (the
# original N included) resamples units from the completed schedule with replacement; and, if
# the as-run assignment is defined only for the realized units, which any-N assignment stands
# in for it. Each design's diagnosands are written to output/cells/ as it finishes, and a rerun
# reads the cells it finds there (delete the folder after any change to the design). Writes
# output/variations.csv. With VARIATIONS_RECHECK=1 it reruns the zero-effect model over the
# sample sizes at 2,000 simulations and writes output/variations_size_recheck.csv instead.

source("studies/<id>/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/<id>/schedules.R")
# Gate: the rebuilt schedules equal the saved ones (matched = saved, na_mismatch = 0, and
# max_difference at machine precision) before models.csv is joined below.
print(check_schedules(schedules, output_dir, "<po_pattern>"))

# Models, trimmed to the columns the design reads ----
# redesign() copies every schedule into every design; untrimmed, parallel jobs exceed memory.
variation_models <- c("Ex ante, effect = 0, slope = 0", "<Ex ante, effect = ..., slope = 0>", "<an ex post model>")
schedules <- map(schedules[variation_models], \(s) select(s, <covariates and blocking variables>, matches("<po_pattern>")))

# The design, with the varied parameters as arguments ----
# Each default is the as-run value, so the baseline variation is the design as run (or the
# nearest any-N assignment). Write the steps out; do not generate them.
model <- variation_models[1]
n <- <as-run N>
share <- <as-run share treated>
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(ATE = mean(Y_Z_treatment - Y_Z_control)) +
  declare_assignment(Z = if (blocked) {
    block_ra(blocks = <block variable>, prob = share, conditions = c("control", "treatment"))
  } else {
    complete_ra(N, prob = share, conditions = c("control", "treatment"))
  }) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_estimator(Y ~ Z, term = "Ztreatment", inquiry = "ATE", label = "ATE DIM") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ <covariates>, term = "Ztreatment", inquiry = "ATE", label = "ATE Lin")

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df
# drops a parameter that a redesign() did not vary, so the defaults are filled after binding.
recheck <- Sys.getenv("VARIATIONS_RECHECK") == "1"
sims <- if (recheck) 2000 else 500
by_n <- redesign(variation, model = if (recheck) variation_models[1] else variation_models, n = c(<as-run N>, <larger Ns>))
by_share <- redesign(variation, model = variation_models, share = c(<other shares>))
by_blocking <- redesign(variation, model = variation_models, blocked = TRUE)
# When an axis has one value and one model, redesign() returns a design, not a list: wrap it in list().
all_designs <- if (recheck) by_n else c(by_n, by_share, by_blocking)

cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- imap(unname(all_designs), \(design, i) {
  path <- file.path(cell_dir, str_c(if (recheck) "recheck_" else "variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i, " of ", length(all_designs))
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

# The model's parameters are columns joined from models.csv, so a page never parses a model label.
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  cells |>
  list_rbind() |>
  # A recheck varies n only, and a cell drops any parameter its redesign() did not vary.
  bind_rows(tibble(n = numeric(), share = numeric(), blocked = logical())) |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, <as-run N>),
    share = replace_na(share, <as-run share treated>),
    blocked = replace_na(blocked, FALSE),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, if (recheck) "variations_size_recheck.csv" else "variations.csv"))
print(variations, n = Inf, width = Inf)
