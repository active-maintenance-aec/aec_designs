# Schwarz and Coppock (2022): diagnosis of the meta-analysis design ----
# Run from the repository root. For each cell, the models cross the published values of the model's parameters:
#   all: mu (0, published) x tau (0, published, twice) x icc (0, the estimated share between papers, 0.81), then the
#     ex ante selection model (a non-significant estimate enters the corpus with probability 0.5 relative to a significant
#     one) and the error-correlation model (0.5 among estimates of one paper), both at the published tau.
#   gender, party, race (contrasts): effect_mult (0 is no contrast, 1 the published contrast) x tau (0, published, twice) x
#     icc (0, 0.81), at the correlation of true effects across subgroups that the page names (estimated for gender,
#     hypothesized for party and race); then rho at 0 (and at -0.4 for party), the error-correlation model at 0.5, and in party
#     and race the model in which the true effect varies with the SE at the fitted within-group slope.
# 1,000 simulations per model (the nested multilevel model with CR2 is fitted in every model). Each model's diagnosands
# are written to output/cells/<stage>/ as it finishes, with a timestamped line; every output carries a `sims` column.
# `META_SMOKE=1` runs a few simulations on two cells and writes nothing. META_STAGE (models, variations, or selection) runs one
# part; `selection` reruns only the four selection models (average effects) and replaces those rows in the models output
# (the selection step was corrected on 2026-12-11 to act on the paper, as the brief now says).
# plan(multisession, workers = 2).

smoke <- identical(Sys.getenv("META_SMOKE"), "1")
stage <- Sys.getenv("META_STAGE", "both")
source("studies/schwarz_coppock_2022_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 2)
set.seed(343)
output_dir <- "studies/schwarz_coppock_2022_study_meta/output"
sims_models <- if (smoke) 4 else 1000
sims_variations <- if (smoke) 4 else 500
share <- paper_share_published

save_cell <- function(diagnosands, stage, name) {
  if (!smoke) {
    cell_dir <- file.path(output_dir, "cells", stage)
    dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
    write_csv(diagnosands, file.path(cell_dir, str_c(str_replace_all(name, "[^A-Za-z0-9]+", "_"), ".csv")))
  }
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {stage}: {name} done"))
  diagnosands
}

run_models <- function(design, label, sims, ...) {
  diagnose_design(redesign(design, ...), sims = sims, diagnosands = meta_diagnosands)$diagnosands_df |>
    mutate(model = label, sims = sims)
}

# Models ----
if (stage %in% c("both", "models")) {
  pub <- published_pars
  models <- map(if (smoke) c("all", "party") else c("all", "gender", "party", "race"), \(cell_name) {
    design <- make_design(cell_name)
    mu_ref <- pub$mu[pub$cell == cell_name & pub$group == reference_group[[cell_name]]]
    tau_pub <- 1
    rho_pub <- rho_published[[cell_name]]
    if (cell_name == "all") {
      parts <- list(
        run_models(design, "published model, tau 0", sims_models, cell = cell_name, mu = c(0, mu_ref), tau_mult = 0, icc = 0),
        run_models(design, "independent and nested effects", sims_models, cell = cell_name, mu = c(0, mu_ref), tau_mult = c(1, 2), icc = c(0, share)),
        run_models(design, "selection 0.5", sims_models, cell = cell_name, mu = c(0, mu_ref), tau_mult = 1, icc = c(0, share), selection = 0.5),
        run_models(design, "error correlation 0.5", sims_models, cell = cell_name, mu = c(0, mu_ref), tau_mult = 1, icc = c(0, share), error_cor = 0.5))
    } else {
      parts <- list(
        run_models(design, "published model, tau 0", sims_models, cell = cell_name, mu = mu_ref, effect_mult = c(0, 1), tau_mult = 0, icc = 0, rho = 0),
        run_models(design, "independent and nested effects", sims_models, cell = cell_name, mu = mu_ref, effect_mult = c(0, 1), tau_mult = c(1, 2), icc = c(0, share), rho = rho_pub),
        run_models(design, "rho 0 and alternatives", sims_models, cell = cell_name, mu = mu_ref, effect_mult = c(0, 1), tau_mult = 1, icc = share, rho = setdiff(unique(c(0, rho_pub, if (cell_name == "party") -0.4)), rho_pub)),
        run_models(design, "error correlation 0.5", sims_models, cell = cell_name, mu = mu_ref, effect_mult = c(0, 1), tau_mult = 1, icc = share, rho = rho_pub, error_cor = 0.5))
      if (cell_name %in% c("party", "race")) {
        parts <- c(parts, list(run_models(design, "true effect varies with the SE", sims_models, cell = cell_name, mu = mu_ref, effect_mult = c(0, 1), tau_mult = 1, icc = share, rho = rho_pub, se_slope = 1)))
      }
    }
    list_rbind(parts) |> mutate(cell = cell_name, published_tau = NA_real_) |> save_cell("models", cell_name)
  }) |>
    list_rbind()
  if (!smoke) write_csv(models, file.path(output_dir, "meta_diagnosands.csv"))
  print(models |> filter(inquiry %in% c("mu", "contrast")) |> select(cell, model, estimator, inquiry, mu, effect_mult, tau_mult, icc, rho, mean_estimand, bias, power, coverage, failed), n = 40)
}

# Variations: the number of papers and the respondents per experiment, under the nested model ----
# tau at the published value and the paper share estimated; mu at a meaningful value named in advance (0.01, one
# percentage point of the choice probability) and at the published value; the contrast (women and men) at 0.01 and at the
# published value. k counts papers: half, published, double, and four times the published number.
if (stage %in% c("both", "variations") && !smoke) {
  n_multipliers <- c(0.5, 1, 2, 4)
  pub <- published_pars
  variations <-
    map(c("all", "gender"), \(cell_name) {
      design <- make_design(cell_name)
      mu_ref <- pub$mu[pub$cell == cell_name & pub$group == reference_group[[cell_name]]]
      published_effect <- if (cell_name == "all") mu_ref else pub$mu[pub$cell == cell_name & pub$group == "Female respondents"] - mu_ref
      k_pub <- n_distinct(estimates$paper[estimates$cell == cell_name])
      k_grid <- round(k_pub * c(0.5, 1, 2, 4))
      grids <- if (cell_name == "all") {
        list(c(label = "meaningful 0.01", mu = 0.01, effect_mult = 1), c(label = "published mu", mu = mu_ref, effect_mult = 1))
      } else {
        list(c(label = "meaningful 0.01", mu = mu_ref, effect_mult = 0.01 / published_effect), c(label = "published contrast", mu = mu_ref, effect_mult = 1))
      }
      map(grids, \(g) {
        diagnose_design(
          redesign(design, cell = cell_name, mu = as.numeric(g[["mu"]]), effect_mult = as.numeric(g[["effect_mult"]]), tau_mult = 1, icc = share, rho = rho_published[[cell_name]], k = k_grid, se_scale = 1 / sqrt(n_multipliers)),
          sims = sims_variations, diagnosands = meta_diagnosands)$diagnosands_df |>
          mutate(effect = g[["label"]], n_multiplier = round(1 / se_scale^2, 2), k_multiple = k / k_pub, sims = sims_variations) |>
          save_cell("variations", str_c(cell_name, " ", g[["label"]]))
      }) |>
        list_rbind() |>
        mutate(cell = cell_name)
    }) |>
    list_rbind()
  write_csv(variations, file.path(output_dir, "meta_variations.csv"))
}

# Selection models only: replace the selection rows of the models output ----
if (stage == "selection" && !smoke) {
  mu_ref <- published_pars$mu[published_pars$cell == "all"]
  new_rows <-
    run_models(make_design("all"), "selection 0.5", sims_models, cell = "all", mu = c(0, mu_ref), tau_mult = 1, icc = c(0, share), selection = 0.5) |>
    mutate(cell = "all", published_tau = NA_real_)
  old_cell <- read_csv(file.path(output_dir, "cells", "models", "all.csv"), show_col_types = FALSE)
  old_all <- read_csv(file.path(output_dir, "meta_diagnosands.csv"), show_col_types = FALSE)
  stopifnot(nrow(filter(old_cell, model == "selection 0.5")) == nrow(new_rows))
  write_csv(old_cell |> filter(model != "selection 0.5") |> bind_rows(new_rows) |> arrange(match(model, unique(old_cell$model))), file.path(output_dir, "cells", "models", "all.csv"))
  write_csv(old_all |> filter(!(cell == "all" & model == "selection 0.5")) |> bind_rows(new_rows) |> arrange(match(cell, unique(old_all$cell)), match(model, unique(old_all$model))), file.path(output_dir, "meta_diagnosands.csv"))
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} selection models replaced"))
}
