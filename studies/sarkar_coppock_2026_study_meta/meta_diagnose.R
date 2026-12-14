# Sarkar and Coppock (2026): diagnosis of the meta-analysis design ----
# Run from the repository root. For each of the nine cells the models cross mu (0, the published pooled estimate) with
# tau (0, the published, twice it) and icc (0, the published model, and the cell's intraclass share: estimated from the
# paper's own data where it is identified and not zero, otherwise 0.5, hypothesized; see output/cell_facts.csv). Then, at
# the published tau, four more kinds of model: selection (an estimate not significant at 0.05 enters with probability 0.5
# relative to a significant one, K held at the published value), within-paper error correlation of 0.5, and, in the five cells where the
# real estimates correlate with their SEs by more than 0.3 in absolute value, a true effect that varies with the SE at the
# fitted slope. The models under the paper's own assumptions (icc 0, no selection, no error correlation) run 2,000
# simulations; the rest 1,000. Each cell's diagnosands are written to output/cells/ as the cell finishes, and every
# output carries a `sims` column. SARKAR_SMOKE=1 runs a few simulations on two cells and writes nothing;
# SARKAR_STAGE=selection reruns only the selection models (paper-level selection, at icc 0 and the cell's share) and replaces
# those rows in each cell's file (the first run drew selection at the estimate level; the brief was corrected). SARKAR_CELLS (comma-separated cell numbers) runs some cells. Two workers.

smoke <- identical(Sys.getenv("SARKAR_SMOKE"), "1")
source("studies/sarkar_coppock_2026_study_meta/meta_design.R")
library(future)
plan(multisession, workers = 2)
set.seed(343)
output_dir <- "studies/sarkar_coppock_2026_study_meta/output"
dir.create(file.path(output_dir, "cells"), showWarnings = FALSE)

facts <- read_csv(file.path(output_dir, "cell_facts.csv"), show_col_types = FALSE)
check <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE) |> select(cell, declared_mu, declared_tau) |> left_join(facts |> select(cell, icc_used, icc_is_hypothesized, cor_estimate_se, se_slope), by = "cell") |> arrange(cell)
cell_numbers <- if (nzchar(Sys.getenv("SARKAR_CELLS"))) as.integer(str_split_1(Sys.getenv("SARKAR_CELLS"), ",")) else seq_len(nrow(check))
if (smoke) cell_numbers <- c(1, 7)

selection_only <- identical(Sys.getenv("SARKAR_STAGE"), "selection")
run_cell <- function(cell, declared_mu, declared_tau, icc_used, cor_estimate_se, se_slope, ...) {
  sims_own <- if (smoke) 4 else 2000
  sims_other <- if (smoke) 4 else 1000
  tau_grid <- c(0, declared_tau, 2 * declared_tau)
  # The paper's own model: independent effects, no selection, independent errors
  own <- redesign(meta_design, cell = cell, mu = c(0, declared_mu), tau = tau_grid, icc = 0)
  own_df <- if (selection_only) NULL else diagnose_design(own, sims = sims_own, diagnosands = meta_diagnosands)$diagnosands_df |> mutate(model = "own", sims = sims_own)
  # Nesting: the cell's intraclass share where tau is not zero
  nested_df <- if (selection_only) NULL else diagnose_design(redesign(meta_design, cell = cell, mu = c(0, declared_mu), tau = tau_grid[-1], icc = icc_used), sims = sims_other, diagnosands = meta_diagnosands)$diagnosands_df |> mutate(model = "nested", sims = sims_other)
  # Selection, and error correlation, at the published tau
  selection_df <- diagnose_design(redesign(meta_design, cell = cell, mu = c(0, declared_mu), tau = declared_tau, icc = unique(c(0, icc_used)), selection = 0.5), sims = sims_other, diagnosands = meta_diagnosands)$diagnosands_df |> mutate(model = "selection", sims = sims_other)
  error_df <- if (selection_only) NULL else diagnose_design(redesign(meta_design, cell = cell, mu = c(0, declared_mu), tau = declared_tau, icc = c(0, icc_used), error_cor = 0.5), sims = sims_other, diagnosands = meta_diagnosands)$diagnosands_df |> mutate(model = "error_cor", sims = sims_other)
  slope_df <- if (!selection_only && abs(cor_estimate_se) > 0.3) diagnose_design(redesign(meta_design, cell = cell, mu = c(0, declared_mu), tau = declared_tau, icc = 0, se_slope = se_slope), sims = sims_other, diagnosands = meta_diagnosands)$diagnosands_df |> mutate(model = "se_slope", sims = sims_other)
  if (selection_only) {
    file <- file.path(output_dir, "cells", str_c(str_replace_all(cell, "[^A-Za-z0-9]+", "_"), ".csv"))
    old <- read_csv(file, show_col_types = FALSE)
    new <- selection_df |> mutate(published_mu = declared_mu, published_tau = declared_tau, tau_multiple = tau / declared_tau)
    out <- bind_rows(old |> filter(model != "selection"), new)
    write_csv(out, file)
    print(str_glue("{format(Sys.time(), '%H:%M:%S')} {cell} selection rows replaced"))
    return(out)
  }
  out <- bind_rows(own_df, nested_df, selection_df, error_df, slope_df) |> mutate(published_mu = declared_mu, published_tau = declared_tau, tau_multiple = tau / declared_tau)
  if (!smoke) write_csv(out, file.path(output_dir, "cells", str_c(str_replace_all(cell, "[^A-Za-z0-9]+", "_"), ".csv")))
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {cell} done"))
  out
}

diagnosands <- check[cell_numbers, ] |> pmap(run_cell) |> list_rbind()
if (smoke) {
  print(diagnosands |> select(cell, model, mu, tau, icc, error_cor, selection, estimator, inquiry, bias, sd_estimate, power, coverage, fail_share), n = 40)
  quit(save = "no")
}
write_csv(diagnosands, file.path(output_dir, "meta_diagnosands.csv"))
