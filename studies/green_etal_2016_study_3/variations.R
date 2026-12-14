# Green et al. (2016), Experiment 3: variations for a future design ----
# Run from the repository root. Holds four ex ante models fixed (effects of 0, 0.25, 0.5, and 1
# control SDs, the same for direct and spillover effects) and the rho = 0 copula, an ex post model in
# which effects differ across precincts, so it checks the standard errors and coverage. The inverse
# probability weighted estimators rely only on random assignment with known probabilities; the
# unweighted difference in means, which ignores the unequal probabilities, is kept beside them to show
# what ignoring them costs under every model. Varies two things from the as-run baseline. (1) The
# number of precincts: the finite population of 131 precincts is copied into k disjoint regions (each
# with the deposit's adjacency matrix and the potential outcomes of the realized precincts), and the
# restricted randomization is run independently in each region. (2) The number of treated precincts
# per region, from the as-run 30 to 15 and 40. The as-run assignment is defined by the deposit's
# 10,000 accepted draws; the closest assignment defined for any number treated is the deposit's
# procedure itself, reimplemented here (precincts drawn one at a time, each drawn precinct removing
# its neighbours from the pool, until the number treated is reached; draws kept when the weighted
# difference in the 2012 Romney margin between treated and control precincts has |t| < 1, with the
# weights from the probabilities of the unrestricted draws, as in the deposit). A pool of 10,000
# accepted draws per number treated gives both the draw (one column per region) and the
# probabilities behind the weights, as in the deposit; the as-run matrix itself is not used, so the
# as-run assignment is untested. Beyond 40 treated, the procedure often cannot place the treated
# precincts without adjacent pairs (it fails in 19 percent of draws at 45). The realized precincts
# are a finite population, so the potential outcomes are those of the realized precincts and a region
# is a copy of the 131; the simulated standard deviation shrinks with the number of regions as an
# experiment on k independent copies of the same precincts would. Writes output/variations.csv.

source("studies/green_etal_2016_study_3/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/green_etal_2016_study_3/schedules.R")
# Gate: the rebuilt schedules equal the saved ones (matched = saved, na_mismatch = 0, and
# max_difference at machine precision) before models.csv is joined below.
check <- check_schedules(schedules, output_dir, "^share_arm_(Control|Treated|Adjacent)$")
print(check)
stopifnot(check$matched == check$saved, check$na_mismatch == 0, check$max_difference < 1e-12)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.25, slope = 0", "Ex ante, effect = 0.5, slope = 0",
  "Ex ante, effect = 1, slope = 0", "Copula OLS, rho = 0")
stopifnot(all(variation_models %in% names(schedules)))
schedules <- map(schedules[variation_models], \(s) select(s, precinct, treatable, obama_share_2012, shannon_share_2009, matches("^share_arm_")))

# Pools of restricted randomizations, one per number of treated precincts ----
# restricted_pool() is the deposit's Experiment_3_RA_Function.R: unrestricted draws give the
# probabilities of each condition; the draws whose weighted t on the 2012 Romney margin is below one
# in absolute value are kept, 10,000 of them; and the probabilities behind the weights are the row
# means over the kept draws.
n_precincts <- nrow(dat)
draw_unrestricted <- function(n_treated) {
  available <- rep(TRUE, n_precincts)
  z <- numeric(n_precincts)
  for (j in seq_len(n_treated)) {
    # A draw that runs out of precincts before the number treated is reached (rare at 40) is dropped.
    if (!any(available)) return(rep(NA_real_, n_precincts))
    pick <- if (sum(available) == 1) which(available) else sample(which(available), 1)
    z[pick] <- 1
    available[pick] <- FALSE
    available[adjacency[pick, ] > 0] <- FALSE
  }
  z
}
conditions_of <- function(z_block) ifelse(z_block == 1, 3, ifelse(adjacency %*% z_block > 0, 2, 1))
restricted_pool <- function(n_treated, raw_draws = 30000, kept = 10000) {
  raw <- vapply(seq_len(raw_draws), \(i) draw_unrestricted(n_treated), numeric(n_precincts))
  failed <- sum(is.na(colSums(raw)))
  raw <- raw[, !is.na(colSums(raw))]
  condition <- conditions_of(raw)
  p <- map(1:3, \(k) rowMeans(condition == k))
  usable <- p[[1]] > 0 & p[[1]] < 1 & p[[3]] > 0 & p[[3]] < 1
  t_ratio <- vapply(seq_len(ncol(raw)), \(i) {
    keep <- usable & condition[, i] %in% c(1, 3)
    treated <- condition[keep, i] == 3
    w <- ifelse(treated, 1 / p[[3]][keep], 1 / p[[1]][keep])
    x <- cbind(1, treated)
    # A draw with no usable control or treated precinct has no t ratio and is rejected.
    if (sum(treated) < 2 || sum(!treated) < 2) return(Inf)
    fit <- stats::lm.wfit(x, dat$romney_margin[keep], w)
    sigma2 <- sum(w * fit$residuals^2) / (sum(keep) - 2)
    unname(fit$coefficients[2] / sqrt(sigma2 * solve(crossprod(x * sqrt(w)))[2, 2]))
  }, numeric(1))
  accepted <- which(abs(t_ratio) < 1)
  stopifnot(length(accepted) >= kept)
  pool <- raw[, sample(accepted, kept)]
  attr(pool, "failed") <- failed
  attr(pool, "accepted_share") <- length(accepted) / ncol(raw)
  pool
}
set.seed(343)
treated_grid <- c(15, 30, 40)
pools <- map(set_names(treated_grid), restricted_pool)
probabilities <- map(pools, \(pool) {
  condition <- conditions_of(pool)
  tibble(prob_treated = rowMeans(condition == 3), prob_adjacent = rowMeans(condition == 2), prob_control = rowMeans(condition == 1))
})
pool_check <-
  imap(pools, \(pool, label) tibble(n_treated = as.numeric(label), mean_treated = mean(colSums(pool)),
    failed_draws_of_30000 = attr(pool, "failed"), accepted_share = attr(pool, "accepted_share"),
    min_probability = min(unlist(probabilities[[label]])),
    max_difference_from_deposit = max(abs(probabilities[[label]]$prob_control - dat$prob_control)))) |>
  list_rbind()
write_csv(pool_check, file.path(output_dir, "pool_check.csv"))
print(pool_check)

# The design, with the number of regions and the cap as arguments ----
# One declaration per model, with only that model's schedule in its environment. The helpers are
# defined inside the function so multisession workers receive them with the design.
declare_variation <- function(schedules, model, pools, probabilities) {
  copies <- 1
  n_treated <- 30
  tile_regions <- function(data, copies, n_treated) {
    tiled <- dplyr::bind_rows(replicate(copies, data, simplify = FALSE))
    p <- probabilities[[as.character(n_treated)]]
    tiled$prob_treated <- rep(p$prob_treated, copies)
    tiled$prob_adjacent <- rep(p$prob_adjacent, copies)
    tiled$prob_control <- rep(p$prob_control, copies)
    tiled
  }
  declare_model(data = schedules[[model]], copies = copies, n_treated = n_treated, handler = tile_regions) +
  declare_inquiry(
    ATE_direct = mean(share_arm_Treated - share_arm_Control),
    ATE_spillover = mean(share_arm_Adjacent - share_arm_Control)
  ) +
  declare_assignment(Z = as.vector(pools[[as.character(n_treated)]][, sample.int(ncol(pools[[1]]), copies, replace = TRUE)])) +
  declare_measurement(
    spillovers = as.vector(adjacency %*% matrix(Z, nrow = 131)),
    arm = factor(case_when(Z == 1 ~ "Treated", spillovers > 0 ~ "Adjacent", .default = "Control"), levels = c("Control", "Treated", "Adjacent")),
    weights = case_when(arm == "Treated" ~ 1 / prob_treated, arm == "Adjacent" ~ 1 / prob_adjacent, .default = 1 / prob_control)
  ) +
  declare_measurement(share = reveal_outcomes(share ~ arm)) +
  declare_estimator(share ~ arm, .method = lm_robust, weights = weights, se_type = "HC2",
    term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW") +
  declare_estimator(share ~ arm + obama_share_2012 + shannon_share_2009, .method = lm_robust, weights = weights, se_type = "HC2",
    term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW covariates") +
  declare_estimator(share ~ arm, .method = lm_robust, se_type = "HC2",
    term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "Unweighted DIM")
}

# Diagnosis ----
# Vary one axis at a time from the baseline (one region, 30 treated), each under every held model.
# diagnosands_df drops a parameter that a redesign() did not vary, so the defaults are filled after
# binding. Each model's cell is written to output/cells/ as it finishes.
recheck <- Sys.getenv("VARIATIONS_RECHECK") == "1"
sims <- if (recheck) 2000 else as.numeric(Sys.getenv("GREEN3_SIMS", "500"))
region_grid <- c(1, 2, 4, 8, 16)
cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- map(if (recheck) variation_models[1] else variation_models, \(m) {
  path <- file.path(cell_dir, str_c(if (recheck) "recheck_" else "variations_", sims, "_", make.names(m), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " ", m)
  base <- declare_variation(schedules[m], m, pools, probabilities)
  by_regions <- redesign(base, model = m, copies = region_grid)
  by_treated <- redesign(base, model = m, n_treated = c(15, 40))
  diagnosands_df <- as_tibble(diagnose_design(if (recheck) by_regions else c(by_regions, by_treated), sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

# The model's parameters are columns joined from models.csv, so a page never parses a model label.
models_joined <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  cells |>
  list_rbind() |>
  bind_rows(tibble(copies = numeric(), n_treated = numeric())) |>
  mutate(
    method = estimator,
    copies = replace_na(copies, 1),
    n_treated = replace_na(n_treated, 30),
    precincts = 131 * copies,
    sims = sims
  ) |>
  left_join(select(models_joined, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, copies, precincts, n_treated, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, if (recheck) "variations_size_recheck.csv" else "variations.csv"))
print(variations, n = Inf, width = Inf)
