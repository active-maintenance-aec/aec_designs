# Green et al. (2016), Experiment 1: variations for a future design ----
# Run from the repository root. Holds four ex ante models fixed (effects of 0, 0.25, 0.5, and 1
# control SDs, the same for direct and spillover effects) and the rho = 0 copula, an ex post model in
# which effects differ across districts, so it checks the standard errors and coverage. The inverse
# probability weighted estimators rely only on random assignment with known probabilities; the
# unweighted difference in means, which ignores the unequal probabilities, is kept beside them to show
# what ignoring them costs under every model. Varies two things from the as-run baseline. (1) The
# number of districts: the finite population of 93 districts is copied into k disjoint regions (each
# with the deposit's adjacency matrix and the potential outcomes of the realized districts), and the
# restricted randomization is run independently in each region. (2) The cap on the number of treated
# districts per region, from the as-run 25 to 17 and 10. The as-run assignment is defined by the
# deposit's 10,000 accepted draws; the closest assignment defined for any cap is the deposit's
# procedure itself, reimplemented here (districts taken in random order, each removing its hand-coded
# neighbours, until the cap or no district is available; untreatable districts then set to untreated;
# a draw kept if no treated district has a treated neighbour under the half-mile adjacency matrix).
# At a cap of 25 it reproduces the deposit's treated-count distribution and its probabilities to
# within 0.02. A pool of 10,000 accepted draws per cap gives both the draw (one column per region) and
# the probabilities behind the weights, as in the deposit; the as-run matrix itself is not used, so
# the as-run assignment is untested. The cap cannot go above the as-run 25: with no two treated
# districts adjacent, columns of the deposit's matrix hold 20 to 25 treated districts. The realized
# districts are a finite population, so the potential outcomes are those of the realized districts
# and a region is a copy of the 93; the simulated standard deviation shrinks with the number of
# regions as an experiment on k independent copies of the same districts would. Writes output/variations.csv.

source("studies/green_etal_2016_study_1/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/green_etal_2016_study_1/schedules.R")
source("studies/green_etal_2016_study_1/ri_test.R")
# With RI_VARIATIONS=1 the randomization tests of ri_test.R are added as the primary tests (decided by
# Alex, 2026-12-14), each simulated test against 1,000 columns drawn independently per region from that
# region's pool, and the run writes output/ri_variations.csv; without it the script is as before.
ri_variations <- Sys.getenv("RI_VARIATIONS") == "1"
# Gate: the rebuilt schedules equal the saved ones (matched = saved, na_mismatch = 0, and
# max_difference at machine precision) before models.csv is joined below.
check <- check_schedules(schedules, output_dir, "^share_arm_(Control|Treated|Adjacent)$")
print(check)
stopifnot(check$matched == check$saved, check$na_mismatch == 0, check$max_difference < 1e-12)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.25, slope = 0", "Ex ante, effect = 0.5, slope = 0",
  "Ex ante, effect = 1, slope = 0", "Copula OLS, rho = 0")
stopifnot(all(variation_models %in% names(schedules)))
schedules <- map(schedules[variation_models], \(s) select(s, fid, treatable, dvote10, dvote08, dvote06, pvote08, matches("^share_arm_")))

# Pools of restricted randomizations, one per cap on the number of treated districts ----
# restricted_pool() is the deposit's Experiment_1_RA_Function.R: 10,000 accepted draws, and each
# district's probability of each condition as the row mean over them.
hand_coded <- deposit$A.handcoded
never_treated <- which(dat$treatable == 0)
restricted_pool <- function(max_treated, draws = 10000) {
  pool <- matrix(0, 93, draws)
  accepted <- 0
  while (accepted < draws) {
    available <- rep(TRUE, 93)
    z <- numeric(93)
    rank <- runif(93)
    while (any(available) && sum(z) < max_treated) {
      current <- which(rank == max(rank[available]))
      available[current] <- FALSE
      z[current] <- 1
      available[hand_coded[current, ] == 1] <- FALSE
    }
    z[never_treated] <- 0
    if (all(adjacency[z == 1, , drop = FALSE] %*% z == 0)) {
      accepted <- accepted + 1
      pool[, accepted] <- z
    }
  }
  pool
}
caps <- c(10, 17, 25)
set.seed(343)
pools <- map(set_names(caps), restricted_pool)
probabilities <- map(pools, \(pool) {
  spill <- adjacency %*% pool
  tibble(prob_treated = rowMeans(pool == 1), prob_adjacent = rowMeans(pool == 0 & spill > 0), prob_control = rowMeans(pool == 0 & spill == 0))
})
pool_check <-
  imap(pools, \(pool, cap) tibble(max_treated = as.numeric(cap), mean_treated = mean(colSums(pool)), min_treated = min(colSums(pool)), max_treated_drawn = max(colSums(pool)),
    min_probability = min(unlist(probabilities[[cap]][dat$treatable == 1, ])),
    max_difference_from_deposit = max(abs(probabilities[[cap]]$prob_control - dat$prob_control)[dat$treatable == 1]))) |>
  list_rbind()
write_csv(pool_check, file.path(output_dir, "pool_check.csv"))
print(pool_check)

# The design, with the number of regions and the cap as arguments ----
# One declaration per model, with only that model's schedule in its environment. The helpers are
# defined inside the function so multisession workers receive them with the design.
declare_variation <- function(schedules, model, pools, probabilities) {
  copies <- 1
  max_treated <- 25
  tile_regions <- function(data, copies, max_treated) {
    tiled <- dplyr::bind_rows(replicate(copies, data, simplify = FALSE))
    p <- probabilities[[as.character(max_treated)]]
    tiled$prob_treated <- rep(p$prob_treated, copies)
    tiled$prob_adjacent <- rep(p$prob_adjacent, copies)
    tiled$prob_control <- rep(p$prob_control, copies)
    tiled$pool_key <- max_treated
    tiled
  }
  # The pool and the number of regions are read from the data, so the handler does not depend on how
  # redesign() rebinds parameters. Regions are independent, so the permutation set stacks independent
  # column draws and the adjacency matrix is block diagonal.
  ri_terms_test <- ri_terms_test
  adjacency <- adjacency
  ri_handler <- function(data) {
    pool <- pools[[as.character(data$pool_key[1])]]
    regions <- nrow(data) / 93
    z_perm <- do.call(rbind, lapply(seq_len(regions), \(r) pool[, sample.int(ncol(pool), 1000)]))
    adjacency_tiled <- Matrix::bdiag(rep(list(adjacency), regions))
    test <- ri_terms_test(data, z_perm, adjacency_tiled, seq_len(1000))
    data.frame(
      estimator = c("RI, IPW covariates", "RI, IPW covariates", "RI F test"),
      term = c("armTreated", "armAdjacent", "joint"),
      estimate = c(test[["b_treated"]], test[["b_adjacent"]], NA),
      std.error = NA_real_,
      p.value = c(test[["p_treated"]], test[["p_adjacent"]], test[["p_value"]])
    )
  }
  variation <-
    declare_model(data = schedules[[model]], copies = copies, max_treated = max_treated, handler = tile_regions) +
    declare_inquiry(
      ATE_direct = mean((share_arm_Treated - share_arm_Control)[treatable == 1]),
      ATE_spillover = mean((share_arm_Adjacent - share_arm_Control)[treatable == 1])
    ) +
    declare_assignment(Z = as.vector(pools[[as.character(max_treated)]][, sample.int(ncol(pools[[1]]), copies, replace = TRUE)])) +
    declare_measurement(
      spillovers = as.vector(adjacency %*% matrix(Z, nrow = 93)),
      arm = factor(case_when(Z == 1 ~ "Treated", spillovers > 0 ~ "Adjacent", .default = "Control"), levels = c("Control", "Treated", "Adjacent")),
      weights = case_when(arm == "Treated" ~ 1 / prob_treated, arm == "Adjacent" ~ 1 / prob_adjacent, .default = 1 / prob_control)
    ) +
    declare_measurement(share = reveal_outcomes(share ~ arm)) +
    declare_estimator(share ~ arm, .method = lm_robust, weights = weights, se_type = "HC2", subset = treatable == 1,
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW") +
    declare_estimator(share ~ arm + dvote10 + dvote08 + dvote06 + pvote08, .method = lm_robust, weights = weights, se_type = "HC2", subset = treatable == 1,
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW covariates") +
    declare_estimator(share ~ arm, .method = lm_robust, se_type = "HC2", subset = treatable == 1,
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "Unweighted DIM")
  if (ri_variations) {
    variation <-
      variation +
      declare_inquiry(any_effect = mean(c(abs(share_arm_Treated - share_arm_Control)[treatable == 1], abs(share_arm_Adjacent - share_arm_Control)[treatable == 1]))) +
      declare_estimator(handler = ri_handler, inquiry = c("ATE_direct", "ATE_spillover", "any_effect"), label = "RI")
  }
  variation
}

# Diagnosis ----
# Vary one axis at a time from the baseline (one region, a cap of 25), each under every held model.
# diagnosands_df drops a parameter that a redesign() did not vary, so the defaults are filled after
# binding. Each model's cell is written to output/cells/ as it finishes.
recheck <- Sys.getenv("VARIATIONS_RECHECK") == "1"
sims <- if (recheck) 2000 else as.numeric(Sys.getenv("GREEN1_SIMS", "500"))
region_grid <- c(1, 2, 4, 8, 16)
cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- map(if (recheck) variation_models[1] else variation_models, \(m) {
  path <- file.path(cell_dir, str_c(if (ri_variations) "ri_" else "", if (recheck) "recheck_" else "variations_", sims, "_", make.names(m), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " ", m)
  base <- declare_variation(schedules[m], m, pools, probabilities)
  by_regions <- redesign(base, model = m, copies = region_grid)
  by_cap <- redesign(base, model = m, max_treated = c(10, 17))
  diagnosands_df <- as_tibble(diagnose_design(if (recheck) by_regions else c(by_regions, by_cap), sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

# The model's parameters are columns joined from models.csv, so a page never parses a model label.
models_joined <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  cells |>
  list_rbind() |>
  bind_rows(tibble(copies = numeric(), max_treated = numeric())) |>
  mutate(
    method = estimator,
    copies = replace_na(copies, 1),
    max_treated = replace_na(max_treated, 25),
    districts = 88 * copies,
    sims = sims
  ) |>
  left_join(select(models_joined, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, copies, districts, max_treated, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, str_c(if (ri_variations) "ri_" else "", if (recheck) "variations_size_recheck.csv" else "variations.csv")))
print(variations, n = Inf, width = Inf)
