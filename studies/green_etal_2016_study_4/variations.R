# Green et al. (2016), Experiment 4: variations for a future design ----
# Run from the repository root. Holds four ex ante models fixed (effects of 0, 0.25, 0.5, and 1
# control SDs, the same for direct and spillover effects), the rho = 0 copula, an ex post model in
# which effects differ across districts, and the sharp null at the observed outcomes, the one held
# model that keeps the observed outcomes' dependence across neighbouring districts (the diagnosis
# found that dependence makes the HC2 tests reject a true null about 19 percent of the time), so the
# last two check the standard errors and coverage. The inverse
# probability weighted estimators rely only on random assignment with known probabilities; the
# unweighted difference in means, which ignores the unequal probabilities, is kept beside them to show
# what ignoring them costs under every model. Varies two things from the as-run baseline. (1) The
# number of districts: the finite population of 88 districts is copied into k disjoint regions (each
# with the deposit's adjacency matrix and the potential outcomes of the realized districts), and the
# restricted randomization is run independently in each region. (2) The number of treated districts
# per region, from the as-run 20 to 10 and 30. The as-run assignment is defined by the deposit's
# 10,000 accepted draws; the closest assignment defined for any number treated is the deposit's
# procedure itself, reimplemented here (complete random assignment of the number treated; draws kept
# when the overall F-test p-values of the deposit's three weighted regressions of assignment on the
# six past-vote shares are all above 0.25, with the weights from the probabilities of the
# unrestricted draws, as in the deposit). A pool of 10,000 accepted draws per number treated gives
# both the draw (one column per region) and the probabilities behind the weights, as in the deposit;
# the as-run matrix itself is not used, so the as-run assignment is untested. The realized districts
# are a finite population, so the potential outcomes are those of the realized districts and a region
# is a copy of the 88; the simulated standard deviation shrinks with the number of regions as an
# experiment on k independent copies of the same districts would. Writes output/variations.csv.

source("studies/green_etal_2016_study_4/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/green_etal_2016_study_4/schedules.R")
source("studies/green_etal_2016_study_4/ri_test.R")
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
  "Ex ante, effect = 1, slope = 0", "Copula OLS, rho = 0", "Sharp null")
stopifnot(all(variation_models %in% names(schedules)))
schedules <- map(schedules[variation_models], \(s) select(s, district, treatable, GOVP2010, USPP2008, GOVP2006, USPP2004, GOVP2002, USPP2000, matches("^share_arm_")))

# Pools of restricted randomizations, one per number of treated districts ----
# restricted_pool() is the deposit's Experiment_4_RA_Function.R: unrestricted draws (complete random
# assignment of the number treated) give the probabilities of each condition; the draws for which
# three weighted regressions of assignment on the six past-vote shares each have an overall F-test
# p-value above 0.25 are kept, 10,000 of them; and the probabilities behind the weights are the row
# means over the kept draws. The deposit's three regressions are treated against adjacent, adjacent
# against treated (the same test, since the outcome is the complement), and treated against control,
# among the districts whose unrestricted probabilities of every condition lie strictly between 0 and 1.
n_districts <- nrow(dat)
past_votes <- as.matrix(dat[, covariates])
conditions_of <- function(z_block) ifelse(z_block == 1, 3, ifelse(adjacency %*% z_block > 0, 2, 1))
# Overall F-test p-value of a weighted regression of y on the past votes; a draw with too few
# districts or a constant outcome in the subset has no test and is rejected (p = 0).
weighted_f_p <- function(y, x, w) {
  n <- length(y)
  k <- ncol(x)
  if (n <= k + 1 || length(unique(y)) < 2) return(0)
  fit <- stats::lm.wfit(cbind(1, x), y, w)
  if (fit$rank < k + 1) return(0)
  rss <- sum(w * fit$residuals^2)
  tss <- sum(w * (y - sum(w * y) / sum(w))^2)
  stats::pf(((tss - rss) / k) / (rss / (n - k - 1)), k, n - k - 1, lower.tail = FALSE)
}
restricted_pool <- function(n_treated, raw_draws = 60000, kept = 10000) {
  raw <- vapply(seq_len(raw_draws), \(i) replace(numeric(n_districts), sample.int(n_districts, n_treated), 1), numeric(n_districts))
  condition <- conditions_of(raw)
  p <- map(1:3, \(k) rowMeans(condition == k))
  usable <- p[[1]] > 0 & p[[1]] < 1 & p[[2]] > 0 & p[[2]] < 1 & p[[3]] > 0 & p[[3]] < 1
  balanced <- vapply(seq_len(ncol(raw)), \(i) {
    w <- ifelse(condition[, i] == 3, 1 / p[[3]], ifelse(condition[, i] == 2, 1 / p[[2]], 1 / p[[1]]))
    treated_or_adjacent <- usable & condition[, i] != 1
    treated_or_control <- usable & condition[, i] != 2
    p_treated_adjacent <- weighted_f_p(as.numeric(condition[treated_or_adjacent, i] == 3), past_votes[treated_or_adjacent, , drop = FALSE], w[treated_or_adjacent])
    p_treated_control <- weighted_f_p(as.numeric(condition[treated_or_control, i] == 3), past_votes[treated_or_control, , drop = FALSE], w[treated_or_control])
    p_treated_adjacent > 0.25 && p_treated_control > 0.25
  }, logical(1))
  accepted <- which(balanced)
  stopifnot(length(accepted) >= kept)
  pool <- raw[, sample(accepted, kept)]
  attr(pool, "accepted_share") <- length(accepted) / ncol(raw)
  pool
}
set.seed(343)
treated_grid <- c(10, 20, 30)
pools <- map(set_names(treated_grid), restricted_pool)
probabilities <- map(pools, \(pool) {
  condition <- conditions_of(pool)
  tibble(prob_treated = rowMeans(condition == 3), prob_adjacent = rowMeans(condition == 2), prob_control = rowMeans(condition == 1))
})
pool_check <-
  imap(pools, \(pool, label) tibble(n_treated = as.numeric(label), mean_treated = mean(colSums(pool)),
    accepted_share = attr(pool, "accepted_share"),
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
  n_treated <- 20
  tile_regions <- function(data, copies, n_treated) {
    tiled <- dplyr::bind_rows(replicate(copies, data, simplify = FALSE))
    p <- probabilities[[as.character(n_treated)]]
    tiled$prob_treated <- rep(p$prob_treated, copies)
    tiled$prob_adjacent <- rep(p$prob_adjacent, copies)
    tiled$prob_control <- rep(p$prob_control, copies)
    tiled$pool_key <- n_treated
    tiled
  }
  # The pool and the number of regions are read from the data, so the handler does not depend on how
  # redesign() rebinds parameters. Regions are independent, so the permutation set stacks independent
  # column draws and the adjacency matrix is block diagonal.
  ri_terms_test <- ri_terms_test
  adjacency <- adjacency
  ri_handler <- function(data) {
    pool <- pools[[as.character(data$pool_key[1])]]
    regions <- nrow(data) / 88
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
    declare_model(data = schedules[[model]], copies = copies, n_treated = n_treated, handler = tile_regions) +
    declare_inquiry(
      ATE_direct = mean(share_arm_Treated - share_arm_Control),
      ATE_spillover = mean(share_arm_Adjacent - share_arm_Control)
    ) +
    declare_assignment(Z = as.vector(pools[[as.character(n_treated)]][, sample.int(ncol(pools[[1]]), copies, replace = TRUE)])) +
    declare_measurement(
      spillovers = as.vector(adjacency %*% matrix(Z, nrow = 88)),
      arm = factor(case_when(Z == 1 ~ "Treated", spillovers > 0 ~ "Adjacent", .default = "Control"), levels = c("Control", "Treated", "Adjacent")),
      weights = case_when(arm == "Treated" ~ 1 / prob_treated, arm == "Adjacent" ~ 1 / prob_adjacent, .default = 1 / prob_control)
    ) +
    declare_measurement(share = reveal_outcomes(share ~ arm)) +
    declare_estimator(share ~ arm, .method = lm_robust, weights = weights, se_type = "HC2",
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW") +
    declare_estimator(share ~ arm + GOVP2010 + USPP2008 + GOVP2006 + USPP2004 + GOVP2002 + USPP2000, .method = lm_robust, weights = weights, se_type = "HC2",
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW covariates") +
    declare_estimator(share ~ arm, .method = lm_robust, se_type = "HC2",
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "Unweighted DIM")
  if (ri_variations) {
    variation <-
      variation +
      declare_inquiry(any_effect = mean(c(abs(share_arm_Treated - share_arm_Control), abs(share_arm_Adjacent - share_arm_Control)))) +
      declare_estimator(handler = ri_handler, inquiry = c("ATE_direct", "ATE_spillover", "any_effect"), label = "RI")
  }
  variation
}

# Diagnosis ----
# Vary one axis at a time from the baseline (one region, 20 treated), each under every held model.
# diagnosands_df drops a parameter that a redesign() did not vary, so the defaults are filled after
# binding. Each model's cell is written to output/cells/ as it finishes.
recheck <- Sys.getenv("VARIATIONS_RECHECK") == "1"
sims <- if (recheck) 2000 else as.numeric(Sys.getenv("GREEN4_SIMS", "500"))
region_grid <- c(1, 2, 4, 8, 16)
cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- map(if (recheck) c(variation_models[1], "Sharp null") else variation_models, \(m) {
  path <- file.path(cell_dir, str_c(if (ri_variations) "ri_" else "", if (recheck) "recheck_" else "variations_", sims, "_", make.names(m), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " ", m)
  base <- declare_variation(schedules[m], m, pools, probabilities)
  by_regions <- redesign(base, model = m, copies = region_grid)
  by_treated <- redesign(base, model = m, n_treated = c(10, 30))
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
    n_treated = replace_na(n_treated, 20),
    districts = 88 * copies,
    sims = sims
  ) |>
  left_join(select(models_joined, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, copies, districts, n_treated, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, str_c(if (ri_variations) "ri_" else "", if (recheck) "variations_size_recheck.csv" else "variations.csv")))
print(variations, n = Inf, width = Inf)
