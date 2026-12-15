# Green et al. (2016), Experiment 2: recheck of the 276-district crossing at 4,000 simulations ----
# Run from the repository root with RI_VARIATIONS=1 (the randomization test is then in the design, as in ri_variations.csv).
# The page says the first simulated size with power above 0.8 for the ad effect of 0.5 control-district SDs is 276
# districts (4 copies of the 69, 18 drawn): direct randomization test 0.828, HC2 IPW covariates 0.850, and IPW 0.818
# (500 simulations; spillover 0.952, 0.930, 0.906). This reruns that one cell, with variations.R's declaration (copied
# through declare_variation and the pools, same seed 343), at GREEN2_SIMS simulations (default 4,000) and writes
# output/crossing_recheck.csv beside the 500-simulation power.

source("studies/green_etal_2016_study_2/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/green_etal_2016_study_2/schedules.R")
source("studies/green_etal_2016_study_2/ri_test.R")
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
schedules <- map(schedules[variation_models], \(s) select(s, id, in_study, registereddems, jenningsvoteshare09, jenningsvoteshare05, matches("^share_arm_")))

# Pools of restricted randomizations, one per number of districts drawn at random ----
# restricted_pool() is the deposit's Experiment_2_RA_Function.R: unrestricted draws give the
# probabilities of each condition; the draws whose weighted t on the universe share is below one in
# absolute value are kept, 10,000 of them; and the probabilities behind the weights are the row means
# over the kept draws. The 16 always-treated districts are treated in every draw and do not
# remove their neighbours from the pool, as in the deposit; the 28 never-treated districts
# are never drawn.
n_districts <- nrow(dat)
draw_unrestricted <- function(n_drawn) {
  available <- dat$musttreat == 0 & dat$untreatable == 0
  z <- numeric(n_districts)
  for (j in seq_len(n_drawn)) {
    # A draw that runs out of districts before the number drawn is reached is dropped.
    if (!any(available)) return(rep(NA_real_, n_districts))
    pick <- if (sum(available) == 1) which(available) else sample(which(available), 1)
    z[pick] <- 1
    available[pick] <- FALSE
    available[adjacency[pick, ] > 0] <- FALSE
  }
  z[dat$musttreat == 1] <- 1
  z
}
conditions_of <- function(z_block) ifelse(z_block == 1, 3, ifelse(adjacency %*% z_block > 0, 2, 1))
restricted_pool <- function(n_drawn, raw_draws = 30000, kept = 10000) {
  raw <- vapply(seq_len(raw_draws), \(i) draw_unrestricted(n_drawn), numeric(n_districts))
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
    # A draw with no usable control or treated district has no t ratio and is rejected.
    if (sum(treated) < 2 || sum(!treated) < 2) return(Inf)
    fit <- stats::lm.wfit(x, dat$percentageuniverse[keep], w)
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
drawn_grid <- c(9, 18, 24)
pools <- map(set_names(drawn_grid), restricted_pool)
probabilities <- map(pools, \(pool) {
  condition <- conditions_of(pool)
  tibble(prob_treated = rowMeans(condition == 3), prob_adjacent = rowMeans(condition == 2), prob_control = rowMeans(condition == 1))
})
pool_check <-
  imap(pools, \(pool, label) tibble(n_drawn = as.numeric(label), mean_treated = mean(colSums(pool)),
    failed_draws_of_30000 = attr(pool, "failed"), accepted_share = attr(pool, "accepted_share"),
    min_probability = min(unlist(probabilities[[label]][dat$in_study == 1, ])),
    max_difference_from_deposit = max(abs(probabilities[[label]]$prob_control - dat$prob_control)[dat$in_study == 1]))) |>
  list_rbind()
write_csv(pool_check, file.path(output_dir, "pool_check.csv"))
print(pool_check)

# The design, with the number of regions and the number drawn as arguments ----
# One declaration per model, with only that model's schedule in its environment. The helpers are
# defined inside the function so multisession workers receive them with the design.
declare_variation <- function(schedules, model, pools, probabilities) {
  copies <- 1
  n_drawn <- 18
  tile_regions <- function(data, copies, n_drawn) {
    tiled <- dplyr::bind_rows(replicate(copies, data, simplify = FALSE))
    p <- probabilities[[as.character(n_drawn)]]
    tiled$prob_treated <- rep(p$prob_treated, copies)
    tiled$prob_adjacent <- rep(p$prob_adjacent, copies)
    tiled$prob_control <- rep(p$prob_control, copies)
    tiled$pool_key <- n_drawn
    tiled
  }
  # The pool and the number of regions are read from the data, so the handler does not depend on how
  # redesign() rebinds parameters. Regions are independent, so the permutation set stacks independent
  # column draws and the adjacency matrix is block diagonal.
  ri_terms_test <- ri_terms_test
  adjacency <- adjacency
  ri_handler <- function(data) {
    pool <- pools[[as.character(data$pool_key[1])]]
    regions <- nrow(data) / 128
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
    declare_model(data = schedules[[model]], copies = copies, n_drawn = n_drawn, handler = tile_regions) +
    declare_inquiry(
      ATE_direct = mean((share_arm_Treated - share_arm_Control)[in_study == 1]),
      ATE_spillover = mean((share_arm_Adjacent - share_arm_Control)[in_study == 1])
    ) +
    declare_assignment(Z = as.vector(pools[[as.character(n_drawn)]][, sample.int(ncol(pools[[1]]), copies, replace = TRUE)])) +
    declare_measurement(
      spillovers = as.vector(adjacency %*% matrix(Z, nrow = 128)),
      arm = factor(case_when(Z == 1 ~ "Treated", spillovers > 0 ~ "Adjacent", .default = "Control"), levels = c("Control", "Treated", "Adjacent")),
      weights = case_when(arm == "Treated" ~ 1 / prob_treated, arm == "Adjacent" ~ 1 / prob_adjacent, .default = 1 / prob_control)
    ) +
    declare_measurement(share = reveal_outcomes(share ~ arm)) +
    declare_estimator(share ~ arm, .method = lm_robust, weights = weights, se_type = "HC2", subset = in_study == 1,
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW") +
    declare_estimator(share ~ arm + registereddems + jenningsvoteshare09 + jenningsvoteshare05, .method = lm_robust, weights = weights, se_type = "HC2", subset = in_study == 1,
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW covariates") +
    declare_estimator(share ~ arm, .method = lm_robust, se_type = "HC2", subset = in_study == 1,
      term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "Unweighted DIM")
  if (ri_variations) {
    variation <-
      variation +
      declare_inquiry(any_effect = mean(c(abs(share_arm_Treated - share_arm_Control)[in_study == 1], abs(share_arm_Adjacent - share_arm_Control)[in_study == 1]))) +
      declare_estimator(handler = ri_handler, inquiry = c("ATE_direct", "ATE_spillover", "any_effect"), label = "RI")
  }
  variation
}

# Diagnosis ----
sims <- as.numeric(Sys.getenv("GREEN2_SIMS", "4000"))
m <- "Ex ante, effect = 0.5, slope = 0"
cell <- redesign(declare_variation(schedules[m], m, pools, probabilities), model = m, copies = 4)
new <-
  as_tibble(diagnose_design(cell, sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  filter(inquiry %in% c("ATE_direct", "ATE_spillover")) |>
  transmute(model, districts = 276, n_drawn = 18, inquiry, method = estimator, power_new = power, sims_new = sims, se_new = sqrt(power * (1 - power) / sims))
old <-
  read_csv(file.path(output_dir, "ri_variations.csv"), show_col_types = FALSE) |>
  filter(model == m, districts == 276, n_drawn == 18) |>
  select(inquiry, method, power_old = power, sims_old = sims)
result <- left_join(new, old, by = c("inquiry", "method"))
print(result, width = Inf)
if (sims >= 1000) write_csv(result, file.path(output_dir, "crossing_recheck.csv"))
