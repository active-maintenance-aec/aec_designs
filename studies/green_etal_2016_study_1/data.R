# Green, Krasno, Coppock, Farrer, Lenoir, and Zingher (2016), Experiment 1 (NY-22, 2012): the realized sample ----
# 93 merged electoral districts in New York's 22nd congressional district, 25 of which were to be
# assigned lawn signs by a restricted randomization: districts were taken in random order, each
# taken district removed its hand-coded neighbours, and a draw was kept only if no treated district
# had a treated neighbour under the half-mile adjacency matrix. The deposit holds 10,000 accepted
# assignments (a permutation matrix) and, from them, each district's probability of being treated,
# adjacent to a treated district, or neither. Five districts were never treatable (11, 79, 80, 82,
# 85) and are set to untreated in every column; the paper analyses the other 88. A district's
# condition is its own assignment (Treated) or, if untreated, whether a neighbour is treated
# (Adjacent) or not (Control): the condition is a function of the assignment and the adjacency
# matrix. The observed assignment is not one of the 10,000 columns (it is the draw the authors
# made before the matrix was generated to estimate the probabilities). Outcome: the Democratic share
# of the 2012 congressional vote. Covariates: the Democratic shares in the 2006, 2008, and 2010
# congressional races and the 2008 presidential race.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

original <- "~/git_projects/active_maintenance/green_etal_2016/original"
output_dir <- "studies/green_etal_2016_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

deposit <- new.env()
load(file.path(original, "Experiment_1_Adjacencies.rdata"), envir = deposit)
load(file.path(original, "Experiment_1_Permutation_Matrix.rdata"), envir = deposit)
load(file.path(original, "exp_1.RData"), envir = deposit)

outcomes <- "share"
covariates <- c("dvote10", "dvote08", "dvote06", "pvote08")

# The 93 districts in the deposit's order (fid 0 to 92), with the observed condition, the
# deposit's probabilities of each condition, and its weights.
dat <-
  as_tibble(deposit$exp_1) |>
  transmute(
    fid, treatable, share = dvote12, dvote10, dvote08, dvote06, pvote08,
    arm = factor(as.character(condition_factor), levels = c("Control", "Treated", "Adjacent")),
    prob_treated = probs.1.0, prob_adjacent = probs.0.1, prob_control = probs.0.0, weights
  )

# The restricted randomization as run: columns of the permutation matrix, and the adjacency matrix
# that turns an assignment into conditions.
z_matrix <- deposit$Z93.block
adjacency <- deposit$A.93

# Gates ----
# The condition computed from a column and the adjacency matrix equals the deposit's condition
# matrix in every column, the deposit's probabilities are the matrix's row means, the five
# untreatable districts are never treated, and the observed weights are the inverse probability
# of the observed condition.
spill <- adjacency %*% z_matrix
condition_from_z <- ifelse(z_matrix == 1, ifelse(spill > 0, 1, 2), ifelse(spill > 0, 3, 4))
assignment_check <-
  tibble(
    columns = ncol(z_matrix), units = nrow(z_matrix),
    condition_mismatches = sum(condition_from_z != deposit$condition.block),
    treated_per_column_min = min(colSums(z_matrix)), treated_per_column_max = max(colSums(z_matrix)),
    max_probability_difference = max(abs(dat$prob_treated - rowMeans(deposit$condition.block == 2)),
      abs(dat$prob_adjacent - rowMeans(deposit$condition.block == 3)), abs(dat$prob_control - rowMeans(deposit$condition.block == 4))),
    untreatable_ever_treated = sum(z_matrix[dat$treatable == 0, ]),
    observed_is_a_column = any(apply(z_matrix, 2, \(z) all(z == (deposit$exp_1$Z.obs)))),
    observed_treated = sum(deposit$exp_1$Z.obs), treatable_districts = sum(dat$treatable),
    adjacency_symmetric = all(adjacency == t(adjacency)),
    min_probability = min(dat$prob_treated[dat$treatable == 1], dat$prob_adjacent[dat$treatable == 1], dat$prob_control[dat$treatable == 1]),
    observed_weight_min = min(dat$weights[dat$treatable == 1]), observed_weight_max = max(dat$weights[dat$treatable == 1]),
    weight_mismatches = sum(abs(dat$weights - 1 / case_when(dat$arm == "Treated" ~ dat$prob_treated, dat$arm == "Adjacent" ~ dat$prob_adjacent, .default = dat$prob_control)) > 1e-8)
  )
stopifnot(assignment_check$condition_mismatches == 0, assignment_check$untreatable_ever_treated == 0, assignment_check$weight_mismatches == 0)
