# Green, Krasno, Coppock, Farrer, Lenoir, and Zingher (2016), Experiment 3 (Virginia, 2013): the realized sample ----
# 131 precincts in Virginia's 2013 gubernatorial race, 30 of which were assigned lawn signs.
# The randomization was restricted twice: precincts were drawn one at a time,
# each drawn precinct removing its neighbours (the adjacency matrix) from the pool, until 30 were
# treated; 100,000 such draws were made, and the 10,000 whose weighted difference in the 2012
# Romney margin between treated and control precincts had |t| < 1 form the deposit's permutation
# matrix. The observed assignment is column 7210 of that matrix. A precinct's condition is Treated
# if it is in the column, else Adjacent if it has a treated neighbour, else Control, so it is a
# function of the assignment and the adjacency matrix, and each precinct's probability of each
# condition is the matrix's row mean. Outcome: the Cuccinelli share of the four-way 2013 vote.
# Covariates: the Obama share in 2012 and the Democratic (Shannon) share in the 2009 attorney
# general race, as in the paper's Model 2.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

original <- "~/git_projects/active_maintenance/green_etal_2016/original"
output_dir <- "studies/green_etal_2016_study_3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

deposit <- new.env()
load(file.path(original, "Experiment_3_Adjacencies.rdata"), envir = deposit)
load(file.path(original, "Experiment_3_Data_with_Random_Assignment.RData"), envir = deposit)
load(file.path(original, "exp_3.RData"), envir = deposit)

outcomes <- "share"
covariates <- c("obama_share_2012", "shannon_share_2009")

dat <-
  as_tibble(deposit$exp_3) |>
  transmute(
    precinct = precinct_id_2012, treatable = 1, share, obama_share_2012, shannon_share_2009, romney_margin,
    arm = factor(as.character(condition_factor), levels = c("Control", "Treated", "Adjacent")),
    prob_treated = restricted.prob.3, prob_adjacent = restricted.prob.2, prob_control = restricted.prob.1, weights
  )

# The restricted randomization as run: columns of the permutation matrix, and the adjacency matrix
# that turns an assignment into conditions.
z_matrix <- deposit$restricted.Z.block
adjacency <- deposit$adj

# Gates ----
# The condition computed from a column and the adjacency matrix equals the deposit's condition
# matrix in every column, the deposit's probabilities are the matrix's row means, the observed
# assignment is column 7210, and the observed weights are the inverse probability of the observed
# condition.
spill <- adjacency %*% z_matrix
condition_from_z <- ifelse(z_matrix == 1, 3, ifelse(spill > 0, 2, 1))
observed_column <- which(apply(z_matrix, 2, \(z) all(z == deposit$exp_3$Z.obs)))
assignment_check <-
  tibble(
    columns = ncol(z_matrix), units = nrow(z_matrix),
    condition_mismatches = sum(condition_from_z != deposit$restricted.condition.block),
    treated_per_column_min = min(colSums(z_matrix)), treated_per_column_max = max(colSums(z_matrix)),
    max_probability_difference = max(abs(dat$prob_treated - rowMeans(deposit$restricted.condition.block == 3)),
      abs(dat$prob_adjacent - rowMeans(deposit$restricted.condition.block == 2)), abs(dat$prob_control - rowMeans(deposit$restricted.condition.block == 1))),
    observed_column = observed_column[1], observed_matches_a_column = length(observed_column) > 0,
    duplicate_columns = sum(duplicated(t(z_matrix))),
    adjacency_symmetric = all(adjacency == t(adjacency)),
    min_probability = min(dat$prob_treated[rep(TRUE, nrow(dat))], dat$prob_adjacent[rep(TRUE, nrow(dat))], dat$prob_control[rep(TRUE, nrow(dat))]),
    observed_weight_min = min(dat$weights[rep(TRUE, nrow(dat))]), observed_weight_max = max(dat$weights[rep(TRUE, nrow(dat))]),
    weight_mismatches = sum(abs(dat$weights - 1 / case_when(dat$arm == "Treated" ~ dat$prob_treated, dat$arm == "Adjacent" ~ dat$prob_adjacent, .default = dat$prob_control)) > 1e-8)
  )
stopifnot(assignment_check$condition_mismatches == 0, assignment_check$weight_mismatches == 0, assignment_check$observed_column == 7210)
