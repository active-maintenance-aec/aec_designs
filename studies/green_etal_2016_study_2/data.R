# Green, Krasno, Coppock, Farrer, Lenoir, and Zingher (2016), Experiment 2 (Albany, 2013): the realized sample ----
# 128 election districts in Albany, New York, for the 2013 Democratic mayoral primary. Sixteen
# districts were always treated (musttreat) and 28 were never treated (untreatable); 18 more were
# drawn one at a time, each drawn district removing its neighbours (the adjacency matrix) from the
# pool, so 34 districts are treated in every column. 100,000 such draws were made and 10,000 of them
# whose weighted difference in the share of registered Democrats in the "universe" (percentageuniverse)
# between treated and control districts had |t| < 1 form the deposit's permutation matrix. The
# observed assignment is column 7210 of that matrix. (The archive's Experiment_2_Analysis.R picks column
# 8243 on R 3.6 and later, a change in sample(); the maintained reproduction and this declaration use
# the pre-saved exp_2.RData, which encodes column 7210, the assignment that was run.) A district's
# condition is Treated if it is in the column, else Adjacent if it has a treated neighbour, else
# Control, so it is a function of the assignment and the adjacency matrix, and each district's
# probability of each condition is the matrix's row mean. The paper analyses the 69 districts whose
# three probabilities all lie strictly between 0 and 1 (include == 1). Outcome: Kathy Sheehan's share
# of the 2013 primary vote among the three candidates. Covariates: the number of registered Democrats,
# and Jennings's two-candidate shares in 2009 and 2005, as in the paper's Model 2.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

original <- "~/git_projects/active_maintenance/green_etal_2016/original"
output_dir <- "studies/green_etal_2016_study_2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

deposit <- new.env()
load(file.path(original, "Experiment_2_Permutation_Matrix.rdata"), envir = deposit)
load(file.path(original, "Experiment_2_Past_Elections.RData"), envir = deposit)
load(file.path(original, "exp_2.RData"), envir = deposit)

outcomes <- "share"
covariates <- c("registereddems", "jenningsvoteshare09", "jenningsvoteshare05")

# The 128 districts in the deposit's order, with the observed condition, the deposit's probabilities
# of each condition, and its weights. in_study marks the 69 districts the paper analyses.
dat <-
  as_tibble(deposit$exp_2) |>
  transmute(
    id, in_study = include, musttreat, untreatable, share, registereddems, jenningsvoteshare09, jenningsvoteshare05, percentageuniverse,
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
# assignment is column 7210, the always-treated districts are treated and the never-treated
# districts untreated in every column, and the observed weights are the inverse probability of the
# observed condition.
spill <- adjacency %*% z_matrix
condition_from_z <- ifelse(z_matrix == 1, 3, ifelse(spill > 0, 2, 1))
observed_column <- which(apply(z_matrix, 2, \(z) all(z == deposit$exp_2$Z.obs)))
analysed_rows <- dat$in_study == 1
assignment_check <-
  tibble(
    columns = ncol(z_matrix), units = nrow(z_matrix), analysed_units = sum(analysed_rows),
    musttreat_units = sum(dat$musttreat), untreatable_units = sum(dat$untreatable),
    other_outside_units = sum(!analysed_rows & dat$musttreat == 0 & dat$untreatable == 0),
    condition_mismatches = sum(condition_from_z != deposit$restricted.condition.block),
    treated_per_column_min = min(colSums(z_matrix)), treated_per_column_max = max(colSums(z_matrix)),
    max_probability_difference = max(abs(dat$prob_treated - rowMeans(deposit$restricted.condition.block == 3)),
      abs(dat$prob_adjacent - rowMeans(deposit$restricted.condition.block == 2)), abs(dat$prob_control - rowMeans(deposit$restricted.condition.block == 1))),
    musttreat_untreated_draws = sum(z_matrix[dat$musttreat == 1, ] == 0), untreatable_treated_draws = sum(z_matrix[dat$untreatable == 1, ]),
    observed_column = observed_column[1], observed_matches_a_column = length(observed_column) > 0,
    duplicate_columns = sum(duplicated(t(z_matrix))),
    adjacency_symmetric = all(adjacency == t(adjacency)),
    in_study_matches_probabilities = all(analysed_rows == (dat$prob_treated > 0 & dat$prob_treated < 1 & dat$prob_adjacent > 0 & dat$prob_adjacent < 1 & dat$prob_control > 0 & dat$prob_control < 1)),
    min_probability = min(dat$prob_treated[analysed_rows], dat$prob_adjacent[analysed_rows], dat$prob_control[analysed_rows]),
    observed_weight_min = min(dat$weights[analysed_rows]), observed_weight_max = max(dat$weights[analysed_rows]),
    weight_mismatches = sum(abs(dat$weights - 1 / case_when(dat$arm == "Treated" ~ dat$prob_treated, dat$arm == "Adjacent" ~ dat$prob_adjacent, .default = dat$prob_control)) > 1e-8)
  )
stopifnot(assignment_check$condition_mismatches == 0, assignment_check$weight_mismatches == 0, assignment_check$observed_column == 7210,
  assignment_check$musttreat_untreated_draws == 0, assignment_check$untreatable_treated_draws == 0, assignment_check$in_study_matches_probabilities)
