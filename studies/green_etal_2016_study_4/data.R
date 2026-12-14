# Green, Krasno, Coppock, Farrer, Lenoir, and Zingher (2016), Experiment 4 (Cumberland County, Pennsylvania, 2015): the realized sample ----
# 88 voting districts in Pennsylvania's 41st House district, for the 2015 primary for
# county commissioner, 20 of which were assigned lawn signs by complete random assignment
# (`complete_ra(N = 88, m = 20)`), restricted to draws that balanced past votes: 100,000 draws were
# made, and the 10,000 for which three weighted regressions of assignment on six past-vote
# shares each had an overall F-test p-value above 0.25 form the deposit's permutation matrix.
# The observed assignment is column 5623 of that matrix. A district's condition is Treated if it is in the column,
# else Adjacent if it has a treated neighbour in the adjacency matrix, else Control, so it is a
# function of the assignment and the adjacency matrix, and each district's probability of each
# condition is the matrix's row mean. Nineteen of the 107 districts in the adjacency matrix could not
# be used (`cantuse`) and are outside the randomization and the matrix; every one of the other 88 is
# analysed. Outcome: the share of the 2015 primary vote for the two candidates the paper codes
# together (Eichelberger and Schin, the candidates whose signs were planted) among all votes cast.
# Covariates: six past-vote shares (the Democratic shares of the 2010, 2006, and 2002 gubernatorial
# and the 2008, 2004, and 2000 presidential races), as in the paper's Model 2.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

original <- "~/git_projects/active_maintenance/green_etal_2016/original"
output_dir <- "studies/green_etal_2016_study_4/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

deposit <- new.env()
load(file.path(original, "Experiment_4_Permutation_Matrix.rdata"), envir = deposit)
load(file.path(original, "Experiment_4_Adjacencies.rdata"), envir = deposit)
load(file.path(original, "Experiment_4_Exclusions.rdata"), envir = deposit)
load(file.path(original, "exp_4.RData"), envir = deposit)

outcomes <- "share"
covariates <- c("GOVP2010", "USPP2008", "GOVP2006", "USPP2004", "GOVP2002", "USPP2000")

dat <-
  as_tibble(deposit$exp_4) |>
  transmute(
    district = NAME10, treatable = 1, share, GOVP2010, USPP2008, GOVP2006, USPP2004, GOVP2002, USPP2000,
    arm = factor(as.character(condition_factor), levels = c("Control", "Treated", "Adjacent")),
    prob_treated = res_prob_treated, prob_adjacent = res_prob_adj, prob_control = res_prob_control, weights
  )

# The restricted randomization as run: columns of the permutation matrix, and the adjacency matrix
# (of the 88 usable districts) that turns an assignment into conditions.
z_matrix <- deposit$restricted_Z_mat
usable <- deposit$PA_41_exclusions$cantuse == 0
adjacency <- deposit$PA_41_adjmat[usable, usable]

# Gates ----
# The condition computed from a column and the adjacency matrix equals the deposit's condition
# matrix in every column, the deposit's probabilities are the matrix's row means, the observed
# assignment is column 5623, and the observed weights are the inverse probability of the observed
# condition.
spill <- adjacency %*% z_matrix
condition_from_z <- ifelse(z_matrix == 1, "treated", ifelse(spill > 0, "adjacent", "control"))
observed_column <- which(apply(z_matrix, 2, \(z) all(z == deposit$exp_4$Z_obs)))
assignment_check <-
  tibble(
    columns = ncol(z_matrix), units = nrow(z_matrix), districts_in_adjacency = nrow(deposit$PA_41_adjmat), unusable_districts = sum(!usable),
    condition_mismatches = sum(condition_from_z != deposit$restricted_condition_mat),
    treated_per_column_min = min(colSums(z_matrix)), treated_per_column_max = max(colSums(z_matrix)),
    max_probability_difference = max(abs(dat$prob_treated - rowMeans(deposit$restricted_condition_mat == "treated")),
      abs(dat$prob_adjacent - rowMeans(deposit$restricted_condition_mat == "adjacent")), abs(dat$prob_control - rowMeans(deposit$restricted_condition_mat == "control"))),
    observed_column = observed_column[1], observed_matches_a_column = length(observed_column) > 0,
    duplicate_columns = sum(duplicated(t(z_matrix))),
    adjacency_symmetric = isSymmetric(unname(adjacency)),
    names_match = all(deposit$exp_4$NAME10 == deposit$PA_41_df$NAME10[usable]),
    min_probability = min(dat$prob_treated, dat$prob_adjacent, dat$prob_control),
    observed_weight_min = min(dat$weights), observed_weight_max = max(dat$weights),
    weight_mismatches = sum(abs(dat$weights - 1 / case_when(dat$arm == "Treated" ~ dat$prob_treated, dat$arm == "Adjacent" ~ dat$prob_adjacent, .default = dat$prob_control)) > 1e-8)
  )
stopifnot(assignment_check$condition_mismatches == 0, assignment_check$weight_mismatches == 0, assignment_check$observed_column == 5623, assignment_check$names_match)
