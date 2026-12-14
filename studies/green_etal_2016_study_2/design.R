# Green et al. (2016), Experiment 2: the design as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. The 128 units are election districts; each has a vote share
# under three conditions (Control, Treated, Adjacent), and the 59 districts outside the analysis keep
# their observed share under all three. Inquiries are the average direct effect (Treated against
# Control) and the average spillover effect (Adjacent against Control) over the 69 analysed
# districts. Assignment draws one of the 10,000 columns of the deposit's permutation matrix,
# uniformly, which is the restricted randomization's accepted draws (the observed assignment is
# column 7210); a district's condition is then Treated if it is in the column, else Adjacent if it
# has a treated neighbour in the adjacency matrix, else Control. Every district's weight is the
# inverse of the deposit's probability of its own condition, which is the matrix's row mean and does
# not change with the draw. The published estimators are inverse probability weighted regressions
# with HC2 standard errors on the 69 analysed districts.

model <- "Sharp null"

# Copies in this scope so that multisession workers receive them with the design.
z_matrix <- z_matrix
adjacency <- adjacency

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_direct = mean((share_arm_Treated - share_arm_Control)[in_study == 1]),
    ATE_spillover = mean((share_arm_Adjacent - share_arm_Control)[in_study == 1])
  ) +
  declare_assignment(Z = z_matrix[, sample.int(ncol(z_matrix), 1)]) +
  declare_measurement(
    spillovers = as.numeric(adjacency %*% Z),
    arm = factor(case_when(Z == 1 ~ "Treated", spillovers > 0 ~ "Adjacent", .default = "Control"), levels = c("Control", "Treated", "Adjacent")),
    weights = case_when(arm == "Treated" ~ 1 / prob_treated, arm == "Adjacent" ~ 1 / prob_adjacent, .default = 1 / prob_control)
  ) +
  declare_measurement(share = reveal_outcomes(share ~ arm)) +
  declare_estimator(share ~ arm, .method = lm_robust, weights = weights, se_type = "HC2", subset = in_study == 1,
    term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW") +
  declare_estimator(share ~ arm + registereddems + jenningsvoteshare09 + jenningsvoteshare05, .method = lm_robust, weights = weights, se_type = "HC2", subset = in_study == 1,
    term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW covariates") +
  declare_estimator(share ~ arm, .method = lm_lin, covariates = ~ registereddems + jenningsvoteshare09 + jenningsvoteshare05, weights = weights, se_type = "HC2", subset = in_study == 1,
    term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "IPW Lin") +
  declare_estimator(share ~ arm, .method = lm_robust, se_type = "HC2", subset = in_study == 1,
    term = c("armTreated", "armAdjacent"), inquiry = c("ATE_direct", "ATE_spillover"), label = "Unweighted DIM")
