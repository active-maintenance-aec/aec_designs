# Green et al. (2016), Experiment 1: the design with the randomization tests as the primary tests ----
# The design of design.R (sourced into this scope) with the randomization tests of ri_test.R added as
# the declared primary tests (decided by Alex, 2026-12-14, because the published HC2 tests fail size
# under the sharp null). One handler runs one loop over 1000 random columns of the permutation matrix
# and returns three rows: "RI, IPW covariates" for each condition term (estimate is the IPW covariates
# coefficient; the HC2 standard error stays in the "IPW covariates" rows) and "RI F test" for the
# paper's joint test, on an `any_effect` inquiry, the mean absolute unit effect, which is zero exactly
# under the sharp null. The four HC2 estimators of design.R stay as the published comparison. The
# handler carries its objects in a closure, so multisession workers need nothing from the global environment.

source("studies/green_etal_2016_study_1/design.R", local = TRUE)
source("studies/green_etal_2016_study_1/ri_test.R", local = TRUE)

ri_handler <- local({
  z_matrix <- z_matrix
  adjacency <- adjacency
  ri_terms_test <- ri_terms_test
  function(data) {
    test <- ri_terms_test(data, z_matrix, adjacency, sample.int(ncol(z_matrix), 1000))
    data.frame(
      estimator = c("RI, IPW covariates", "RI, IPW covariates", "RI F test"),
      term = c("armTreated", "armAdjacent", "joint"),
      estimate = c(test[["b_treated"]], test[["b_adjacent"]], NA),
      std.error = NA_real_,
      p.value = c(test[["p_treated"]], test[["p_adjacent"]], test[["p_value"]])
    )
  }
})

design <-
  design +
  declare_inquiry(any_effect = mean(c(abs(share_arm_Treated - share_arm_Control)[treatable == 1], abs(share_arm_Adjacent - share_arm_Control)[treatable == 1]))) +
  declare_estimator(handler = ri_handler, inquiry = c("ATE_direct", "ATE_spillover", "any_effect"), label = "RI")
