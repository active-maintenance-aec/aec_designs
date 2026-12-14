# Green et al. (2016), Experiment 3: the design with the paper's randomization inference test ----
# The design of design.R (sourced into this scope) with one more step: the F test of the two
# condition terms against 10,000 re-assignments. The handler carries the permutation matrix, the
# adjacency matrix, and the test in a closure, so multisession workers need nothing from the global
# environment. Its estimate and standard error are NA by construction (it returns only a p-value).

source("studies/green_etal_2016_study_3/design.R", local = TRUE)
source("studies/green_etal_2016_study_3/ri_test.R", local = TRUE)

ri_handler <- local({
  z_matrix <- z_matrix
  adjacency <- adjacency
  ri_f_test <- ri_f_test
  function(data) {
    test <- ri_f_test(data, z_matrix, adjacency, seq_len(ncol(z_matrix)))
    data.frame(estimate = NA_real_, std.error = NA_real_, p.value = test[["p_value"]], term = "arm")
  }
})

design <-
  design +
  declare_inquiry(any_effect = mean(c(abs(share_arm_Treated - share_arm_Control), abs(share_arm_Adjacent - share_arm_Control)))) +
  declare_estimator(handler = label_estimator(ri_handler), inquiry = "any_effect", label = "RI F test")
