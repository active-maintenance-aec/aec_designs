# Decide an undocumented assignment procedure from realized arm sizes ----
# Convention (Alex, 2026-12-07), applied only when the paper, preregistration, instrument, and code are all silent:
#   1. every arm's size equals N * prob within rounding, in every block: complete;
#   2. sizes far less dispersed than independent draws give (lower tail of the pooled chi-square below alpha): complete,
#      with post-assignment loss explaining the gap (CHV);
#   3. otherwise simple. A tie goes to simple.
# `counts` has one row per arm (per block, if any) with columns `n` (realized size) and `prob` (designed share),
# and optionally `block`. Arms with prob 0 (not fielded in a block) are dropped.
assignment_procedure <- function(counts, alpha = 0.01) {
  if (!"block" %in% names(counts)) counts <- mutate(counts, block = "all")
  by_block <-
    counts |>
    filter(prob > 0) |>
    mutate(expected = sum(n) * prob / sum(prob), .by = block) |>
    summarise(
      chi2 = sum((n - expected)^2 / expected),
      df = n() - 1,
      exact = all(abs(n - expected) < 1),
      .by = block
    )
  chi2 <- sum(by_block$chi2)
  df <- sum(by_block$df)
  p_lower <- pchisq(chi2, df)
  exact <- all(by_block$exact)
  tibble(
    n_blocks = nrow(by_block),
    chi2 = chi2,
    df = df,
    p_lower = p_lower,
    exact = exact,
    alpha = alpha,
    procedure = case_when(exact ~ "complete", p_lower < alpha ~ "complete", .default = "simple"),
    reason = case_when(
      exact ~ "sizes equal N * prob within rounding",
      p_lower < alpha ~ "sizes less dispersed than independent draws",
      .default = "sizes consistent with independent draws"
    )
  )
}
