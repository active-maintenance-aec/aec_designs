# Aggarwal et al. (2023), Study 1: the design, declared on counts ----
# Model: every voter in the analysis set is a cell of the counts (stratum by subgroup columns) with a pair of potential
# outcomes (Y0, Y1) on 2020 turnout. Y0 is the observed outcome. The effect in each Trump support bucket is
# ate + dic * c, with c = -1/2, -1/6, 1/6, 1/2 from the 30 to 40 bucket to the 60 to 70 bucket, so the 60 to 70 CATE minus
# the 30 to 40 CATE is dic and the average over buckets is about ate. Effects stay on the binary support: in a bucket
# with effect t > 0, each voter with Y0 = 0 has Y1 = 1 with probability t N / N0 (N0 of the bucket's N have Y0 = 0); a
# negative t flips Y0 = 1 voters the other way. `bucket_effects` replaces the formula with one effect per bucket (the
# ex post model). Stage 5 parameters: `n_scale` multiplies every cell's count (rounded), and `holdout`, when not NA,
# replaces the stratum shares with one control probability for everyone. Inquiries: the ATE, and the difference in CATEs, 60 to 70 minus 30 to 40.
# Data strategy: simple assignment within each of the 18 strata at its realized treated share (see data.R), drawn as
# binomial counts per cell. Answer strategy: the paper's IPW regression and HC2 SE on counts (counts_estimator.R), its
# equivalence test of the ATE against plus or minus one third of a point (two one-sided tests at 0.05, so the interval is
# the 90 percent one), an unweighted difference in means that ignores the unequal probabilities, and the IPW difference
# in CATEs (the paper's saturated condition by bucket regression, which equals the difference of the two bucket fits).

library(tidyverse)
library(DeclareDesign)

counts <- read_csv("studies/aggarwal_etal_2023_study_1/output/counts.csv", show_col_types = FALSE)
equivalence_bound <- 1 / 300
buckets <- c("30 to 40", "40 to 50", "50 to 60", "60 to 70")
ate <- 0
dic <- 0
bucket_effects <- NULL
holdout <- NA
n_scale <- 1

# The handlers carry the counts and the estimator in closures, so multisession workers need nothing from the global
# environment (see traps). ----
model_handler <- local({
  population <-
    counts |>
    summarize(n = sum(n), .by = c(strata, gender, race, agecat, close_margins_2016, tss_bucket, party, voted_in_2020)) |>
    rename(y0 = voted_in_2020)
  shares <- counts |> summarize(p = sum(n[condition == "treat"]) / sum(n), .by = strata)
  population <- population |> left_join(shares, by = "strata")
  buckets <- buckets
  function(ate, dic, bucket_effects, holdout, n_scale) {
    effects <- if (is.null(bucket_effects)) ate + dic * c(-1 / 2, -1 / 6, 1 / 6, 1 / 2) else bucket_effects
    effects <- tibble(tss_bucket = buckets, effect = effects)
    flipped <-
      population |>
      left_join(effects, by = "tss_bucket") |>
      mutate(movable = if_else(effect > 0, 1 - y0, y0), rate = abs(effect) * sum(n) / sum(n * movable), .by = tss_bucket) |>
      mutate(n_flip = rbinom(n(), n, movable * pmin(rate, 1)))
    bind_rows(
      flipped |> transmute(strata, gender, race, agecat, close_margins_2016, tss_bucket, party, p, y0, y1 = y0, n = n - n_flip),
      flipped |> transmute(strata, gender, race, agecat, close_margins_2016, tss_bucket, party, p, y0, y1 = 1 - y0, n = n_flip)) |>
      filter(n > 0) |>
      mutate(n = round(n * n_scale), p = if (is.na(holdout)) p else 1 - holdout)
  }
})

assignment_handler <- function(data) {
  data |> mutate(n_treat = rbinom(n(), n, p))
}

measurement_handler <- function(data) {
  bind_rows(
    data |> transmute(strata, gender, race, agecat, close_margins_2016, tss_bucket, party, condition = "treat", voted_in_2020 = y1, n = n_treat),
    data |> transmute(strata, gender, race, agecat, close_margins_2016, tss_bucket, party, condition = "control", voted_in_2020 = y0, n = n - n_treat)) |>
    dplyr::summarize(n = sum(n), .by = c(strata, gender, race, agecat, close_margins_2016, tss_bucket, party, condition, voted_in_2020))
}

inquiry_handler <- function(data) {
  cate <- \(b) with(data[data$tss_bucket == b, ], sum(n * (y1 - y0)) / sum(n))
  tibble(inquiry = c("ATE", "DIC"), estimand = c(sum(data$n * (data$y1 - data$y0)) / sum(data$n), cate("60 to 70") - cate("30 to 40")))
}

estimator_handler <- local({
  source("studies/aggarwal_etal_2023_study_1/counts_estimator.R", local = TRUE)
  equivalence_bound <- equivalence_bound
  function(data) {
    cells <- add_ipw(data)
    ipw <- ipw_estimate(cells)
    lower <- pt((ipw$estimate + equivalence_bound) / ipw$std.error, ipw$df, lower.tail = FALSE)
    upper <- pt((ipw$estimate - equivalence_bound) / ipw$std.error, ipw$df)
    tost <- ipw |> mutate(p.value = pmax(lower, upper), conf.low = estimate - qt(0.95, df) * std.error, conf.high = estimate + qt(0.95, df) * std.error)
    dim <- ipw_estimate(cells |> mutate(w = 1))
    high <- ipw_estimate(cells[cells$tss_bucket == "60 to 70", ])
    low <- ipw_estimate(cells[cells$tss_bucket == "30 to 40", ])
    dic_estimate <- high$estimate - low$estimate
    dic_se <- sqrt(high$std.error^2 + low$std.error^2)
    dic_df <- high$df + low$df - 2
    dic <- tibble(estimate = dic_estimate, std.error = dic_se, df = dic_df, p.value = 2 * pt(-abs(dic_estimate / dic_se), dic_df), conf.low = dic_estimate - qt(0.975, dic_df) * dic_se, conf.high = dic_estimate + qt(0.975, dic_df) * dic_se)
    bind_rows(IPW = ipw, `Equivalence test` = tost, `Unweighted DIM` = dim, `IPW DIC` = dic, .id = "estimator") |>
      mutate(inquiry = if_else(estimator == "IPW DIC", "DIC", "ATE"), term = "conditiontreat")
  }
})

design <-
  declare_model(handler = model_handler, ate = ate, dic = dic, bucket_effects = bucket_effects, holdout = holdout, n_scale = n_scale) +
  declare_inquiry(handler = inquiry_handler) +
  declare_assignment(handler = assignment_handler) +
  declare_measurement(handler = measurement_handler) +
  declare_estimator(handler = estimator_handler)
