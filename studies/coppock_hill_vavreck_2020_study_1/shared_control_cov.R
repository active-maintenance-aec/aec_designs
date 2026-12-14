# Coppock, Hill, and Vavreck (2020), Study 1: the covariance of estimates that share a placebo group ----
# Run from the repository root after diagnose.R and vote_choice_check.R. Each week's two or three advertisements are
# compared with one placebo group, so the week's estimates are correlated, though the paper's DerSimonian-Laird model
# treats them as independent. The sign of the correlation depends on the pair: two estimates on one item in one
# direction share the placebo mean with the same sign (positive), on one item in opposite directions with opposite
# signs (negative), and on two items through the items' correlation within the placebo group (Trump against Clinton
# favorability or vote: negative before the attack signs). This script computes, for each week of each cell, the
# covariance matrix of its signed estimates as the cross-fit analogue of the published HC2 variance: each estimate is
# the published weighted lm_robust fit, its influence on each respondent is the term's row of (X'WX)^-1 x_i w_i e_i
# with the HC2 leverage correction 1 / sqrt(1 - h_i), and the covariance of two estimates is the sum over respondents
# in both fits of the product of their influences. The diagonal is the published HC2 variance, which is the gate (to
# 1e-10). Writes output/shared_control_cov.rds (one row per cell by week: inquiries, matrix) and
# output/shared_control_corr.csv (one row per pair).

library(tidyverse)

maintained_dir <- "~/git_projects/active_maintenance/coppock_hill_vavreck_2020"
output_dir <- "studies/coppock_hill_vavreck_2020_study_1/output"

exps_raw <- read_rds(path.expand(file.path(maintained_dir, "original", "exps.rds"))) |> mutate(row_id = row_number())
ad_df <- read_csv(path.expand(file.path(maintained_dir, "original", "ad_df.csv")), show_col_types = FALSE)

# The experiments of each cell, in the order of its real-data check ----
favorability_columns <- c(Trump = "favorDT_rev", Clinton = "favorHC_rev", Sanders = "favorBS_rev", Kasich = "favorJK_rev", Cruz = "favorTC_rev")
vote_columns <- c(Trump = "general_vote_DT", Clinton = "general_vote_HC")
cell_experiments <- function(check_file, columns) {
  read_csv(file.path(output_dir, check_file), show_col_types = FALSE) |>
    transmute(inquiry, published_se, date = ymd(str_sub(inquiry, 1, 10)), ad_id = as.numeric(str_extract(inquiry, "[0-9]+$"))) |>
    left_join(ad_df |> select(ad_id, ad_valence), by = "ad_id") |>
    mutate(
      outcome = columns[str_extract(ad_valence, "[A-Za-z]+$")],
      sign = if_else(str_starts(ad_valence, "Anti"), -1, 1)
    )
}
experiments <- bind_rows(
  favorability = cell_experiments("real_data_check.csv", favorability_columns),
  vote_choice = cell_experiments("vote_choice_real_data_check.csv", vote_columns),
  .id = "cell"
)
stopifnot(!anyNA(experiments$outcome), count(experiments, cell)$n == c(59, 34))

# One experiment's HC2 influence on each respondent of its fit, signed ----
influence_hc2 <- function(week_data, outcome, ad_id, sign) {
  d <- week_data |> filter(!is.na(.data[[outcome]]), !is.na(ad_id_fac)) |> mutate(ad_id_fac = droplevels(ad_id_fac))
  x <- model.matrix(~ ad_id_fac + pid_7_pre + ideo5_pre + female_pre, data = d)
  w <- d$weights
  xw <- x * sqrt(w)
  bread <- solve(crossprod(xw))
  e <- sqrt(w) * as.numeric(d[[outcome]] - x %*% (bread %*% crossprod(xw, sqrt(w) * d[[outcome]])))
  h <- rowSums((xw %*% bread) * xw)
  term <- match(str_c("ad_id_fac", ad_id), colnames(x))
  tibble(row_id = d$row_id, psi = sign * as.numeric(xw %*% bread[, term]) * e / sqrt(1 - h))
}

# The covariance block of each cell by week ----
blocks <-
  experiments |>
  nest(experiments = -c(cell, date)) |>
  mutate(
    v = map2(date, experiments, \(week, ex) {
      week_data <- filter(exps_raw, date == week)
      psi <-
        pmap(ex, \(inquiry, outcome, ad_id, sign, ...) influence_hc2(week_data, outcome, ad_id, sign) |> mutate(inquiry = inquiry)) |>
        list_rbind() |>
        pivot_wider(names_from = inquiry, values_from = psi, values_fill = 0)
      m <- crossprod(as.matrix(psi[ex$inquiry]))
      dimnames(m) <- list(ex$inquiry, ex$inquiry)
      m
    }),
    inquiries = map(experiments, "inquiry")
  ) |>
  select(cell, date, inquiries, v)

# Gate: the diagonal is the published HC2 SE ----
se_gap <-
  blocks |>
  mutate(gap = map(v, \(m) tibble(inquiry = rownames(m), se = sqrt(diag(m))))) |>
  select(cell, gap) |>
  unnest(gap) |>
  left_join(experiments |> select(cell, inquiry, published_se), by = c("cell", "inquiry")) |>
  mutate(gap = abs(se - published_se))
print(summarize(se_gap, n = n(), max_gap = max(gap), .by = cell))
stopifnot(nrow(se_gap) == 93, max(se_gap$gap) < 1e-10)

# The correlations, one row per pair ----
shared_control_corr <-
  blocks |>
  mutate(pairs = map(v, \(m) {
    r <- cov2cor(m)
    as_tibble(as.table(r), .name_repair = ~ c("inquiry_1", "inquiry_2", "corr")) |>
      filter(as.character(inquiry_1) < as.character(inquiry_2))
  })) |>
  select(cell, date, pairs) |>
  unnest(pairs) |>
  mutate(across(c(inquiry_1, inquiry_2), as.character)) |>
  left_join(experiments |> select(cell, inquiry_1 = inquiry, outcome_1 = outcome, sign_1 = sign), by = c("cell", "inquiry_1")) |>
  left_join(experiments |> select(cell, inquiry_2 = inquiry, outcome_2 = outcome, sign_2 = sign), by = c("cell", "inquiry_2")) |>
  mutate(pair = case_when(
    outcome_1 == outcome_2 & sign_1 == sign_2 ~ "same item, same direction",
    outcome_1 == outcome_2 ~ "same item, opposite directions",
    .default = "different items"
  ))
print(summarize(shared_control_corr, pairs = n(), min = min(corr), mean = mean(corr), max = max(corr), .by = c(cell, pair)))

# The SE of the sum of all estimates, against the independent value ----
print(blocks |> summarize(se_ratio = sqrt(sum(map_dbl(v, sum)) / sum(map_dbl(v, \(m) sum(diag(m))))), .by = cell))

write_rds(blocks, file.path(output_dir, "shared_control_cov.rds"))
write_csv(shared_control_corr, file.path(output_dir, "shared_control_corr.csv"))
