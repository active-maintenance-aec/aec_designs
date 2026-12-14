# Coppock, Hill, and Vavreck (2020), Study 1: the normal approximation for the vote-choice cell ----
# Run from the repository root after vote_choice_check.R. Adapted from templates/normal_check.R. The meta design draws
# each vote-choice estimate from a normal distribution at its published SE, jointly with the other estimate of its
# week (shared_control_cov.R), though the paper's DerSimonian-Laird model treats them as independent. Every general-election week fielded two advertisements against one
# placebo group, so each week's two estimates share a control group. In 6 of the 17 weeks both target one
# candidate's vote item (two advertisements on one item move it in turn); in 11, one targets Trump and one Clinton,
# two items no respondent can both choose. This script refits a week's two published
# regressions (weighted lm_robust, HC2, three covariates) after re-randomizing the labels as assigned (complete
# random assignment with the week's realized arm sizes), in the three weeks whose mean SE sits at the 25th, 50th,
# and 75th percentile of the 17. Two models: the sharp null (every respondent keeps the observed vote under every
# arm) and an average effect of 0.02 on the target item in the advertisement's intended direction, drawn on the
# outcome's support: in the advertisement's own arm, a share of the respondents who could move do (0 to 1 for a
# promotional advertisement, 1 to 0 for an attack), chosen once and held fixed across simulations. The non-target
# item is left as observed, which no estimate reads. 500 simulations per week and model. Reports per estimate the SD
# of the re-randomized estimates over the published SE, the mean HC2 SE over the published SE, the tail rate at
# 1.96 published SEs, and per week the correlation of the two estimates, against the meta design's analytic value. Writes
# output/normal_check_vote_choice.csv and output/normal_check_vote_choice_corr.csv.

suppressMessages({
  library(tidyverse)
  library(estimatr)
})

maintained_dir <- "~/git_projects/active_maintenance/coppock_hill_vavreck_2020"
output_dir <- "studies/coppock_hill_vavreck_2020_study_1/output"
sims <- if (identical(Sys.getenv("NORMAL_CHECK_SMOKE"), "1")) 5 else 500
effect <- 0.02
set.seed(343)

exps_raw <- read_rds(path.expand(file.path(maintained_dir, "original", "exps.rds")))
ad_df <- read_csv(path.expand(file.path(maintained_dir, "original", "ad_df.csv")), show_col_types = FALSE)
published <-
  read_csv(file.path(output_dir, "vote_choice_real_data_check.csv"), show_col_types = FALSE) |>
  mutate(date = as.Date(str_sub(inquiry, 1, 10)), ad_id = as.numeric(str_extract(inquiry, "[0-9]+$")))

# The three typical weeks, by mean published SE ----
week_se <- published |> summarize(mean_se = mean(published_se), .by = date) |> arrange(mean_se)
weeks <- week_se$date[round(quantile(seq_len(nrow(week_se)), c(0.25, 0.5, 0.75)))]

# The week's two experiments: advertisement, target item, sign ----
week_experiments <- function(week) {
  published |>
    filter(date == week) |>
    left_join(ad_df |> select(ad_id, ad_valence), by = "ad_id") |>
    mutate(sign = if_else(str_starts(ad_valence, "Anti"), -1, 1))
}

# One fit per experiment: the target item on the week's arms, the target advertisement's coefficient, signed ----
fit_week <- function(d, experiments) {
  pmap(experiments, \(outcome, ad_id, sign, inquiry, ...) {
    fit <- lm_robust(as.formula(str_c(outcome, " ~ ad_id_fac + pid_7_pre + ideo5_pre + female_pre")), weights = weights, data = filter(d, !is.na(.data[[outcome]])))
    term <- str_c("ad_id_fac", ad_id)
    tibble(inquiry = inquiry, estimate = sign * fit$coefficients[[term]], std.error = fit$std.error[[term]])
  }) |>
    list_rbind()
}

run_week <- function(week) {
  d <- exps_raw |> filter(date == week) |> mutate(ad_id_fac = droplevels(ad_id_fac))
  experiments <- week_experiments(week)
  real <- fit_week(d, experiments)
  stopifnot(max(abs(real$estimate - experiments$published_estimate)) < 1e-10, max(abs(real$std.error - experiments$published_se)) < 1e-10)

  # The effect schedule: Y(own arm) for each experiment's target item, on the support ----
  d_effect <- d
  truth_effect <- set_names(numeric(nrow(experiments)), experiments$inquiry)
  for (j in seq_len(nrow(experiments))) {
    outcome <- experiments$outcome[[j]]
    y <- d[[outcome]]
    movable <- if (experiments$sign[[j]] == 1) which(y == 0) else which(y == 1)
    moved <- movable[runif(length(movable)) < effect * sum(!is.na(y)) / length(movable)]
    y_treated <- y
    y_treated[moved] <- 1 - y[moved]
    d_effect[[experiments$inquiry[[j]]]] <- y_treated
    truth_effect[[j]] <- experiments$sign[[j]] * weighted.mean(y_treated - y, d$weights, na.rm = TRUE)
  }

  map(c("Sharp null", "Average effect 0.02"), \(model) {
    map(seq_len(sims), \(i) {
      d_sim <- d |> mutate(ad_id_fac = sample(ad_id_fac))
      if (model != "Sharp null") {
        for (j in seq_len(nrow(experiments))) {
          outcome <- experiments$outcome[[j]]
          in_arm <- d_sim$ad_id_fac == as.character(experiments$ad_id[[j]])
          d_sim[[outcome]] <- if_else(in_arm, d_effect[[experiments$inquiry[[j]]]], d_sim[[outcome]])
        }
      }
      fit_week(d_sim, experiments) |> mutate(sim = i)
    }) |>
      list_rbind() |>
      mutate(model = model, truth = if_else(model == "Sharp null", 0, unname(truth_effect[inquiry])))
  }) |>
    list_rbind() |>
    left_join(experiments |> select(inquiry, published_se), by = "inquiry") |>
    mutate(week = week)
}

draws <- map(weeks, run_week) |> list_rbind()

# Per estimate. Gate: sd_ratio near 1 and the tail rate near 0.05 under both models ----
normal_check_vote_choice <-
  draws |>
  summarize(
    mean_error = mean(estimate - truth), sd_estimate = sd(estimate), mean_se_estimate = mean(std.error),
    ks_p = suppressWarnings(ks.test(estimate, "pnorm", mean(estimate), sd(estimate))$p.value),
    tail_two_sided = mean(abs(estimate - truth) > 1.96 * first(published_se)),
    published_se = first(published_se), sims = n(),
    .by = c(week, inquiry, model)
  ) |>
  mutate(sd_ratio = sd_estimate / published_se, se_ratio = mean_se_estimate / published_se)
write_csv(normal_check_vote_choice, file.path(output_dir, "normal_check_vote_choice.csv"))
print(normal_check_vote_choice, width = Inf)

# Per week: the correlation of the two signed estimates ----
normal_check_vote_choice_corr <-
  draws |>
  mutate(slot = str_c("e", dense_rank(inquiry)), .by = week) |>
  select(week, model, sim, slot, estimate) |>
  pivot_wider(names_from = slot, values_from = estimate) |>
  summarize(simulated_corr = cor(e1, e2), sims = n(), .by = c(week, model))
write_csv(normal_check_vote_choice_corr, file.path(output_dir, "normal_check_vote_choice_corr.csv"))
print(normal_check_vote_choice_corr)

# Every week under the sharp null: the correlation of its two estimates, and what it does to the pooled SE ----
# 200 relabellings per week (SEs not computed). se_ratio is the SE of the equal-weighted sum of the 34 estimates
# with these correlations over its SE when they are 0: below 1, the paper's independent DL overstates its noise.
week_corr <-
  unique(published$date) |>
  map(\(week) {
    d <- exps_raw |> filter(date == week) |> mutate(ad_id_fac = droplevels(ad_id_fac))
    experiments <- week_experiments(week)
    estimates <-
      map(seq_len(if (sims == 5) 5 else 200), \(i) {
        d_sim <- d |> mutate(ad_id_fac = sample(ad_id_fac))
        map_dbl(seq_len(nrow(experiments)), \(j) {
          fit <- lm_robust(as.formula(str_c(experiments$outcome[[j]], " ~ ad_id_fac + pid_7_pre + ideo5_pre + female_pre")), weights = weights, data = d_sim, se_type = "none")
          experiments$sign[[j]] * fit$coefficients[[str_c("ad_id_fac", experiments$ad_id[[j]])]]
        })
      })
    estimates <- matrix(unlist(estimates), ncol = 2, byrow = TRUE)
    tibble(
      week = week, same_item = n_distinct(experiments$outcome) == 1, same_sign = n_distinct(experiments$sign) == 1,
      simulated_corr = cor(estimates[, 1], estimates[, 2]), se_1 = experiments$published_se[[1]], se_2 = experiments$published_se[[2]]
    )
  }) |>
  list_rbind()
normal_check_vote_choice_weeks <-
  week_corr |>
  mutate(pair = case_when(same_item & same_sign ~ "Same item, same direction", same_item ~ "Same item, opposite directions", same_sign ~ "Trump and Clinton items, same direction", .default = "Trump and Clinton items, opposite directions"))
write_csv(normal_check_vote_choice_weeks, file.path(output_dir, "normal_check_vote_choice_weeks.csv"))
print(normal_check_vote_choice_weeks |> summarize(weeks = n(), mean_corr = mean(simulated_corr), .by = pair))
print(normal_check_vote_choice_weeks |> summarize(se_ratio = sqrt(sum(se_1^2 + se_2^2 + 2 * simulated_corr * se_1 * se_2) / sum(se_1^2 + se_2^2))))
