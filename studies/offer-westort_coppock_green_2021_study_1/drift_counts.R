# Offer-Westort, Coppock, and Green (2021), Study 1: respondents on the wordings the bandit abandons ----
# Run from the repository root, after drift_diagnose.R. With no switch (changepoint 1) and 1,000
# respondents under Thompson sampling, records for each simulated run and topic how many
# respondents in the second half of the batches saw the late wording (which never leads in this
# cell), the second-half weighted mean of that wording with its standard error and interval, and
# the value the interval should cover. Writes output/drift_counts.csv, one row per run and topic.
# OWG1_COUNT_RUNS sets the number of runs per advantage.

source("studies/offer-westort_coppock_green_2021_study_1/data.R")

library(future)
library(furrr)
plan(multisession, workers = 4)

source("studies/offer-westort_coppock_green_2021_study_1/drift_design.R")

runs <- as.numeric(Sys.getenv("OWG1_COUNT_RUNS", "3000"))

# One run: the count, the estimate, and the estimand, by topic ----
count_run <- function(design, run) {
  data <- draw_data(design)
  map(c("mw", "rtw"), \(topic) {
    late <- drift_arms[[topic]]$late
    second_half <- filter(data, batch > max(batch) / 2)
    fit <- wording_means(data, topic, late, second_half = TRUE)
    tibble(
      run, topic,
      n_late_second_half = sum(second_half[[str_c("Z_", topic)]] == late),
      late_second_half_estimand = mean(second_half[[str_c("Y_", topic, "_Z_", topic, "_", late)]]),
      late_second_half_estimate = fit$estimate,
      late_second_half_se = fit$std.error,
      late_second_half_low = fit$conf.low,
      late_second_half_high = fit$conf.high
    )
  }) |>
    list_rbind()
}

drift_counts <-
  map(c(0.05, 0.1), \(advantage) {
    design <- redesign(drift, effect = advantage, changepoint = 1, n = 1000, adaptive = TRUE)
    future_map(seq_len(runs), \(run) count_run(design, run), .options = furrr_options(seed = 343)) |>
      list_rbind() |>
      mutate(effect = advantage, .before = 1)
  }) |>
  list_rbind()
write_csv(drift_counts, file.path(output_dir, "drift_counts.csv"))

# Coverage by the number of respondents on the wording ----
drift_counts |>
  filter(!is.na(late_second_half_estimate)) |>
  mutate(
    respondents = case_when(n_late_second_half == 1 ~ "1", n_late_second_half <= 5 ~ "2 to 5", n_late_second_half <= 20 ~ "6 to 20", TRUE ~ "over 20"),
    covered = late_second_half_estimand >= late_second_half_low & late_second_half_estimand <= late_second_half_high
  ) |>
  summarize(
    runs = n(),
    undefined_se = mean(is.na(late_second_half_se)),
    zero_se = mean(late_second_half_se == 0, na.rm = TRUE),
    coverage = mean(covered, na.rm = TRUE),
    .by = c(effect, topic, respondents)
  ) |>
  arrange(effect, topic, respondents) |>
  print(n = 40)
