# Offer-Westort, Coppock, and Green (2021), Study 2: respondents on the arms the sampler abandons ----
# Run from the repository root, after drift_diagnose.R. With no switch (changepoint 1) and 2,657
# respondents under the control-augmented sampler, records for each simulated run and party how
# many respondents in the second half of the batches received the accuracy encouragement, the
# second-half test of its (zero) effect, how many respondents received the lottery over all
# batches, and the lottery's estimate over all batches. Writes output/drift_counts.csv, one row
# per run and party. OWG2_COUNT_RUNS sets the number of runs per advantage.

source("studies/offer-westort_coppock_green_2021_study_2/data.R")

library(future)
library(furrr)
plan(multisession, workers = 4)

source("studies/offer-westort_coppock_green_2021_study_2/drift_design.R")

runs <- as.numeric(Sys.getenv("OWG2_COUNT_RUNS", "1000"))

# One run: the counts and the two estimates, by party ----
count_run <- function(design, run) {
  data <- draw_data(design)
  map(c("democrat", "republican"), \(party) {
    rows <- filter(data, pid == party)
    second_half <- filter(rows, batch > max(batch) / 2)
    half_fit <- encouragement_effects(data, party, c("lottery", "accuracy"), second_half = TRUE)
    all_fit <- encouragement_effects(data, party, c("lottery", "accuracy"), second_half = FALSE)
    tibble(
      run, party,
      n_accuracy_second_half = sum(second_half$Z == "accuracy"),
      accuracy_second_half_estimate = half_fit$estimate[2],
      accuracy_second_half_p = half_fit$p.value[2],
      accuracy_second_half_df = half_fit$df[2],
      n_lottery_all = sum(rows$Z == "lottery"),
      lottery_all_estimate = all_fit$estimate[1]
    )
  }) |>
    list_rbind()
}

drift_counts <-
  map(c(0.05, 0.1), \(advantage) {
    design <- redesign(drift, effect = advantage, changepoint = 1, n = 2657, adaptive = TRUE)
    future_map(seq_len(runs), \(run) count_run(design, run), .options = furrr_options(seed = 343)) |>
      list_rbind() |>
      mutate(effect = advantage, .before = 1)
  }) |>
  list_rbind()
write_csv(drift_counts, file.path(output_dir, "drift_counts.csv"))

# Rejection of the zero effect by the number of respondents on the arm ----
drift_counts |>
  filter(!is.na(accuracy_second_half_estimate)) |>
  mutate(one_or_two = n_accuracy_second_half <= 2) |>
  summarize(runs = n(), reject = mean(accuracy_second_half_p <= 0.05), median_df = median(accuracy_second_half_df), .by = c(effect, one_or_two)) |>
  print()
