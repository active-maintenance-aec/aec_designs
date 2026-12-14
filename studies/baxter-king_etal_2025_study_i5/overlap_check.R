# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-5: overlap with the other wave 8 experiments ----
# I-3, I-4, and I-5 are fielded in one wave with one randomization (`bivalent_assignment`). This script
# tabulates, for the respondents of I-5, how many are also in I-3 and I-4, and whether the arm (`bivalent_assignment`, which every file carries) agrees across
# the files for every respondent who is in more than one. Run from the repository root after diagnose.R;
# writes output/overlap_check.csv.

library(tidyverse)

deposit <- path.expand("~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds")
read_experiment <- \(name) read_rds(file.path(deposit, str_c("data_", name, ".rds"))) |> select(respondent_id, bivalent_assignment)

this_experiment <- read_experiment("w8_child_vaccine")
all_wave <- read_experiment("w8_bivalent_all")
others <- list(`I-3` = read_experiment("w8_adult_booster"), `I-4` = read_experiment("w8_child_booster"), `wave 8, all respondents` = all_wave)

overlap_check <-
  imap(others, \(other_data, other_name) {
    both <- inner_join(this_experiment, other_data, by = "respondent_id", suffix = c("_this", "_other"))
    tibble(
      other = other_name, n_this = nrow(this_experiment), n_other = nrow(other_data), n_shared = nrow(both), share_of_this = nrow(both) / nrow(this_experiment),
      share_of_other = nrow(both) / nrow(other_data),
      arms_agree = mean(both$bivalent_assignment_this == both$bivalent_assignment_other, na.rm = TRUE)
    )
  }) |>
  list_rbind()
# The three experiments' union, the sum of their rows, and the assigned respondents not in this experiment's file.
union_n <- n_distinct(c(this_experiment$respondent_id, others[["I-3"]]$respondent_id, others[["I-4"]]$respondent_id))
assigned_not_here <- all_wave |> filter(!is.na(bivalent_assignment), !respondent_id %in% this_experiment$respondent_id) |> nrow()
overlap_check <- mutate(overlap_check, union_of_three = union_n, rows_of_three = nrow(this_experiment) + nrow(others[["I-3"]]) + nrow(others[["I-4"]]), assigned_not_in_this = assigned_not_here)
write_csv(overlap_check, "studies/baxter-king_etal_2025_study_i5/output/overlap_check.csv")
print(overlap_check, width = Inf)
