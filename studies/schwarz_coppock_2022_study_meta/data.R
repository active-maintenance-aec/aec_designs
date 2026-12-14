# Schwarz and Coppock (2022), 67 candidate-choice experiments: the published estimates, one row per estimate ----
# Reads the four estimate files in the maintained reproduction's original/ (the deposit as published) and keeps what the
# meta-analysis design needs: the cell, the subgroup, the paper (bib_entry), the experiment (study_id), the estimate and
# its SE. A "cell" is the paper's own cut: all 67 experiments (the average effect of a female candidate, in proportions),
# or the subgroup effects by respondent gender, respondent party, and candidate race. The deposit as published goes to
# estimates_recorded.csv (the reproduction gate reads it). estimates.csv, which the design reads, replaces horiuchi_1
# (recorded as 0, SE 0.0005, read off a figure) with its microdata estimate from horiuchi_microdata.R, run first. Run from
# the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/schwarz_coppock_2022"
output_dir <- "studies/schwarz_coppock_2022_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

read_cell <- function(file, group_col, cell) {
  read_rds(file.path(repro, "original", file)) |>
    ungroup() |>
    mutate(cell = cell, group = if (is.null(group_col)) "All experiments" else as.character(.data[[group_col]]), paper = bib_entry, experiment = study_id) |>
    select(cell, group, paper, experiment, estimate, std.error)
}

estimates <-
  bind_rows(
    read_cell("sate_estimates.rds", NULL, "all"),
    read_cell("resp_gender_cate_estimates.rds", "resp_female", "gender"),
    read_cell("resp_pid_cate_estimates.rds", "resp_pid_3", "party"),
    read_cell("cand_race_cate_estimates.rds", "cand_white", "race"))
stopifnot(!anyNA(estimates))
write_csv(estimates, file.path(output_dir, "estimates_recorded.csv"))

# horiuchi_1 from its microdata (unweighted, like the deposit's other estimates) ----
horiuchi_unweighted <- read_csv(file.path(output_dir, "horiuchi_microdata.csv"), show_col_types = FALSE) |> filter(weights == "Unweighted")
estimates <-
  estimates |>
  mutate(
    estimate = if_else(experiment == "horiuchi_1", horiuchi_unweighted$estimate, estimate),
    std.error = if_else(experiment == "horiuchi_1", horiuchi_unweighted$std.error, std.error))
stopifnot(sum(estimates$experiment == "horiuchi_1") == 1)
write_csv(estimates, file.path(output_dir, "estimates.csv"))

print(estimates |> summarize(estimates = n(), experiments = n_distinct(experiment), papers = n_distinct(paper), median_se = median(std.error), .by = cell))
print(estimates |> summarize(estimates = n(), median_se = median(std.error), cor_estimate_se = cor(estimate, std.error), .by = c(cell, group)))
