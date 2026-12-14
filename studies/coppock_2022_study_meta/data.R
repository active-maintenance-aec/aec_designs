# Coppock (2022), Persuasion in Parallel, chapter 6: the 38 paired immediate and ten-day effects, one row per effect ----
# Reads the maintained reproduction's figure_6.2_persistence_ratio.csv: one row per treatment effect estimated twice on
# the same respondents, immediately after treatment (wave 1) and about ten days later (wave 2), each by the published
# regression of the standardized outcome on treatment and seven-point party ID (weighted where the sample carries weights),
# with 2,000-draw respondent bootstrap SEs for both estimates and for their ratio. A cell is one study's sample: its
# effects share respondents, and often a control group. `prediction` is the book's grouping of studies by whether
# persistence was predicted to be stronger or weaker. The Coppock-Ekins-Kirby climate op-ed's label is NA in the
# maintained output (its recode has no case for Zclimate); it is labelled here. Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/coppock_2022/maintained/output"
output_dir <- "studies/coppock_2022_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

pairs <-
  read_csv(file.path(repro, "figure_6.2_persistence_ratio.csv"), show_col_types = FALSE) |>
  transmute(
    cell = str_c(study_label, ": ", sample_label2), study = study_label, sample = sample_label2,
    effect = replace_na(term_label, "Climate op-ed"), topic, prediction,
    estimate_w1 = estimate_estimate_w1, se_w1 = std.error_estimate_w1,
    estimate_w2 = estimate_estimate_w2, se_w2 = std.error_estimate_w2,
    ratio = estimate_estimate_ratio, se_ratio = std.error_estimate_ratio)
stopifnot(nrow(pairs) == 38, n_distinct(pairs$cell) == 12, !anyNA(select(pairs, -topic)), n_distinct(str_c(pairs$cell, pairs$effect)) == 38)
write_csv(pairs, file.path(output_dir, "pairs.csv"))

print(pairs |> count(prediction, name = "effects") |> left_join(pairs |> distinct(prediction, cell) |> count(prediction, name = "cells"), by = "prediction"))
print(pairs |> summarize(median_se_w1 = median(se_w1), median_abs_w1 = median(abs(estimate_w1)), sd_w1 = sd(estimate_w1), share_ratio_se_over_1 = mean(se_ratio > 1)))
