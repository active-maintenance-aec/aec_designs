# Coppock, Leeper, and Mullinix (2018), 27 experiments each run twice: the paired CATEs, one row per study and subgroup ----
# Reads the maintained reproduction's cate_scatter.csv (each row is one study's CATE in one respondent subgroup, estimated
# in the original national sample and in the MTurk replication, with their SEs) and keeps what the paired meta-analysis
# design needs. The 16 subgroups partition each study's respondents six ways (age, education, gender, ideology, party,
# race), so a study's 16 CATEs in one sample share respondents; the two samples share none. Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/coppock_leeper_mullinix_2018/maintained/output"
output_dir <- "studies/coppock_leeper_mullinix_2018_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

pairs <-
  read_csv(file.path(repro, "cate_scatter.csv"), show_col_types = FALSE) |>
  transmute(study, study_label, covariate, group_raw = group, group = group_label, estimate_mt, se_mt = std.error_mt, estimate_original, se_original = std.error_original)
stopifnot(!anyNA(pairs), nrow(pairs) == 393, n_distinct(pairs$study) == 27, n_distinct(pairs$group) == 16)
write_csv(pairs, file.path(output_dir, "pairs.csv"))

print(pairs |> summarize(pairs = n(), studies = n_distinct(study), median_se_mt = median(se_mt), median_se_original = median(se_original), sd_mt = sd(estimate_mt), sd_original = sd(estimate_original)))
print(pairs |> count(study, name = "subgroups") |> count(subgroups, name = "studies"))
