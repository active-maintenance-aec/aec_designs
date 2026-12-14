# Coppock, Leeper, and Mullinix (2018): how correlated are the sampling errors of one study's subgroup CATEs? ----
# Within a study and sample, two subgroups from different covariates (women and Democrats, say) share respondents, so their
# CATE estimates have correlated errors; subgroups of one covariate are disjoint, and the two samples are independent. For
# two difference-in-means estimates with equal outcome variances, the error correlation is approximately the overlap
# |A and B| / sqrt(|A| |B|). This script computes that overlap for every such pair of subgroups in the microdata (rows with
# an outcome and an assignment; the arm filters some studies apply before estimating are not applied, and weights and
# covariate adjustment are ignored), and summarizes it as the value for meta_design.R's error_cor. Run from the
# repository root.

library(tidyverse)

archive <- "~/git_projects/active_maintenance/coppock_leeper_mullinix_2018/original/replication_archive"
output_dir <- "studies/coppock_leeper_mullinix_2018_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)

files <- tibble(study = unique(pairs$study)) |> mutate(file = if_else(study == "expert_economists", "expert_economists_stacked_long.rds", str_c(study, "_stacked.rds")))

overlap <-
  pmap(files, \(study, file) {
    covariates <- recode(unique(pairs$covariate[pairs$study == study]), age = "age_3", educ = "educ_3", ideo = "ideo_3", pid = "pid_3")
    d <- read_rds(file.path(archive, file)) |> filter(!is.na(Y_s), !is.na(Z))
    indicators <-
      d |>
      select(sample, all_of(covariates)) |>
      mutate(row = row_number(), across(all_of(covariates), as.character)) |>
      pivot_longer(all_of(covariates), names_to = "covariate", values_to = "value") |>
      filter(!is.na(value)) |>
      mutate(group = str_c(covariate, "_", value))
    indicators |>
      inner_join(indicators, by = c("sample", "row"), suffix = c("_a", "_b"), relationship = "many-to-many") |>
      filter(covariate_a < covariate_b) |>
      count(sample, group_a, group_b, name = "n_both") |>
      left_join(count(indicators, sample, group, name = "n_a"), by = c("sample", "group_a" = "group")) |>
      left_join(count(indicators, sample, group, name = "n_b"), by = c("sample", "group_b" = "group")) |>
      mutate(study = study, overlap = n_both / sqrt(n_a * n_b))
  }) |>
  list_rbind()
write_csv(overlap, file.path(output_dir, "error_overlap.csv"))

summary_overlap <- overlap |> summarize(subgroup_pairs = n(), mean_overlap = mean(overlap), median_overlap = median(overlap), q90 = quantile(overlap, 0.9), .by = sample)
write_csv(summary_overlap, file.path(output_dir, "error_overlap_summary.csv"))
print(summary_overlap)
print(overlap |> summarize(mean_overlap = mean(overlap), .by = c(study, sample)) |> arrange(mean_overlap), n = 60)
