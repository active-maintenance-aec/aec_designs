# Coppock (2019), fifteen experiments replicated on Mechanical Turk: the 40 paired standardized effects, one row per effect ----
# Reads the maintained reproduction's analysis_results.rds (one row per study, sample, outcome, and coefficient: the
# published per-sample regressions of each standardized outcome on its treatment, weighted where the sample carries
# weights, HC2 SEs). The twelve "studies" are the deposit's groups: Hiscox's free-trade experiment is Studies 10 and 11,
# Levendusky and Malhotra's is 12 and 13, Hopkins and Mummolo's is 14 and 15, so fifteen replications make twelve
# original-MTurk study pairs. A pair is one coefficient estimated in the original sample and in its MTurk replication.
# Ten of the forty also have a TESS/GfK version, kept for the real-data check. Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/coppock_2019a/maintained/output"
output_dir <- "studies/coppock_2019a_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

results <- read_rds(file.path(repro, "analysis_results.rds"))
pairs <-
  results |>
  transmute(study, dv, term, sample, est, se, p) |>
  pivot_wider(names_from = sample, values_from = c(est, se, p), names_glue = "{.value}_{sample}") |>
  transmute(study, pair = str_c(dv, ":", term), dv, term,
    estimate_mt = est_mt, se_mt, p_mt, estimate_orig = est_original, se_orig = se_original, p_orig = p_original,
    estimate_gfk = est_gfk, se_gfk, p_gfk)
stopifnot(nrow(pairs) == 40, n_distinct(pairs$study) == 12, !anyNA(select(pairs, study:p_orig)), sum(!is.na(pairs$estimate_gfk)) == 10)
write_csv(pairs, file.path(output_dir, "pairs.csv"))

print(pairs |> summarize(pairs = n(), studies = n_distinct(study), median_se_mt = median(se_mt), median_se_orig = median(se_orig), sd_mt = sd(estimate_mt), sd_orig = sd(estimate_orig)))
print(pairs |> count(study, name = "effects") |> arrange(effects), n = 12)
