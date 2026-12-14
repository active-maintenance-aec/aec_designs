# Peyton, Huber, and Coppock (2022): the 69 paired pre-COVID and COVID-era summary effects, one row per effect ----
# Reads the maintained reproduction's phc_summary_clean.csv: for each of 69 effects, a pre-COVID summary (the original
# study, pooled with pre-pandemic replications where the paper has them) and a COVID-era summary (the Lucid YCLS weeks
# that carried the experiment), each an inverse-variance fixed-effect pool of per-survey estimates. The non-conjoint
# effects are on Glass's delta scale; the 41 conjoint effects are AMCEs (probability points) from one regression per sample
# (Hainmueller and Hopkins's original, Lucid week 8). Panel follows the paper's Figures 2 and 3. A cluster is a set of
# effects that share respondents within a sample: a study group for the non-conjoint panel, the whole conjoint for the
# conjoint panel, whose nine attributes are kept as `attribute` (a level's AMCE shares its attribute's baseline).
# Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/peyton_huber_coppock_2022/maintained/output"
output_dir <- "studies/peyton_huber_coppock_2022_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

conjoint_attributes <- list(
  gender = "Male",
  education = c("4th grade", "8th grade", "High school", "Two-year college", "College degree", "Graduate degree"),
  language = c("Broken English", "Tried English but unable", "Used interpreter"),
  country = c("France", "Mexico", "Philippines", "Poland", "India", "China", "Sudan", "Somalia", "Iraq"),
  profession = c("Waiter", "Child care provider", "Gardener", "Financial analyst", "Construction worker", "Teacher", "Computer programmer", "Nurse", "Research scientist", "Doctor"),
  experience = c("1-2 years", "3-5 years", "5+ years"),
  employment = c("Interviews with employer", "Will look for work", "No plans to look for work"),
  reason = c("Seek better job", "Escape persecution"),
  trips = c("Once as tourist", "Many times as tourist", "Six months with family", "Once w/o authorization"))
attribute_key <- enframe(conjoint_attributes, name = "attribute", value = "effect") |> unnest(effect)

summaries <- read_csv(file.path(repro, "phc_summary_clean.csv"), show_col_types = FALSE)
pairs <-
  summaries |>
  mutate(sample = if_else(study == "Pre-COVID summary", "pre", "ycls")) |>
  select(effect = study_group_detail, study_group, sample, estimate, std.error) |>
  pivot_wider(names_from = sample, values_from = c(estimate, std.error), names_glue = "{.value}_{sample}") |>
  rename(se_pre = std.error_pre, se_ycls = std.error_ycls) |>
  mutate(panel = if_else(study_group == "Hainmueller & Hopkins (2015)", "conjoint", "nonconjoint")) |>
  left_join(attribute_key, by = "effect") |>
  mutate(cluster = study_group) |>
  relocate(panel, cluster, study_group, attribute, effect)
stopifnot(
  nrow(pairs) == 69, n_distinct(pairs$effect) == 69, sum(pairs$panel == "conjoint") == 41,
  !anyNA(select(pairs, -attribute)), all(!is.na(pairs$attribute[pairs$panel == "conjoint"])),
  nrow(attribute_key) == 41)
write_csv(pairs, file.path(output_dir, "pairs.csv"))

print(pairs |> summarize(pairs = n(), clusters = n_distinct(cluster), median_se_pre = median(se_pre), median_se_ycls = median(se_ycls), sd_pre = sd(estimate_pre), sd_ycls = sd(estimate_ycls), .by = panel))
print(pairs |> count(panel, cluster, name = "effects"), n = 20)
