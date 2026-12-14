# Aggarwal et al. (2023), Study 1: the analysis set as counts ----
# Acronym's 2020 advertising holdout in five states. The holdout (control) was drawn from 31,146,729 eligible registered
# voters in six fixed-size `ORDER BY RANDOM() LIMIT` draws (Fig. 4; SI section E): 700,000 from everyone, then 564,872
# of 18 to 24 year olds, 454,521 of 25 to 34 year olds, 327,230 of Black voters, 68,842 of Latinx voters, and 448,812
# of women, 2,486,157 in all; everyone else was assigned the full advertising program. The overlapping draws make the
# control probability vary over 18 strata (gender by race by age). The analysis set is the 1,999,282 voters (287,735
# control) who met the targeting and archival criteria, all measured before treatment, so within each stratum the
# number assigned to each arm is random rather than fixed: the declared assignment is simple, within stratum, at the
# realized share. The paper's weights are the inverse of that realized share.
#
# The outcome is binary and every published unadjusted estimate (the ATE and 20 CATEs) is a weighted regression on the
# arm alone, so the estimate and its HC2 SE depend only on counts by stratum, arm, outcome, and the subgroup columns.
# The deposit is one row per covariate profile, which buys nothing (1,993,917 rows for 1,999,282 voters), so this
# script collapses it to those counts. The covariate-adjusted specifications use continuous scores and are not declared.

library(tidyverse)

data_path <- "~/git_projects/active_maintenance/aggarwal_etal_2023/original/aggregated_analysis_set.rds"
output_dir <- "studies/aggarwal_etal_2023_study_1/output"
subgroups <- c(Gender = "gender", Race = "race", Age = "agecat", Margin = "close_margins_2016", `Trump support` = "tss_bucket", Partisanship = "party")

counts <-
  read_rds(data_path) |>
  ungroup() |>
  mutate(across(all_of(unname(subgroups)), as.character), strata = as.character(strata), condition = as.character(condition)) |>
  summarize(n = sum(n), .by = c(strata, all_of(unname(subgroups)), condition, voted_in_2020)) |>
  arrange(strata, across(all_of(unname(subgroups))), condition, voted_in_2020)

stopifnot(sum(counts$n) == 1999282, sum(counts$n[counts$condition == "control"]) == 287735)
write_csv(counts, file.path(output_dir, "counts.csv"))
