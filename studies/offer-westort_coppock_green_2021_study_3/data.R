# Offer-Westort, Coppock, and Green (2021), Study 3: the realized sample ----
# A campaign-finance conjoint (supplement G) on MTurk ("appg_mturk_n" in the maintained claims; the
# deposit and the paper name no other platform). 979 respondents saw two profiles each in the
# adaptive arm and 979 other respondents saw two each in the parallel static arm, so each arm has
# 1,958 task rows. A profile has four attributes: personal contribution limits (4 levels), corporate
# limits (3), public funding (4), and disclosure (4), 192 profiles in all. The outcome is a binary
# answer on the profile (Y_binary). The static arm draws every task's profile uniformly at random.
# The adaptive arm draws each of a batch's tasks, independently, from the posterior probability that
# each profile is best under an additive probit on the four attributes, fitted to all earlier
# batches of the arm (batch 1 is uniform); the batches are the deposit's `batch` (about 196 task
# rows, 98 respondents, each; both rows of a respondent are in one batch). The deposit records no
# assignment probability and no respondent file beyond these columns.
#
# Profiles are indexed by the data's own factor levels (Z_1 fastest, then Z_2, Z_3, Z_4). The
# maintained study_3_probabilities.csv numbers its levels in the order each first appears in the
# data, not in the data's factor-level order, and carries labels that follow the first order: see
# `csv_to_profile` below and the real-data check in diagnose.R.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_root <- "~/git_projects/active_maintenance/offer-westort_coppock_green_2021/"
output_dir <- "studies/offer-westort_coppock_green_2021_study_3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

adaptive <- read_rds(str_c(data_root, "original/study_3_clean.rds"))
static <- read_rds(str_c(data_root, "original/study_3_stat_clean.rds"))
stopifnot(identical(levels(adaptive$Z_1), levels(static$Z_1)), identical(levels(adaptive$Z_4), levels(static$Z_4)))

# The 192 profiles, in the order of the data's factor levels, Z_1 varying fastest ----
attributes <- c("Z_1", "Z_2", "Z_3", "Z_4")
level_sets <- map(set_names(attributes), \(a) levels(adaptive[[a]]))
profile_levels <-
  expand_grid(Z_4 = level_sets$Z_4, Z_3 = level_sets$Z_3, Z_2 = level_sets$Z_2, Z_1 = level_sets$Z_1) |>
  select(Z_1, Z_2, Z_3, Z_4) |>
  mutate(profile = row_number(), .before = 1)
profile_factors <- profile_levels
for (a in attributes) profile_factors[[a]] <- factor(profile_levels[[a]], levels = level_sets[[a]])
profile_matrix <- model.matrix(~ Z_1 + Z_2 + Z_3 + Z_4, data = profile_factors)
stopifnot(nrow(profile_matrix) == 192, ncol(profile_matrix) == 12)

profile_of <- function(d) {
  (as.integer(d$Z_4) - 1) * 48 + (as.integer(d$Z_3) - 1) * 12 + (as.integer(d$Z_2) - 1) * 4 + as.integer(d$Z_1)
}

# Both arms, one row per task ----
# `rid` identifies the respondent (the two arms' ids overlap, so it carries the arm).
dat <-
  bind_rows(adaptive = adaptive, static = static, .id = "arm") |>
  mutate(
    unit = row_number(),
    rid = str_c(arm, "_", id),
    profile = profile_of(pick(everything())),
    arm = factor(arm, levels = c("adaptive", "static"))
  ) |>
  select(unit, arm, rid, batch, Y = Y_binary, profile, all_of(attributes))
stopifnot(!anyNA(dat$profile), n_distinct(dat$rid) == 1958)

# The maintained probabilities' profile index, mapped to the data's ----
# The maintained grid's level k of an attribute is the k-th level in order of first appearance in
# the adaptive data, so its profile index maps to the data's through `lvl`.
lvl <- map(attributes, \(a) match(as.character(unique(adaptive[[a]])), level_sets[[a]]))
csv_to_profile <-
  expand_grid(c4 = 1:4, c3 = 1:4, c2 = 1:3, c1 = 1:4) |>
  mutate(
    csv_profile = row_number(),
    profile = (lvl[[4]][c4] - 1) * 48 + (lvl[[3]][c3] - 1) * 12 + (lvl[[2]][c2] - 1) * 4 + lvl[[1]][c1]
  ) |>
  select(csv_profile, profile)
stopifnot(!anyDuplicated(csv_to_profile$profile))
