# Kirkland and Coppock (2018), Study 1: the realized sample ----
# The MTurk candidate conjoint. 1,204 worker ids each judged five elections between two
# candidates, and the analysis-ready file (mturk_clean, from the Dataverse deposit) has one row
# per candidate: 12,032 rows. The design as run is 1,204 x 5 x 2 = 12,040 rows. The 8 missing
# rows are the 14 rows the archive's own cleaning dropped (listwise deletion), net of three
# worker ids that appear more than once (one id has 20 rows, so two workers share it, and the
# paper's 1,204 is a count of ids). Rows keep the deposit's order, so the first candidate of
# an election is the one shown first. `win` is 1 for the candidate chosen. Each election was
# either partisan (party label shown, Independent / Democrat / Republican) or nonpartisan
# (no label, Party = "non-partisan"), a coin flip per election: the nonpartisan share is
# 0.49 and a worker's count of nonpartisan elections has the variance of five fair coin flips
# (1.19 against 1.25). Attributes are drawn independently and uniformly for each candidate.
# Estimates are unweighted; standard errors cluster on the worker id.

library(tidyverse)
library(DeclareDesign)
library(estimatr)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/kirkland_coppock_2018/original/mturk_replication.RData"
published_path <- "~/git_projects/active_maintenance/kirkland_coppock_2018/maintained/output/figure_3_mturk_main_candidate_pref.csv"
output_dir <- "studies/kirkland_coppock_2018_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(data_path))

# Candidate rows, as the published regressions read them ----
profiles <-
  mturk_clean |>
  transmute(resp = resp_mturkid, contest_no, win, Gender, Age, Race, Job, Political, Party, pid = resp_pid_3_text)

# One row per worker: party identification (constant within a worker id) ----
respondents <-
  profiles |>
  summarize(pid = first(pid), tasks = n_distinct(contest_no), .by = resp) |>
  mutate(pid = factor(pid, levels = c("Democrat", "Independent", "Republican")))

# Elections with exactly two candidates, for fitting a choice model ----
# Four elections show one candidate and five show four (the worker ids that appear twice).
elections <-
  profiles |>
  mutate(slot = row_number(), .by = c(resp, contest_no)) |>
  mutate(candidates = n(), .by = c(resp, contest_no)) |>
  filter(candidates == 2) |>
  select(-candidates)

stopifnot(
  n_distinct(profiles$resp) == 1204,
  nrow(profiles) == 12032,
  nrow(filter(elections, slot == 1)) == 6004
)
