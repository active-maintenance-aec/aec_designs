# Kirkland and Coppock (2018), Study 2: the realized sample ----
# The YouGov candidate conjoint. 1,200 respondents each judged up to five elections between two
# candidates, and the analysis-ready file (yougov_clean, from the Dataverse deposit, which names
# the RData file yougov_replication.xlsx) has one row per candidate: 11,432 rows. The design as
# run is 1,200 x 5 x 2 = 12,000 rows; the 568 missing rows are 284 whole elections that 156
# respondents did not judge (every election in the file has exactly two candidates). Rows keep
# the deposit's order, so the first candidate of an election is the one shown first. `win` is 1
# for the candidate chosen. Each election was partisan (party label shown, Independent /
# Democrat / Republican) or nonpartisan (no label, Party = "non-partisan"), a coin flip per
# election. Attributes are drawn independently and uniformly for each candidate: unlike the
# MTurk study, the jobs include Electrician and Stay-at-Home Dad/Mom and political experience
# includes School Board President (7 jobs, 6 levels of experience). `weight` is the YouGov
# sample weight, constant within a respondent (mean 1.00, from 0.13 to 7.05). The archive weights
# the main-effect regressions and not the regressions by respondent party; standard errors
# cluster on the respondent id (caseid).

library(tidyverse)
library(DeclareDesign)
library(estimatr)

source("R/model_set.R")
source("R/assignment.R")

data_path <- "~/git_projects/active_maintenance/kirkland_coppock_2018/original/yougov_replication.xlsx"
published_dir <- "~/git_projects/active_maintenance/kirkland_coppock_2018/maintained/output"
published_path <- file.path(published_dir, "figure_4_yougov_main_candidate_pref.csv")
published_het_path <- file.path(published_dir, "figure_6_yougov_het_fx_candidate_pref.csv")
output_dir <- "studies/kirkland_coppock_2018_study_2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(data_path))

# Candidate rows, as the published regressions read them ----
profiles <-
  yougov_clean |>
  transmute(resp = caseid, contest_no, win, Gender, Age, Race, Job, Political, Party, weight, pid = resp_pid_3_text)

# One row per respondent: party identification and weight (both constant within a respondent) ----
respondents <-
  profiles |>
  summarize(pid = first(pid), weight = first(weight), tasks = n_distinct(contest_no), .by = resp) |>
  mutate(pid = factor(pid, levels = c("Democrat", "Independent", "Republican")))

# Elections, for fitting a choice model: every election has exactly two candidates ----
elections <-
  profiles |>
  mutate(slot = row_number(), .by = c(resp, contest_no))

stopifnot(
  n_distinct(profiles$resp) == 1200,
  nrow(profiles) == 11432,
  all(count(elections, resp, contest_no)$n == 2),
  nrow(filter(elections, slot == 1)) == 5716,
  n_distinct(respondents$resp) == nrow(respondents),
  all(summarize(profiles, n_distinct(weight), .by = resp)[[2]] == 1)
)
