# Coppock, Gerber, Green, and Kern (2017), Study 1: the realized sample ----
# An MTurk replication of Levendusky's polarization experiment (Levendusky and Malhotra's
# partisan media treatment): respondents read a polarized or a moderate article (or a placebo)
# and rated how far apart the parties are (Perceived Polarization, 0 to 6) in wave 1 and again in
# wave 2. Wave 2 lost 27 percent of the respondents, so the paper draws a random 50 per arm of
# the wave 2 nonrespondents, offers them a larger incentive, and observes the outcome for the
# ones who answer (double sampling). The main text compares the Polarized and Moderate arms
# (995 + 985 = 1,980 respondents); the placebo arm (975) enters only Appendix Table 2 and is not
# declared here. The wave 1 measures (L_dif, L_ex) are asked after the article, so they are
# outcomes at wave 1 and not covariates; the only pre-treatment covariate is party identification.
# The outcome is observed for respondents with R1 = 1 (initial responders) or R2 = 1 (double
# sampled responders). Sixteen respondents (7 Moderate, 9 Polarized) have a wave 2 value with
# R1 = 0 and no invitation; the paper's estimators never read it, so it is set to NA here.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/coppock_etal_2017/original/levendusky_mturk_clean.csv"
output_dir <- "studies/coppock_etal_2017_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("rep", "dem")

dat <-
  read_csv(data_path, show_col_types = FALSE) |>
  filter(!is.na(Z1)) |>
  mutate(
    id = row_number(),
    Z = factor(Z_Levendusky, levels = c("moderate", "polarized")),
    pid = pid_3_recoded,
    rep = as.numeric(pid == "Rep"),
    dem = as.numeric(pid == "Dem"),
    y_obs = if_else(R1 == 1 | R2 == 1, L_dif_w2, NA_real_)
  ) |>
  select(id, Z, pid, rep, dem, R1, Attempt, R2, y_obs)
