# Coppock (2017), Study 1: the realized sample ----
# A Reuters/Ipsos online poll fielded September 2-13, 2016 (n = 5,290) randomized
# respondents to a three-item or a four-item list; the fourth item is support for Trump
# and Z = treatment is the four-item list. The direct vote-choice question came first in
# the survey, so `direct_Y` is a pre-treatment covariate. Every estimate is weighted by
# the poll's survey weights.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("studies/coppock_2017a_study_1/direct_minus_list.R")

data_path <- "~/Library/CloudStorage/Dropbox/active_maintenance_aec/remasters/coppock_2017a/maintained_output/trump.rds"
output_dir <- "studies/coppock_2017a_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("direct_Y", "pid_7", "female", "black", "hispanic", "white", "educ_2", "educ_3", "USHHI2", "LV_INDEX_DUMMY")
# The paper's adjusted estimates (Figure 1) use a different set: no direct_Y, and party and
# education coded with redundant dummies (republican, democrat, educ_1).
paper_covariates <- c("pid_7", "republican", "democrat", "LV_INDEX_DUMMY", "black", "hispanic", "white", "female",
  "educ_1", "educ_2", "educ_3", "USHHI2")

dat <-
  read_rds(data_path) |>
  mutate(Z = factor(if_else(Z == 1, "treatment", "control"), levels = c("control", "treatment"))) |>
  select(Z, list_Y, WEIGHTS, all_of(union(covariates, paper_covariates)))
