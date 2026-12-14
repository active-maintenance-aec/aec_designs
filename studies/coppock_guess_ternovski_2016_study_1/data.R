# Coppock, Guess, and Ternovski (2016), Study 1: the realized samples ----
# LCV tweeted a petition link to its Twitter followers in February 2014. 6,687 followers were
# assigned by complete random assignment to the public tweet alone (3,687), a direct message
# from "a follower" (1,500), or a direct message from "an organizer" (1,500). The deposit's
# `strata` column is NOT a block in Study 1: arm shares vary across its 100 strata far more than
# block random assignment allows (follower DMs range from 3 to 25 of 49 to 70 subjects), and 349
# subjects have no stratum. The strata randomization is Study 2's. Assignment here is complete
# random assignment with the realized arm sizes.
#
# The second stage is a separate experiment on the 1,176 subjects whose probability of network
# exposure is strictly between 0 and 1 (they follow at least one petition signer but not all of
# them). `exposure` is the randomized exposure, `actual_exposure` is whether a followed signer
# actually tweeted the link, and `weights` is the inverse probability of the realized exposure.
# The sample is `dat_network`; see network/ for its declaration.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/coppock_guess_ternovski_2016/maintained/output/lcv_study_1.rds"
output_dir <- "studies/coppock_guess_ternovski_2016_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

outcomes <- c("signed", "tweeted")
covariates <- c("account_male", "account_org", "account_unknown", "centrality_centered",
  "num_followers_centered", "days_on_twitter_centered", "days_missing")

network_covariates <- c("prob_1", "arm_fol", "arm_org", covariates)

lcv <-
  read_rds(data_path) |>
  mutate(
    account_male = as.numeric(account_type == "male"),
    account_org = as.numeric(account_type == "org"),
    account_unknown = as.numeric(account_type == "unknown"),
    days_missing = as.numeric(days_missing)
  )

# First stage: three arms, 6,687 subjects ----
dat <-
  lcv |>
  select(Z = treat, all_of(outcomes), all_of(covariates)) |>
  mutate(Z = factor(Z, levels = c("pub", "fol", "org")))

# Second stage: network exposure, 1,176 subjects ----
# One-sided in design (only a followed signer shown the tweet button can pass it on) but two-sided
# in the data: 42 of the 346 subjects not randomly exposed were nonetheless shown a tweet.
dat_network <-
  lcv |>
  filter(probexposure > 0, probexposure < 1) |>
  mutate(
    Z = factor(if_else(exposure == 1, "exposed", "unexposed"), levels = c("unexposed", "exposed")),
    prob_1 = probexposure,
    arm_fol = as.numeric(treat == "fol"),
    arm_org = as.numeric(treat == "org")
  ) |>
  select(Z, prob_1, ipw = weights, actual_exposure, all_of(outcomes), arm_fol, arm_org, all_of(covariates))
