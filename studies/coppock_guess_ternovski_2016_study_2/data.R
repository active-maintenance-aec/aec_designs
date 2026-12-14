# Coppock, Guess, and Ternovski (2016), Study 2: the realized samples ----
# LCV tweeted a petition link to its Twitter followers in July 2014. 8,507 followers were
# assigned to the public tweet alone (3,495), a direct message from "a follower" (2,498), or a
# direct message from "an organizer" (2,514). Unlike Study 1, assignment was blocked: the deposit's
# `strata` column (100 strata of 54 to 130 subjects) holds arm sizes far less dispersed than
# independent draws give, and every subject has a stratum. Assignment here is complete random
# assignment within stratum at the realized arm sizes.
#
# The second stage is a separate experiment on the 1,975 subjects whose probability of network
# exposure is strictly between 0 and 1 (they follow at least one petition signer but not all of
# them; 1,165 subjects have no exposure probability). `exposure` is the randomized exposure,
# `actual_exposure` is whether a followed signer actually tweeted the link, and `weights` is the
# inverse probability of the realized exposure. The sample is `dat_network`; see network/.
#
# The tweet button shown to the 221 signers (111 of them) is not declared as a design: it is a
# randomization among signers, whose outcomes are post-treatment, and Table 8 reports it as a
# subgroup result. Its network consequences are the second stage.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/coppock_guess_ternovski_2016/maintained/output/lcv_study_2.rds"
output_dir <- "studies/coppock_guess_ternovski_2016_study_2/output"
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

# First stage: three arms in 100 strata, 8,507 subjects ----
dat <-
  lcv |>
  select(Z = treat, strata, all_of(outcomes), all_of(covariates)) |>
  mutate(Z = factor(Z, levels = c("pub", "fol", "org")))

# Second stage: network exposure, 1,975 subjects ----
# One-sided in design (only a followed signer shown the tweet button can pass it on) but two-sided
# in the data: 57 of the 634 subjects not randomly exposed were nonetheless shown a tweet.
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
