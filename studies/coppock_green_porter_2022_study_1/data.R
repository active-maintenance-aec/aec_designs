# Coppock, Green, and Porter (2022), Study 1: the realized sample ----
# Facebook and Instagram pre-roll ads in Florida, 2018. The unit of assignment is the ZIP code
# (210 ZIPs, assigned within ZIP pairs `block_id`) and the unit of measurement is the precinct:
# the 853 precincts that fall wholly inside a study ZIP and have a 2018 result, in 154 of the
# 210 ZIPs. The other 56 ZIPs were randomized but contribute no precinct, so the data strategy
# re-runs the assignment over all 210 ZIPs (`zips`) and the answer strategy sees only the
# 853 precincts. Covariates are the 2012, 2014, and 2016 Democratic two-party shares (missing
# elections set to zero, as in the paper) and the missing-election indicators.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_green_porter_2022/original/replication_archive"
output_dir <- "studies/coppock_green_porter_2022_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

outcomes <- "dem_share"
covariates <- c("share_2016", "missing_2016", "share_2014", "missing_2014", "share_2012", "missing_2012")

# The 210 randomized ZIPs and their pair ----
zips <-
  read_rds(file.path(archive, "CGP_2022_zip_code_level.rds")) |>
  transmute(vb_tsmart_zip, block_id, treatment_zip = treatment) |>
  arrange(block_id, vb_tsmart_zip)

# The 853 precincts ----
dat <-
  read_rds(file.path(archive, "CGP_2022_precinct_level.rds")) |>
  filter(!is.na(dem_two_party_share_2018)) |>
  transmute(
    vb_tsmart_zip,
    block_id,
    treatment = factor(treatment, levels = c("control", "video_1", "video_2")),
    dem_share = dem_two_party_share_2018,
    share_2016 = dem_two_party_share_2016_nona, missing_2016 = as.numeric(vote_2016_missing),
    share_2014 = dem_two_party_share_2014_nona, missing_2014 = as.numeric(vote_2014_missing),
    share_2012 = dem_two_party_share_2012_nona, missing_2012 = as.numeric(vote_2012_missing)
  ) |>
  arrange(block_id, vb_tsmart_zip)
