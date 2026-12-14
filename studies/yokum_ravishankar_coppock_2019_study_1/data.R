# Yokum, Ravishankar and Coppock (2019), Study 1: the realized sample ----
# 2,224 MPD officers were block-randomized to cameras; the primary analysis sample is the
# 1,922 in the seven patrol districts. Blocks are mostly pairs, plus two large blocks in 5D
# and 7D and three singletons, with block-specific probabilities. Outcomes are Figure 1's
# three, as yearly rates per 1,000 officers; officer race, gender and length of service
# are not in the deposit, so the covariates are the pretreatment rates and districts.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/Library/CloudStorage/Dropbox/active_maintenance_aec/remasters/yokum_ravishankar_coppock_2019/maintained_output/officer_level_district.rds"
output_dir <- "studies/yokum_ravishankar_coppock_2019_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

outcomes <- c("use_of_force", "complaints", "disorderly_conduct")
covariates <- c("use_of_force_pre", "complaints_pre", "disorderly_conduct_pre",
  "district_2D", "district_3D", "district_4D", "district_5D", "district_6D", "district_7D")

dat <-
  read_rds(data_path) |>
  mutate(
    Z = factor(if_else(Z == 1, "treatment", "control"), levels = c("control", "treatment")),
    district_2D = as.numeric(district == "2D"),
    district_3D = as.numeric(district == "3D"),
    district_4D = as.numeric(district == "4D"),
    district_5D = as.numeric(district == "5D"),
    district_6D = as.numeric(district == "6D"),
    district_7D = as.numeric(district == "7D")
  ) |>
  select(
    Z, district_block_id, prob_0, prob_1, weights, district_2D:district_7D,
    use_of_force = use_of_force_1000_rate_post,
    complaints = all_complaints_1000_rate_post,
    disorderly_conduct = disorderly_conduct_1000_rate_post,
    use_of_force_pre = use_of_force_1000_rate_pre,
    complaints_pre = all_complaints_1000_rate_pre,
    disorderly_conduct_pre = disorderly_conduct_1000_rate_pre
  )
