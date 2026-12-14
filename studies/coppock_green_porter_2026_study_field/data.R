# Coppock, Green, and Porter (2026), field experiment: the realized sample ----
# Two partner organizations sent their lists a series of persuasive messages (the content is not
# in the deposit). The 30,225 people (org 1: 11,199; org 2: 19,026) live in 29,429 households, and
# assignment was at the household: 28,644 households have one person, 775 two, 9 three, and 1 four,
# and no household is split across arms or blocks. Households sit in 7,458 blocks (mostly four
# households, two treated; 74 blocks of one household, 59 of two, 63 of three), every block within
# one organization, with a marginal probability of 0.5 in every block. Outcomes come from a
# follow-up survey that 6,093 people answered (org 1: 41 percent; org 2: 8 percent), so the
# outcomes are NA for the other 24,132 and the response rate does not differ by arm. The paper
# does not number the field experiment (its Studies 1 and 2 are the hypotheticals experiments).

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/coppock_green_porter_2026/original/clean_field_experiments.rds"
output_dir <- "studies/coppock_green_porter_2026_study_field/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

outcomes <- c("party_id", "evaluation", "identification")
covariates <- c("org2", "democrat", "independent", "republican",
  "identification_pre", "identification_pre_missing", "evaluation_pre", "evaluation_pre_missing")

dat <-
  read_rds(data_path) |>
  mutate(
    Z = factor(if_else(Z == 1, "treatment", "control"), levels = c("control", "treatment")),
    org2 = as.numeric(org == "org2"),
    democrat = as.numeric(pid_3_pre_nona == "Democrat"),
    independent = as.numeric(pid_3_pre_nona == "Independent"),
    republican = as.numeric(pid_3_pre_nona == "Republican")
  ) |>
  select(
    Z, org, org2, pid_3_pre_nona, democrat, independent, republican, blocks, blocks_after_attrition, hhid_anon,
    party_id = pid_7_rev_post, evaluation = partisan_evaluation_index_post, identification = partisan_identification_index_post,
    identification_pre = partisan_identification_index_pre_nona, identification_pre_missing = partisan_identification_index_pre_missing,
    evaluation_pre = partisan_evaluation_index_pre_nona, evaluation_pre_missing = partisan_evaluation_index_pre_missing
  )
