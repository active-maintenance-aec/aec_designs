# Offer-Westort, Coppock, and Green (2021), Study 1: the realized sample ----
# An MTurk survey (1,000 respondents in 10 batches of about 100) asked every respondent two
# ballot-measure questions, each under a randomly worded proposal: a minimum wage increase (10
# wordings, "Proposal k" with a "Y" or "N" suffix) and a right-to-work measure (8 wordings,
# "Proposal k" with a "CA" or "BM" suffix). Each topic's wording was assigned by Thompson
# sampling: batch 1 is uniform, and each later batch draws a wording with probability equal to its
# posterior probability of being the best arm, from the cumulative successes and trials of the
# earlier batches. The deposit carries the realized assignment probability (prob_mw, prob_rtw) and
# its inverse (weights_mw, weights_rtw). The outcome is support for the measure (0 or 1). There
# are no pre-treatment covariates; the batch (arrival order) is the only pre-treatment column.
# Wordings are renamed to syntactic ids (p1_Y, ..., p5_N; p1_CA, ..., p4_BM) so every potential
# outcome column is a valid name. The first wording of each topic is the reference arm.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/offer-westort_coppock_green_2021/original/study_1_clean.rds"
output_dir <- "studies/offer-westort_coppock_green_2021_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arm_id <- function(x) {
  levels <- levels(x)
  ids <- levels |> str_remove("Proposal ") |> str_replace(" \\(", "_") |> str_remove("\\)") |> (\(s) str_c("p", s))()
  factor(ids[as.integer(x)], levels = ids)
}

dat <-
  read_rds(data_path) |>
  mutate(
    Z_mw = arm_id(Z_mw),
    Z_rtw = arm_id(Z_rtw),
    unit = row_number()
  ) |>
  select(unit, id, batch, Z_mw, Y_mw, prob_mw, weights_mw, Z_rtw, Y_rtw, prob_rtw, weights_rtw)

arms_mw <- levels(dat$Z_mw)
arms_rtw <- levels(dat$Z_rtw)
