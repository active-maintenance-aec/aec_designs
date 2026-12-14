# Coppock, Green, and Porter (2026), Hypotheticals Study 2: respondents who read hypothetical scenarios ----
# 3,050 respondents recruited in three batches (a Democratic, an Independent, and a Republican sample,
# the batch recorded in `batch_pre`) took a pre-treatment survey and were each assigned to read 6 hypothetical
# political scenarios (guns, Ukraine, violence, economy, medical care, and camps) that were status quo (the party in
# power as it is), pro-Democratic (the Democratic position favored), or pro-Republican. The outcome is party
# identification asked after the scenarios, `pid_7_post`, on a seven-point scale (1 = strong Democrat,
# 7 = strong Republican), so a negative effect moves respondents toward the Democrats; 27 of the
# 3,050 did not answer it and are fixed nonresponders (NA in every potential-outcome column). The paper's
# main outcomes are the party identification respondents hypothetically report within each scenario
# (`*_hyp`); those are used only to check the published pooled estimates (see diagnose.R).
#
# The deposit swapped the Republican and Independent batch labels: the batch labelled "Independent sample"
# is 95 percent Republican by pre-treatment party identification (pid_7_pre of 5 to 7) and the one labelled
# "Republican sample" is mostly independents, so data.R exchanges the two labels (the maintained
# reproduction's `figure_2_design_counts.R` makes the same correction). Neither the published estimates
# (the batch enters them as a set of fixed effects) nor the models depend on the names.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_green_porter_2026"
output_dir <- "studies/coppock_green_porter_2026_study_h2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

arms <- c("status_quo", "pro_dem", "pro_rep")
covariates <- c("pid_7_pre", "batch_dem", "batch_rep")

# All respondents of the study ----
survey <- read_rds(path.expand(file.path(archive, "original/clean_hypotheticals_study_2.rds")))

# The declared units: every respondent, with the batch labels corrected ----
# `batch_dem` and `batch_rep` are indicators of the Democratic and the (true) Republican batch; the
# Independent batch is the reference.
dat <-
  survey |>
  mutate(
    unit = row_number(),
    batch = case_when(batch_pre == "Democrat sample" ~ "Democrat", batch_pre == "Independent sample" ~ "Republican", batch_pre == "Republican sample" ~ "Independent"),
    batch_dem = as.numeric(batch == "Democrat"),
    batch_rep = as.numeric(batch == "Republican"),
    Z = factor(case_when(treatment == "Status quo hypotheticals" ~ "status_quo", treatment == "Pro-Democrat hypotheticals" ~ "pro_dem", treatment == "Pro-Republican hypotheticals" ~ "pro_rep"), levels = arms),
    Y = pid_7_post
  ) |>
  select(unit, Z, Y, batch, batch_pre, pid_7_factor_pre, all_of(covariates), everything())
stopifnot(nrow(dat) == 3050, sum(is.na(dat$Y)) == 27, !anyNA(dat$Z), !anyNA(dat[covariates]),
  mean(dat$pid_7_pre[dat$batch == "Republican"] >= 5) > 0.9, mean(dat$pid_7_pre[dat$batch == "Democrat"] <= 3) > 0.9)
