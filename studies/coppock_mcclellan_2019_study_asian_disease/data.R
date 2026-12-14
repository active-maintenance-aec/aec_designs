# Coppock and McClellan (2019), the Asian disease framing experiment: the realized sample ----
# Tversky and Kahneman's (1981) experiment, replicated on the Lucid sample (fielded in March
# 2016, 3,504 respondents; the paper's appendix gives May 2016): "Imagine that your country is
# preparing for the outbreak of an unusual disease, which is expected to kill 600 people." The
# control wording gives the programs in lives saved (Program A saves 200; Program B saves all 600
# with probability one third), the treatment wording in deaths (Program A kills 400; Program B kills
# nobody with probability one third). The outcome `pfp` is 1 for Program B, the probabilistic
# program. A positive effect is more risk taking under the mortality frame.
#
# Only 1,813 of the 3,504 Lucid respondents answered. The stacked file carries an arm
# (`mortality_frame`) for all 3,504 but an outcome for 1,813, and the 1,691 who did not answer
# are the respondents who were sent to the Kam and Simas experiment instead (1,689 answered its
# outcome; no respondent answered both; 2 answered neither). The declared sample is the 1,813 who
# answered, because the arm of someone who was not shown the vignette is not a treatment. The
# deposit also holds the MTurk (379) and original (307) samples in the same stacked file; they are
# not declared.
#
# The AD rows carry no covariate. The Kam and Simas file (KamSimasReplicationStacked.RData) holds
# five demographic columns for every Lucid respondent, including the ones who answered this
# experiment, in the same row order: no respondent answered both experiments (an overlap of 0
# where unrelated row orders would give about 874), and age predicts the answer here (split_check.R).
# They are joined by row position and used as the pre-treatment covariates of the models and of
# the Lin estimator. The published estimator uses no covariate.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_mcclellan_2019"
output_dir <- "studies/coppock_mcclellan_2019_study_asian_disease/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(file.path(archive, "original/ReplicationArchive/AsianDiseaseStacked.RData")))
load(path.expand(file.path(archive, "original/ReplicationArchive/KamSimasReplicationStacked.RData")))

# The Lucid respondents, in file order, with the demographics from the Kam and Simas file ----
lucid <-
  bind_cols(
    filter(ad_stacked, survey == "lucid") |> select(mortality_frame, pfp),
    filter(kam_stacked, survey == "lucid") |> select(pfp1, mortalityfirst, ramean, female_imp, age01_imp, education01_7_imp, income01_imp, ideology01_imp)
  ) |>
  mutate(row = row_number())
stopifnot(nrow(lucid) == 3504)

# The declared units: the respondents who answered ----
dat <-
  lucid |>
  filter(!is.na(pfp)) |>
  mutate(
    unit = row_number(),
    Z = factor(mortality_frame, levels = 0:1, labels = c("control", "mortality")),
    Y = pfp
  ) |>
  select(unit, row, Z, Y, female_imp, age01_imp, education01_7_imp, income01_imp, ideology01_imp)
stopifnot(nrow(dat) == 1813)
