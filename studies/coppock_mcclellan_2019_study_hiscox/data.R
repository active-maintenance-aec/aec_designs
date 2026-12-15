# Coppock and McClellan (2019), the Hiscox free-trade experiment: the realized sample ----
# Hiscox's (2006) experiment, replicated on the Lucid sample (fielded in March 2016, 3,504
# respondents). Each respondent was assigned to read, or not, a statement from expert economists
# (`Z_Hiscox_expert`, 0 or 1) and, independently, one of four valence conditions (`Z_Hiscox_valence`:
# control, a positive argument, a negative argument, or both), then answered a binary free-trade
# question (`Y_Hiscox`, 1 = favorable). The 2 x 4 factorial has eight cells.
#
# Only 1,811 of the 3,504 Lucid respondents answered. The stacked file carries both assignments for all
# 3,504 and an outcome for 1,811, and the 1,693 who did not answer are the respondents who were sent
# to the Kam and Simas experiment instead (1,689 answered its outcome; 4 answered neither; no respondent
# answered both). The Asian disease experiment's answered set contains the Hiscox answered set (1,811 of
# its 1,813). The declared sample is the 1,811 who answered, because the assignment of someone who was
# not shown the question is not a treatment, and 1,811 is the Lucid N the paper's appendix gives
# (section 2.4.2). The deposit also holds the original (1,610 rows, 1,578 answered), TESS (2,123 rows,
# 2,084 answered), and MTurk (2,972) samples in the same stacked file; they are not declared, and their
# published effects enter the inquiries as fixed values (design.R). The Lucid rows carry no survey weight
# (the column is 1 throughout), and the published estimates are unweighted.
#
# The Hiscox rows carry no pre-treatment covariate. The Kam and Simas file holds five demographic
# columns for every Lucid respondent, including the ones who answered this experiment, in the same row
# order (split_check.R tests the alignment, as the Asian disease study does). They are joined by row
# position and used as the pre-treatment covariates of the models and of the Lin estimator. The
# published estimator uses no covariate.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_mcclellan_2019"
output_dir <- "studies/coppock_mcclellan_2019_study_hiscox/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(file.path(archive, "original/ReplicationArchive/HiscoxReplicationStacked.RData")))
load(path.expand(file.path(archive, "original/ReplicationArchive/KamSimasReplicationStacked.RData")))

cells <- c("control", "positive", "negative", "both", "expert", "expert_positive", "expert_negative", "expert_both")

# The Lucid respondents, in file order, with the demographics from the Kam and Simas file ----
lucid <-
  bind_cols(
    filter(hiscox_stacked, survey == "lucid") |> select(Y_Hiscox, Z_Hiscox_expert, Z_Hiscox_valence),
    filter(kam_stacked, survey == "lucid") |> select(pfp1, female_imp, age01_imp, education01_7_imp, income01_imp, ideology01_imp)
  ) |>
  mutate(row = row_number())
stopifnot(nrow(lucid) == 3504)

# The declared units: the respondents who answered ----
dat <-
  lucid |>
  filter(!is.na(Y_Hiscox)) |>
  mutate(
    unit = row_number(),
    expert = as.numeric(Z_Hiscox_expert),
    valence = factor(as.character(Z_Hiscox_valence), levels = c("control", "positive", "negative", "both")),
    Z = factor(str_replace(str_c(c("", "expert_")[expert + 1], valence), "^expert_control$", "expert"), levels = cells)
  ) |>
  select(unit, row, expert, valence, Z, Y_Hiscox, female_imp, age01_imp, education01_7_imp, income01_imp, ideology01_imp)
stopifnot(nrow(dat) == 1811)
