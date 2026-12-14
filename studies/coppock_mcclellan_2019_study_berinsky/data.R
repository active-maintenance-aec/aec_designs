# Coppock and McClellan (2019), the Berinsky death-panel rumor correction experiment: the realized sample ----
# Berinsky's (2017) experiment, replicated on the Lucid sample (fielded in March 2016, 3,504
# respondents). Every respondent is assigned to one of five conditions: a control (no rumor), the
# death-panel rumor alone, or the rumor followed by a correction from a nonpartisan, a Republican,
# or a Democratic source. The outcome `Y_deathpanel` is belief in the rumor on a three-point scale
# (-1 = false, 0 = unsure, 1 = true), so a negative effect is less belief. One respondent has no
# scored answer (3,503 of the 3,504), and the published regression drops that respondent. The
# deposit also holds the original sample in the same stacked file (`survey == "ssi"`, 1,593
# respondents with an arm, plus 105 with no arm), which is not declared: it is another
# investigator's experiment on another sample, and the deposit carries nothing to simulate it.
#
# The file has four columns: the arm, the death-panel outcome, a second outcome (`Y_euthanasia`,
# not part of the published regression), and the sample. It has no pre-treatment covariate and no
# respondent identifier, so `position`, the respondent's place in the file (standardized), is the
# one pre-treatment column the models can condition on: a stand-in for arrival order if the file is
# in arrival order, which the deposit does not say. No sample carries a weight, so the published
# estimates are unweighted.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_mcclellan_2019"
output_dir <- "studies/coppock_mcclellan_2019_study_berinsky/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(file.path(archive, "original/ReplicationArchive/HealthRumorsReplicationStacked.RData")))

# The Lucid sample, the declared units ----
dat <-
  rumor_stacked |>
  filter(survey == "lucid") |>
  mutate(
    unit = row_number(),
    position = as.numeric(scale(unit)),
    Z = factor(as.character(Z_health_rumor), levels = c("control", "rumor", "rumor_nonpartisan", "rumor_republican", "rumor_democrat")),
    Y = Y_deathpanel
  ) |>
  select(unit, position, Z, Y)
stopifnot(nrow(dat) == 3504, sum(is.na(dat$Y)) == 1, !anyNA(dat$Z))
