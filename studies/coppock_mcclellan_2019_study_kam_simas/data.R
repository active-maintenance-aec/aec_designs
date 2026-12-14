# Coppock and McClellan (2019), the Kam and Simas risk framing experiment: the realized sample ----
# Kam and Simas's (2010) version of the Asian disease experiment, replicated on the Lucid sample
# (fielded in March 2016, 3,504 respondents; the paper's appendix gives May 2016). Respondents
# first answered a seven-item risk acceptance battery (appendix questions 59 to 65: a 1 to 7 scale
# on caution about major changes, betting on horses, four agreement items, and the ease of
# accepting risks), then read a smallpox vignette in which programs are described either in lives
# saved (the control, first) or in deaths (the mortality frame, first), and chose the
# probabilistic program or the sure one. `ramean` is the battery's mean, rescaled to 0 to 1; it is
# measured before the frame, so it is a pre-treatment covariate and the moderator in the paper's
# interaction. `pfp1` is the choice in the first pair of programs (1 = the probabilistic
# program), the outcome of the paper's regressions; each respondent also answered a second pair
# in the other frame, which the deposit does not hold. `mortalityfirst` is 1 when the first pair
# was in deaths.
#
# 1,689 of the 3,504 Lucid respondents answered the outcome. The other 1,815 are the respondents
# who answered the Asian disease experiment instead (1,813) or neither (2), so the declared units
# are those who answered this one (split_check.R). 60 of the 1,689 have no risk acceptance score
# (the battery's mean is missing), and the published regressions drop them, so the declared sample
# is the 1,629 with both. The 60 are 28 respondents in the control arm and 32 in the mortality
# arm. The deposit also holds the MTurk risk sample (766) and Kam and Simas's own sample (760); they
# are not declared. The arm column is 0 for every respondent who was not asked, so the arm of a
# respondent without an outcome is not recoverable.
#
# Missing demographics (12 respondents) are imputed in the deposit (`*_imp`); the published
# covariate-adjusted regression uses the imputed columns.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_mcclellan_2019"
output_dir <- "studies/coppock_mcclellan_2019_study_kam_simas/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(file.path(archive, "original/ReplicationArchive/KamSimasReplicationStacked.RData")))
load(path.expand(file.path(archive, "original/ReplicationArchive/AsianDiseaseStacked.RData")))

# The Lucid respondents, in file order, with the Asian disease answer from its file ----
lucid <-
  bind_cols(
    filter(kam_stacked, survey == "lucid") |> select(pfp1, mortalityfirst, ramean, female_imp, age01_imp, education01_7_imp, income01_imp, ideology01_imp),
    filter(ad_stacked, survey == "lucid") |> select(pfp)
  ) |>
  mutate(row = row_number())
stopifnot(nrow(lucid) == 3504)

# The declared units: the respondents with an outcome and a risk acceptance score ----
dat <-
  lucid |>
  filter(!is.na(pfp1), !is.na(ramean)) |>
  mutate(
    unit = row_number(),
    Z = factor(mortalityfirst, levels = 0:1, labels = c("control", "mortality")),
    Y = pfp1
  ) |>
  select(unit, row, Z, Y, ramean, female_imp, age01_imp, education01_7_imp, income01_imp, ideology01_imp)
stopifnot(nrow(dat) == 1629)
