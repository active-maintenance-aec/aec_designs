# Coppock and McClellan (2019), the welfare wording experiment: the realized sample ----
# The General Social Survey asks whether the government spends too much, too little, or about
# the right amount on "welfare", on "assistance to the poor", or (the Lucid sample only) on
# "caring for the poor". Respondents in the Lucid sample (a quota sample fielded in March 2016,
# 3,504 respondents) each read one of the three wordings, and `welfare_recode` scores the answer
# 1 (too much), 2 (about right), or 3 (too little), so a positive effect is more support for
# spending. 3,294 of the 3,504 gave a scored answer (210 said "don't know" or skipped), and
# the published regressions drop them, so the declared sample is the 3,504 and the answered
# are the 3,294. The deposit holds three comparison samples in the same stacked file: MTurk
# (551 respondents, 494 scored, the same three wordings), the 1984 GSS (1,473 rows, 943 scored,
# two wordings: 471 "welfare" and 472 "assistance to the poor"), and the 2014 GSS (2,538 rows,
# 2,457 scored, 1,224 and 1,233). The GSS rows with no wording (530 in 1984, 81 in 2014) were
# not asked the question.
#
# Nothing in the deposit says how the GSS wordings were assigned, and no sample carries a weight
# (the stacked welfare file has three columns: the outcome, the wording, and the sample), so the
# published estimates are unweighted. The GSS assignment is therefore recorded as unknown and
# the GSS (and MTurk) estimates enter the declaration as fixed published values, not as samples
# to simulate. The deposit has no pre-treatment covariate and no respondent identifier, so
# `position`, the respondent's place in the file (standardized), is the one pre-treatment
# column the models can condition on: a stand-in for arrival order if the file is in arrival
# order, which the deposit does not say.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

archive <- "~/git_projects/active_maintenance/coppock_mcclellan_2019"
output_dir <- "studies/coppock_mcclellan_2019_study_welfare/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(file.path(archive, "original/ReplicationArchive/WelfareReplicationStacked.RData")))

# The Lucid sample, the declared units ----
dat <-
  welfare_stacked |>
  filter(survey == "lucid") |>
  mutate(
    unit = row_number(),
    position = as.numeric(scale(unit)),
    Z = factor(as.character(welfare), levels = c("welfare", "assistance to the poor", "caring for the poor"), labels = c("welfare", "assistance", "caring")),
    Y = welfare_recode
  ) |>
  select(unit, position, Z, Y)

# The comparison samples, kept only to check the fixed benchmark values ----
comparison <-
  welfare_stacked |>
  filter(survey %in% c("mturk", "GSS84", "GSS14")) |>
  mutate(Z = factor(as.character(welfare), levels = c("welfare", "assistance to the poor", "caring for the poor"), labels = c("welfare", "assistance", "caring")), Y = welfare_recode) |>
  select(survey, Z, Y)
