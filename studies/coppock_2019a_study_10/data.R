# Coppock (2019), Studies 10 and 11: the realized samples ----
# The free-trade experiment (Hiscox 2006) in three samples: the original study (1,610 respondents,
# fielded 2003, survey weights), a TESS/GfK replication (2,123, survey weights), and an MTurk
# replication (2,972, no weights). Each respondent was randomly assigned to read, or not, a
# statement from expert economists (`expert`, 0 or 1) and, independently, to one of four valence
# conditions (`valence`: control, positive, negative, or both a positive and a negative argument),
# then answered a binary free-trade question (Y_Hiscox, 1 = favorable). The paper reports the
# outcome standardized by the original study's control-group SD, 0.457, in every sample
# (Y_Hiscox_s = Y_Hiscox / 0.457 = 2.188 * Y_Hiscox). The deposit holds all three samples in one
# stacked file, with the arms as columns, so the original study's microdata are available. The
# deposit has no pre-treatment covariate: the models condition on the sample and, where the
# sample has survey weights, on the weight itself (a function of demographics).
#
# The survey weights are rescaled to mean 1 within each sample (`w`). A weighted regression's
# estimates and HC2 standard errors do not change when the weights are rescaled, so the
# published estimators reproduce on `w`; the rescaling keeps the original sample's weights (mean
# 48, maximum 92) from swamping a pooled schedule's weighted fits.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/coppock_2019a/original/coppock_generalizability_studies.RData"
output_dir <- "studies/coppock_2019a_study_10/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(data_path))

# The standardizing constant the paper applies in every sample ----
k <- max(free_trade_stacked$Y_Hiscox_s, na.rm = TRUE) / max(free_trade_stacked$Y_Hiscox, na.rm = TRUE)

cells <- c("control", "positive", "negative", "both", "expert", "expert_positive", "expert_negative", "expert_both")

dat <-
  free_trade_stacked |>
  mutate(
    sample = factor(sample, levels = c("mt", "gfk", "original")),
    expert = as.numeric(Z_Hiscox_expert),
    valence = factor(as.character(Z_Hiscox_valence), levels = c("control", "positive", "negative", "both")),
    Z = factor(str_replace(str_c(c("", "expert_")[expert + 1], valence), "^expert_control$", "expert"), levels = cells),
    w = weights / mean(weights), .by = sample
  ) |>
  mutate(
    unit = row_number(),
    sample_gfk = as.numeric(sample == "gfk"),
    sample_original = as.numeric(sample == "original"),
    log_weight = log(w)
  ) |>
  select(unit, anon_ID, sample, w, sample_gfk, sample_original, log_weight, expert, valence, Z, Y_Hiscox, Y_Hiscox_s)
