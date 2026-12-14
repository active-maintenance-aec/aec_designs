# Guess and Coppock (2020), Study 1: the realized sample ----
# A two-wave GfK panel on gun control. Wave 1 measured each respondent's position before any
# treatment: a binary support item (W1_Q1) and a four-item composite scale (W1_scale). In wave 2
# respondents were randomly assigned to read nothing (control), a pro-gun-control article (positive
# information), or an anti-gun-control article (negative information), and answered the same two
# items again (W2_Q1, W2_scale). The deposited file has 2,678 rows, the wave 1 sample; the 556 rows
# with no arm and no wave 2 weight did not complete wave 2, so the experiment has 2,122
# respondents (the paper's N). Attrition happened before assignment, so it is not part of the
# design: the 2,122 completers are the population, and the wave 2 weight (weight2) carries them
# back to the national sample. `pro` is W1_Q1: the paper's "proponents" and "opponents" are
# defined by the pre-treatment support item. The arm is a column (Z_information).

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/guess_coppock_2020/original/GC_study_1.RData"
output_dir <- "studies/guess_coppock_2020_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load(path.expand(data_path))

# The deposit's covariates (the paper's adjustment set) and the two pre-treatment outcomes. The
# labelled columns become plain numbers or factors; W1_scale is missing for 58 respondents, so the
# pre-treatment measure enters as the scale with the sample mean filled in plus a missingness flag.
dat <-
  study_1 |>
  filter(!is.na(Z_information)) |>
  mutate(
    Z = factor(as.character(Z_information), levels = c("control", "pro_information", "con_information")),
    across(c(ppagecat, PPEDUCAT, PPINCIMP, hispanic, working, W1_Q1, pro), as.numeric),
    across(c(PPREG4, PPGENDER, PPMARIT, XPARTY7, IDEO), \(x) factor(as.numeric(x))),
    w1_scale_missing = as.numeric(is.na(W1_scale)),
    w1_scale_filled = if_else(is.na(W1_scale), mean(W1_scale, na.rm = TRUE), W1_scale),
    W2_Q1 = as.numeric(W2_Q1),
    unit = row_number()
  ) |>
  select(unit, anon_id, weight2, pro, Z, ppagecat, PPREG4, PPEDUCAT, hispanic, PPGENDER, PPINCIMP, PPMARIT, working, XPARTY7, IDEO,
    W1_Q1, W1_scale, w1_scale_filled, w1_scale_missing, W2_Q1, W2_scale)

covariates_published <- c("ppagecat", "PPREG4", "PPEDUCAT", "hispanic", "PPGENDER", "PPINCIMP", "PPMARIT", "working", "XPARTY7", "IDEO")
