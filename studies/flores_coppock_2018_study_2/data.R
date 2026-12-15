# Flores and Coppock (2018), Experiment 2: the realized sample ----
# The Vela and Coffman ads. Lucid supplied 2,233 respondents, each shown both candidates' ads (a
# Latino Democratic and a white Republican congressional candidate), each ad in English or in
# Spanish, and each taking the survey in English or in Spanish. The three languages are three
# independent factors, so a respondent is in one of eight cells. The language quiz sits after
# the outcome questions in the deposit's column order, and the 552 respondents who failed it
# have a cell too, so the screen is applied after assignment; the paper analyses the 1,681 who
# passed both the English and the Spanish quiz (bilingual == 1), and so does the declaration.
# Nine outcomes: for each candidate, support in the general election (0/1), liking (1 to 7),
# whether the candidate cares about people like the respondent (0/1), and confidence on
# immigration (0 to 3), and linked fate with other Latinos (0 to 3). Item nonresponse is at
# most 2 respondents per outcome. The seven covariates are age, female, household income (a
# 27-level code), seven-point party identification (2 missing, set to the mean), and three
# region dummies; party identification is treated as pre-treatment, which the deposit's column
# order does not settle but its balance across ad languages supports (coefficients on the two
# ad indicators within 0.02 of zero). There are no weights: the paper analyses the unweighted
# sample.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/flores_coppock_2018/original/replication_archive/study_2.csv"
output_dir <- "studies/flores_coppock_2018_study_2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cells <- c("ve_ce_se", "vs_ce_se", "ve_cs_se", "vs_cs_se", "ve_ce_ss", "vs_ce_ss", "ve_cs_ss", "vs_cs_ss")
outcomes <- c("vela_general", "vela_like", "vela_cares", "vela_confidence", "coffman_general", "coffman_like", "coffman_cares", "coffman_confidence", "linked_fate")
covariates <- c("age", "female", "hhi", "pid", "region_2", "region_3", "region_4")

recruited <- read_csv(data_path, show_col_types = FALSE)

dat <-
  recruited |>
  filter(bilingual == 1) |>
  mutate(
    id = row_number(),
    Z = str_c(if_else(Z_vela == 1, "vs", "ve"), "_", if_else(Z_coffman == 1, "cs", "ce"), "_", if_else(Z_survey == "spanish_survey", "ss", "se")),
    Z = factor(Z, levels = cells),
    vela_general = vela_general,
    vela_like = like_vela,
    vela_confidence = conf_in_vela,
    coffman_like = like_coffman,
    coffman_confidence = conf_in_coffman,
    hhi = HHI,
    pid = replace_na(pid_7, mean(pid_7, na.rm = TRUE)),
    region_2 = as.numeric(region == 2),
    region_3 = as.numeric(region == 3),
    region_4 = as.numeric(region == 4)
  ) |>
  select(id, Z, all_of(outcomes), all_of(covariates))
