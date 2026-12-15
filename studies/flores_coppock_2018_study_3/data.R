# Flores and Coppock (2018), Experiment 3: the realized sample ----
# The Vela and Coffman ads, shown to monolinguals. Lucid supplied 2,230 respondents; the 1,344
# who failed the language quiz (bilingual == 0) are the paper's monolinguals. Each was shown both
# candidates' ads (a Latino Democratic and a white Republican congressional candidate), each ad in
# English or in Spanish, and took the survey in English only, so there are two factors and four
# cells. The 886 who passed the quiz are not analysed (the deposit has an ad assignment for them
# too). Eight outcomes, four for each candidate: support in the general election (0/1), liking
# (1 to 7), whether the candidate cares about people like the respondent (0/1), and confidence
# on immigration (0 to 3). Linked fate is in the deposit, but the paper reports it for bilinguals
# only (Table 9), so it is not declared. Item nonresponse is at most 8 respondents per outcome.
# The seven covariates are age, female, household income (a 27-level code), seven-point party
# identification, and three region dummies; four respondents have no age, sex, income, or region,
# and take the sample mean. There are no weights: the paper analyses the unweighted sample.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/flores_coppock_2018/original/replication_archive/study_3.csv"
output_dir <- "studies/flores_coppock_2018_study_3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cells <- c("ve_ce", "vs_ce", "ve_cs", "vs_cs")
outcomes <- c("vela_general", "vela_like", "vela_cares", "vela_confidence", "coffman_general", "coffman_like", "coffman_cares", "coffman_confidence")
covariates <- c("age", "female", "hhi", "pid", "region_2", "region_3", "region_4")

recruited <- read_csv(data_path, show_col_types = FALSE)

dat <-
  recruited |>
  filter(bilingual == 0) |>
  mutate(
    id = row_number(),
    Z = str_c(if_else(Z_vela == 1, "vs", "ve"), "_", if_else(Z_coffman == 1, "cs", "ce")),
    Z = factor(Z, levels = cells),
    vela_like = like_vela,
    vela_confidence = conf_in_vela,
    coffman_like = like_coffman,
    coffman_confidence = conf_in_coffman,
    hhi = HHI,
    pid = pid_7,
    region_2 = as.numeric(region == 2),
    region_3 = as.numeric(region == 3),
    region_4 = as.numeric(region == 4),
    across(c(age, female, hhi, region_2, region_3, region_4), \(x) replace_na(x, mean(x, na.rm = TRUE)))
  ) |>
  select(id, Z, all_of(outcomes), all_of(covariates))
