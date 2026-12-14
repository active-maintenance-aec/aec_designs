# Flores and Coppock (2018), Experiment 1: the realized sample ----
# The Jeb Bush ad. Lucid recruited 2,866 respondents, who took a language quiz before the
# experiment; the 1,862 who passed both the English and the Spanish quiz (bilingual == 1) were
# then randomly assigned to one of four cells, the ad's language (English or Spanish) crossed
# with the survey's language (English or Spanish). The 1,004 who failed the quiz were never
# assigned (Z_ad and Z_survey are missing for them), so the declared sample is the 1,862,
# every one of whom has a cell. Five outcomes: support for Bush in the general election (0/1),
# liking Bush (1 to 7), whether Bush cares about people like the respondent (0/1), confidence
# in Bush on immigration (0 to 3), and linked fate with other Latinos (0 to 3). Item
# nonresponse is 13 respondents on general-election support, 4 on caring, and 1 each on
# confidence and linked fate. The seven covariates are demographics Lucid supplied before the
# experiment. There are no weights: the paper analyses the unweighted sample.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/flores_coppock_2018/original/replication_archive/study_1.csv"
output_dir <- "studies/flores_coppock_2018_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cells <- c("en_ad_en_survey", "es_ad_en_survey", "en_ad_es_survey", "es_ad_es_survey")
outcomes <- c("general", "like", "cares", "confidence", "linked_fate")
covariates <- c("age", "female", "educ", "white", "black", "mexican", "cuban")

recruited <- read_csv(data_path, show_col_types = FALSE)

dat <-
  recruited |>
  filter(bilingual == 1) |>
  mutate(
    id = row_number(),
    Z = str_c(if_else(Z_ad == "spanish_ad", "es", "en"), "_ad_", if_else(Z_survey == "spanish_survey", "es", "en"), "_survey"),
    Z = factor(Z, levels = cells),
    general = bush_general,
    like = like_bush,
    cares = bush_cares,
    confidence = conf_in_bush,
    educ = na_if(educ_5, 99),
    educ = replace_na(educ, mean(educ, na.rm = TRUE))
  ) |>
  select(id, Z, all_of(outcomes), all_of(covariates))
