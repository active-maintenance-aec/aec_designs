# Aronow, Coppock, Crawford, and Green (2015), Study 2: the realized sample ----
# The replication experiment, fielded ten months after the main experiment: 1,012 Mechanical Turk
# respondents (seven incomplete cases dropped by the maintained replication) each answered five
# list experiments, each with its own independent random assignment to the short (control) or
# long (treatment) list, and the five matching direct questions. A second factor randomized
# question order: `listsfirst` is 1 when the lists came before the direct questions (the paper's
# Study B) and 0 when they came after (Study A). The declaration pools the two orders and holds
# every direct answer fixed, so it treats the direct questions as unaffected by list assignment,
# which the paper's Placebo Test II checks.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")
source("studies/aronow_etal_2015_study_2/combined.R")

data_path <- "~/git_projects/active_maintenance/aronow_etal_2015/maintained/data/rep_exp.rds"
output_dir <- "studies/aronow_etal_2015_study_2/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# The five sensitive items, numbered as in the data; control lists hold four, three, four,
# three, and four items.
items <- c(nuclear_power = 1, public_transportation = 2, spanish_speaking = 3, muslim_teachers = 4, cnn = 5)
control_items <- c(4, 3, 4, 3, 4)

demographics <- c("age_n", "female", "liberal", "conservative", "educ_n", "white", "listsfirst")

dat <-
  read_rds(data_path) |>
  mutate(
    age_n = as.numeric(factor(age, levels = c("18 to 24", "25 to 34", "35 to 44", "45 to 54", "55 to 64", "65 or over"))),
    educ_n = as.numeric(factor(education, levels = c("Less than High School", "High School / GED", "Some College", "4-year College Degree", "Graduate School"))),
    female = as.numeric(gender == "Female"),
    liberal = as.numeric(ideology == "Liberal"),
    conservative = as.numeric(ideology == "Conservative"),
    white = as.numeric(race == "White, non Hispanic"),
    across(list1treat:list5treat, \(z) factor(if_else(z == 1, "treatment", "control"), levels = c("control", "treatment")))
  ) |>
  rename_with(\(x) str_replace(x, "^list(\\d)treat$", "Z\\1")) |>
  select(starts_with("Z"), matches("^list\\dN$"), matches("^direct\\d$"), all_of(demographics))
