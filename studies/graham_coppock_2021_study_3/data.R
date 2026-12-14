# Graham and Coppock (2021), Study 3: the realized sample ----
# A Lucid survey (May 28, 2019) asked respondents about the Mueller report's effect on their
# vote for Trump in 2016. Respondents were randomly assigned to the change format (one question:
# did the comments make you more likely, less likely, or no different?) or the change-plus-level
# format (the level question, "how likely to vote for Trump", asked first, then the change
# question). Both arms answer the same change question on the same -1, 0, 1 scale; the arms differ
# in whether the level question came first. The arm is a column (format). The deposited extract
# has 1,081 rows and 1,023 distinct id values: id is not a key (52 rows are exact copies of
# another row, and five ids appear in both formats), so the unit is the row, as in the paper's
# N of 1,074 rows that answered the change question (7 rows have no answer). Party is the only
# pre-treatment covariate in the deposit.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/graham_coppock_2021/maintained/output/data_study1-3_clean.rds"
output_dir <- "studies/graham_coppock_2021_study_3/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("republican", "democrat")

dat <-
  read_rds(data_path)$all |>
  filter(study == "3", format %in% c("Change", "Change + level")) |>
  mutate(
    Z = factor(if_else(format == "Change", "change", "change_level"), levels = c("change", "change_level")),
    pid_3 = factor(pid_3, levels = c("Democrat", "Independent", "Republican")),
    republican = as.numeric(pid_3 == "Republican"),
    democrat = as.numeric(pid_3 == "Democrat"),
    YC = YC_usual,
    any_change = as.numeric(YC != 0)
  ) |>
  select(id, Z, pid_3, YC, any_change, all_of(covariates))
