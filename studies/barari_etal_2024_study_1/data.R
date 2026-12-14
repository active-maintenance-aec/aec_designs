# Barari, Coppock, Graham, and Padgett (2024), Study 1: the realized sample ----
# A SurveyMonkey poll (June 22-27, 2023) randomly assigned respondents to the change format
# (one question, more likely / no change / less likely) or the counterfactual format (the
# current opinion, then the opinion had the respondent not heard of the indictment, each 0 to
# 100). Every respondent answered two topics: belief that Trump mishandled documents, and a
# vote question (the Republican primary for primary_party == "Republican", the general
# election for everyone else). The arm is not a column in the deposit; it is read from which
# questions a respondent has answers to. 4,771 of the 4,838 deposited respondents have an arm
# (the other 67 answered nothing), so that is the declared sample. The paper reports 5,011
# completes; the deposit has 4,838. The reported effect is scored on [-1, 1]: the change
# format as +1 / 0 / -1, the counterfactual format as the difference of its two answers.
# Estimates are weighted by the poll's raking weights.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

data_path <- "~/git_projects/active_maintenance/barari_etal_2024/maintained/clean_data/dat_clean.rds"
output_dir <- "studies/barari_etal_2024_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

covariates <- c("trump_favorable", "biden_approval_4", "ideology_5", "vote_trump_2020", "vote_biden_2020",
  "republican", "democrat", "age_6", "education_6", "female", "black", "hispanic")

dat <-
  read_rds(data_path) |>
  mutate(
    asked_change = !is.na(docs_change) | !is.na(primary_change) | !is.na(general_change),
    asked_counterfactual = !is.na(docs_Y1) | !is.na(primary_Y1) | !is.na(general_Y1) | !is.na(docs_Y0) | !is.na(primary_Y0) | !is.na(general_Y0),
    Z = case_when(asked_change & !asked_counterfactual ~ "change", asked_counterfactual & !asked_change ~ "counterfactual"),
    Z = factor(Z, levels = c("counterfactual", "change")),
    docs = coalesce(docs_change, docs_tau),
    vote = coalesce(primary_change, primary_tau, general_change, general_tau),
    trump_favorable = as.numeric(trump_favorability == "Favorable"),
    biden_approval_4 = recode(biden_approval, "Strongly disapprove" = 1, "Somewhat disapprove" = 2, "Somewhat approve" = 3, "Strongly approve" = 4, "No answer" = NA_real_),
    ideology_5 = recode(ideology, "Very liberal" = 1, "Liberal" = 2, "Moderate" = 3, "Conservative" = 4, "Very conservative" = 5, "No answer" = NA_real_),
    biden_approval_4 = replace_na(biden_approval_4, mean(biden_approval_4, na.rm = TRUE)),
    ideology_5 = replace_na(ideology_5, 3),
    vote_trump_2020 = as.numeric(vote_2020 == "Donald Trump, the Republican"),
    vote_biden_2020 = as.numeric(vote_2020 == "Joe Biden, the Democrat"),
    republican = as.numeric(party == "Republican") |> replace_na(0),
    democrat = as.numeric(party == "Democrat") |> replace_na(0),
    age_6 = as.numeric(factor(age6)),
    education_6 = as.numeric(factor(education, levels = c("Did not complete high school", "High school or G.E.D.", "Some college", "Associate's degree", "College graduate", "Post graduate degree"))),
    female = as.numeric(gender == "Female"),
    black = as.numeric(race5 == "Black"),
    hispanic = as.numeric(race5 == "Hispanic")
  ) |>
  filter(!is.na(Z)) |>
  select(id, Z, weight, primary_party, docs, vote, all_of(covariates))
