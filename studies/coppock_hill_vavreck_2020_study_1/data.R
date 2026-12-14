# Coppock, Hill, and Vavreck (2020), Study 1: the realized sample ----
# 59 advertisement-by-week experiments in 29 weekly waves of the 2016 campaign (34,000 YouGov respondents).
# Each week a fresh sample of 1,000 or 2,000 respondents was assigned to a placebo advertisement (ad 3, a car
# insurance spot), one or two campaign advertisements, or (in 17 weeks) both campaign advertisements ("Two Ads").
# The deposited file has no ad id for the "Two Ads" arm, so the paper's regressions drop it: the published
# estimators never use that arm. Each campaign advertisement targets one candidate; the outcome the paper
# analyses for an advertisement is that candidate's favorability (1 to 5, reversed so higher is more
# favorable), with the sign flipped for attack advertisements so that a positive effect means the
# advertisement did what it was meant to do. `T1` to `T3` are that signed outcome for the week's first,
# second, and third campaign advertisement (ordered by ad id); every respondent in a week answered all of
# them, because they are one question per candidate. `arm` is `Control`, `A1`, `A2`, `A3`, or `Two`.

library(tidyverse)
library(DeclareDesign)
library(DeclareDesignTools)

source("R/model_set.R")

maintained_dir <- "~/git_projects/active_maintenance/coppock_hill_vavreck_2020"
output_dir <- "studies/coppock_hill_vavreck_2020_study_1/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

exps_raw <- read_rds(path.expand(file.path(maintained_dir, "original", "exps.rds")))

# One row per experiment: the advertisement, the arm it occupies in its week, and the outcome it targets ----
target_column <- c(Trump = "favorDT_rev", Clinton = "favorHC_rev", Sanders = "favorBS_rev", Kasich = "favorJK_rev", Cruz = "favorTC_rev")
experiments <-
  exps_raw |>
  filter(!is.na(ad_id), ad_id != 3) |>
  distinct(date, ad_id, ad_title, ad_valence) |>
  arrange(date, ad_id) |>
  mutate(
    slot = row_number(),
    .by = date
  ) |>
  mutate(
    arm = str_c("A", slot),
    candidate = str_extract(ad_valence, "[A-Za-z]+$"),
    outcome = target_column[candidate],
    sign = if_else(str_detect(ad_valence, "^Anti"), -1, 1),
    experiment = str_c(date, "_ad", ad_id),
    signed_outcome = str_c("T", slot)
  )
stopifnot(nrow(experiments) == 59, n_distinct(experiments$experiment) == 59)

# The respondent-level data: the signed target outcome for each slot, and the arm ----
dat <-
  exps_raw |>
  mutate(
    arm = factor(case_when(
      assignment == "Control" ~ "Control",
      assignment == "Two Ads" ~ "Two",
      .default = NA_character_
    ), levels = c("Control", "A1", "A2", "A3", "Two"))
  ) |>
  left_join(
    experiments |> select(date, ad_id, slot_arm = arm),
    by = c("date", "ad_id")
  ) |>
  mutate(
    arm = factor(coalesce(as.character(arm), slot_arm), levels = c("Control", "A1", "A2", "A3", "Two")),
    unit = row_number()
  )
fav_matrix <- as.matrix(exps_raw[unname(target_column)])
for (k in 1:3) {
  e_k <- filter(experiments, slot == k)
  matched <- match(dat$date, e_k$date)
  column <- match(e_k$outcome[matched], unname(target_column))
  dat[[str_c("T", k)]] <- e_k$sign[matched] * fav_matrix[cbind(seq_len(nrow(dat)), column)]
}
dat <-
  dat |>
  select(unit, date, election_phase, arm, weights, pid_7_pre, ideo5_pre, female_pre, battleground, pid_3_pre, T1, T2, T3)
stopifnot(!anyNA(dat$arm), nrow(dat) == 34000)
